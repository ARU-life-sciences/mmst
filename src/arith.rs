//! CRAM 3.1 adaptive arithmetic coder (`arith`, block method 6), decoding
//! only: a range coder over adaptive frequency models of order 0 or 1,
//! with optional run-length models, and the same stripe, pack and
//! concatenation wrappers as rANS Nx16. samtools' "archive" profile uses
//! it, directly and inside the name tokeniser.

use crate::error::{Result, fmt_err};
use crate::io::Cursor;
use crate::rans_nx16::uint7;
use std::io::Read;

const X_PACK: u8 = 0x80;
const X_RLE: u8 = 0x40;
const X_CAT: u8 = 0x20;
const X_NOSZ: u8 = 0x10;
const X_STRIPE: u8 = 0x08;
const X_EXT: u8 = 0x04;

const MAX_FREQ: u32 = (1 << 16) - 17;
const STEP: u32 = 16;
const TOP: u32 = 1 << 24;
const MAX_RUN: usize = 4;

/// The range decoder (htscodecs' `c_range_coder.h`).
pub(crate) struct RangeDecoder<'a> {
    code: u32,
    range: u32,
    buf: &'a [u8],
    pos: usize,
    err: bool,
}

impl<'a> RangeDecoder<'a> {
    pub(crate) fn new(buf: &'a [u8]) -> Self {
        let mut r = Self { code: 0, range: 0xFFFF_FFFF, buf, pos: 0, err: false };
        if buf.len() < 5 {
            r.pos = buf.len();
            return r;
        }
        for _ in 0..5 {
            r.code = (r.code << 8) | buf[r.pos] as u32;
            r.pos += 1;
        }
        r
    }

    #[inline]
    fn get_freq(&mut self, tot: u32) -> u32 {
        if tot != 0 && self.range >= tot {
            self.range /= tot;
            self.code / self.range
        } else {
            0
        }
    }

    #[inline]
    fn decode(&mut self, cum: u32, freq: u32) {
        self.code = self.code.wrapping_sub(cum.wrapping_mul(self.range));
        self.range = self.range.wrapping_mul(freq);
        while self.range < TOP {
            let Some(&b) = self.buf.get(self.pos) else {
                self.err = true;
                return;
            };
            self.pos += 1;
            self.code = (self.code << 8).wrapping_add(b as u32);
            self.range <<= 8;
        }
    }

    /// False if the decoder ran past its input.
    pub(crate) fn ok(&self) -> bool {
        !self.err
    }
}

/// An adaptive frequency model over `n` symbols (htscodecs'
/// `c_simple_model.h`): symbols kept roughly sorted by frequency, the
/// decoded one moved up a place when it overtakes its neighbour.
#[derive(Clone)]
pub(crate) struct Model {
    tot: u32,
    /// [sentinel, F[0..n], terminator (freq 0), terminal]
    f: Vec<(u32, u16)>,
    n: usize,
}

impl Model {
    pub(crate) fn new(n: usize, max_sym: usize) -> Self {
        let mut f = Vec::with_capacity(n + 3);
        f.push((MAX_FREQ, 0));
        for i in 0..n {
            f.push((u32::from(i < max_sym), i as u16));
        }
        f.push((0, 0));
        f.push((MAX_FREQ, 0));
        Self { tot: max_sym.min(n) as u32, f, n }
    }

    fn normalise(&mut self) {
        self.tot = 0;
        for e in self.f[1..].iter_mut() {
            if e.0 == 0 {
                break;
            }
            e.0 -= e.0 >> 1;
            self.tot += e.0;
        }
    }

    #[inline]
    pub(crate) fn decode(&mut self, rc: &mut RangeDecoder) -> u16 {
        let freq = rc.get_freq(self.tot);
        if freq > MAX_FREQ {
            return 0;
        }
        let mut s = 1;
        let mut acc = 0;
        loop {
            acc += self.f[s].0;
            if acc > freq {
                break;
            }
            s += 1;
        }
        if s - 1 > self.n {
            return 0;
        }
        acc -= self.f[s].0;
        rc.decode(acc, self.f[s].0);
        self.f[s].0 += STEP;
        self.tot += STEP;
        if self.tot > MAX_FREQ {
            self.normalise();
        }
        if self.f[s].0 > self.f[s - 1].0 {
            self.f.swap(s, s - 1);
            return self.f[s - 1].1;
        }
        self.f[s].1
    }
}

fn order0(inp: &[u8], out: &mut [u8]) -> Result<()> {
    let m = if inp[0] == 0 { 256 } else { inp[0] as usize };
    let mut model = Model::new(256, m);
    let mut rc = RangeDecoder::new(&inp[1..]);
    for o in out.iter_mut() {
        *o = model.decode(&mut rc) as u8;
    }
    done(&rc)
}

fn order1(inp: &[u8], out: &mut [u8]) -> Result<()> {
    let m = if inp[0] == 0 { 256 } else { inp[0] as usize };
    let mut models = vec![Model::new(256, m); 256];
    let mut rc = RangeDecoder::new(&inp[1..]);
    let mut last = 0usize;
    for o in out.iter_mut() {
        *o = models[last].decode(&mut rc) as u8;
        last = *o as usize;
    }
    done(&rc)
}

/// Literals from order-0 or order-1 models, each followed by a run length
/// from models keyed by the literal and the position in the run.
fn rle(inp: &[u8], out: &mut [u8], order1: bool) -> Result<()> {
    const NSYM: usize = 258;
    let m = if inp[0] == 0 { 256 } else { inp[0] as usize };
    let mut lits = vec![Model::new(256, m); if order1 { 256 } else { 1 }];
    let mut runs = vec![Model::new(NSYM, MAX_RUN); NSYM];
    let mut rc = RangeDecoder::new(&inp[1..]);
    let n = out.len();
    let (mut i, mut last) = (0usize, 0u8);
    while i < n {
        let ctx = if order1 { last as usize } else { 0 };
        let lit = lits[ctx].decode(&mut rc) as u8;
        out[i] = lit;
        last = lit;
        let (mut run, mut rctx) = (0usize, lit as usize);
        loop {
            let r = runs[rctx].decode(&mut rc) as usize;
            if rctx == lit as usize {
                rctx = 256;
            } else {
                rctx += usize::from(rctx < NSYM - 1);
            }
            run += r;
            if !(r == MAX_RUN - 1 && run < n) {
                break;
            }
        }
        while run > 0 && i + 1 < n {
            i += 1;
            out[i] = lit;
            run -= 1;
        }
        i += 1;
    }
    done(&rc)
}

fn done(rc: &RangeDecoder) -> Result<()> {
    if rc.ok() { Ok(()) } else { fmt_err("arith: stream ends early") }
}

/// Decodes an arith stream; `size` is used only when the stream does not
/// carry its own length.
pub fn decode(inp: &[u8], size: usize) -> Result<Vec<u8>> {
    if inp.is_empty() {
        return fmt_err("arith: empty stream");
    }
    let mut c = Cursor::new(inp);
    if inp[0] & X_STRIPE != 0 {
        c.u8()?;
        let ulen = uint7(&mut c)? as usize;
        let k = c.u8()? as usize;
        if k == 0 {
            return fmt_err("arith: stripe with no sub-streams");
        }
        let clens = (0..k).map(|_| uint7(&mut c).map(|x| x as usize)).collect::<Result<Vec<_>>>()?;
        let mut out = vec![0u8; ulen];
        for (i, &cl) in clens.iter().enumerate() {
            let sub_len = ulen / k + usize::from(ulen % k > i);
            let sub = decode(c.bytes(cl)?, sub_len)?;
            if sub.len() != sub_len {
                return fmt_err("arith: stripe length mismatch");
            }
            for (j, &b) in sub.iter().enumerate() {
                out[j * k + i] = b;
            }
        }
        return Ok(out);
    }
    let flags = c.u8()?;
    let osz = if flags & X_NOSZ == 0 { uint7(&mut c)? as usize } else { size };
    let mut tmp_size = osz;
    let mut pack: Option<Vec<u8>> = None;
    if flags & X_PACK != 0 {
        let n = match c.u8()? {
            0 => 256,
            n => n as usize,
        };
        if n <= 16 {
            pack = Some(c.bytes(n)?.to_vec());
        }
        tmp_size = uint7(&mut c)? as usize;
        if tmp_size > osz.max(1) * 8 {
            return fmt_err("arith: packed size too large");
        }
    }
    let rest = &inp[c.pos..];
    let mut tmp = vec![0u8; if rest.is_empty() { 0 } else { tmp_size }];
    if !rest.is_empty() {
        if flags & X_CAT != 0 {
            let Some(s) = rest.get(..tmp_size) else { return fmt_err("arith: short stored data") };
            tmp.copy_from_slice(s);
        } else if flags & X_EXT != 0 {
            tmp.clear();
            bzip2::read::BzDecoder::new(rest).read_to_end(&mut tmp)?;
        } else if flags & X_RLE != 0 {
            rle(rest, &mut tmp, flags & 3 == 1)?;
        } else if flags & 3 == 1 {
            order1(rest, &mut tmp)?;
        } else {
            order0(rest, &mut tmp)?;
        }
    }
    match pack {
        Some(map) => crate::rans_nx16::unpack(&tmp, &map, osz),
        None => Ok(tmp),
    }
}
