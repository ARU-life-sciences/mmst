//! CRAM 3.1 quality-score codec (`fqzcomp`, block method 7), decoding
//! only: samtools' "small" and "archive" profiles store base qualities
//! with it. Each quality is coded with the range coder under a context of
//! the previous qualities, the position in the read and how often the
//! quality has changed, as set by parameter blocks at the start.

use crate::arith::{Model, RangeDecoder};
use crate::error::{Error, Result, fmt_err};
use crate::io::Cursor;
use crate::rans_nx16::uint7;

const FQZ_VERS: u8 = 5;
const CTX_SIZE: usize = 1 << 16;
const QMAX: usize = 256;

const GFLAG_MULTI_PARAM: u8 = 1;
const GFLAG_HAVE_STAB: u8 = 2;
const GFLAG_DO_REV: u8 = 4;
const PFLAG_DO_DEDUP: u8 = 2;
const PFLAG_DO_LEN: u8 = 4;
const PFLAG_DO_SEL: u8 = 8;
const PFLAG_HAVE_QMAP: u8 = 16;
const PFLAG_HAVE_PTAB: u8 = 32;
const PFLAG_HAVE_DTAB: u8 = 64;
const PFLAG_HAVE_QTAB: u8 = 128;

struct Param {
    context: u32,
    do_sel: bool,
    do_dedup: bool,
    fixed_len: bool,
    max_sym: usize,
    qmask: u32,
    qshift: u32,
    qloc: u32,
    sloc: u32,
    qmap: [u8; 256],
    qtab: Vec<u32>,
    ptab: Vec<u32>,
    dtab: Vec<u32>,
}

fn bad() -> Error {
    Error::Format("fqzcomp: malformed stream".into())
}

/// A run-length coded table (htscodecs' `read_array`): returns the table
/// of `size` entries and the bytes read.
fn read_array(inp: &[u8], size: usize) -> Result<(Vec<u32>, usize)> {
    let size = size.min(1024);
    let mut r: Vec<usize> = Vec::with_capacity(1024);
    let (mut i, mut z, mut last) = (0usize, 0usize, -1i32);
    while z < size && i < inp.len() {
        let run = inp[i] as usize;
        r.push(run);
        z += run;
        if run as i32 == last {
            if i + 1 >= inp.len() {
                return Err(bad());
            }
            i += 1;
            let mut copy = inp[i] as usize;
            z += run * copy;
            while copy > 0 {
                copy -= 1;
                if !(z <= size && r.len() < 1024) {
                    break;
                }
                r.push(run);
            }
        }
        if r.len() >= 1024 {
            return Err(bad());
        }
        last = run as i32;
        i += 1;
    }
    let nb = i;
    let mut array = vec![0u32; size];
    let (mut v, mut j, mut z) = (0u32, 0usize, 0usize);
    while j < size {
        if z >= r.len() {
            return Err(bad());
        }
        let mut run_len = 0usize;
        let mut part;
        loop {
            part = r[z];
            z += 1;
            run_len += part;
            if !(part == 255 && z < r.len()) {
                break;
            }
        }
        if part == 255 {
            return Err(bad());
        }
        while run_len > 0 && j < size {
            array[j] = v;
            j += 1;
            run_len -= 1;
        }
        v += 1;
    }
    Ok((array, nb))
}

fn read_param(inp: &[u8]) -> Result<(Param, usize)> {
    if inp.len() < 7 {
        return Err(bad());
    }
    let context = inp[0] as u32 | (inp[1] as u32) << 8;
    let pflags = inp[2];
    let max_sym = inp[3] as usize;
    let qbits = (inp[4] >> 4) as u32;
    let qshift = (inp[4] & 15) as u32;
    let (qloc, sloc) = ((inp[5] >> 4) as u32, (inp[5] & 15) as u32);
    let (ploc, dloc) = ((inp[6] >> 4) as u32, (inp[6] & 15) as u32);
    let mut o = 7;
    let mut qmap = [0u8; 256];
    if pflags & PFLAG_HAVE_QMAP != 0 {
        let m = inp.get(o..o + max_sym).ok_or_else(bad)?;
        qmap[..max_sym].copy_from_slice(m);
        o += max_sym;
    } else {
        for (i, q) in qmap.iter_mut().enumerate() {
            *q = i as u8;
        }
    }
    let mut qtab: Vec<u32> = (0..256).collect();
    if qbits > 0 && pflags & PFLAG_HAVE_QTAB != 0 {
        let (t, n) = read_array(&inp[o..], 256)?;
        qtab = t;
        o += n;
    }
    let mut ptab = vec![0u32; 1024];
    if pflags & PFLAG_HAVE_PTAB != 0 {
        let (t, n) = read_array(&inp[o..], 1024)?;
        ptab = t;
        o += n;
    }
    let mut dtab = vec![0u32; 256];
    if pflags & PFLAG_HAVE_DTAB != 0 {
        let (t, n) = read_array(&inp[o..], 256)?;
        dtab = t;
        o += n;
    }
    // the final shifts are folded into the tables
    ptab.iter_mut().for_each(|x| *x = x.wrapping_shl(ploc));
    dtab.iter_mut().for_each(|x| *x = x.wrapping_shl(dloc));
    let p = Param {
        context,
        do_sel: pflags & PFLAG_DO_SEL != 0,
        do_dedup: pflags & PFLAG_DO_DEDUP != 0,
        fixed_len: pflags & PFLAG_DO_LEN != 0,
        max_sym,
        qmask: (1u32 << qbits) - 1,
        qshift,
        qloc,
        sloc,
        qmap,
        qtab,
        ptab,
        dtab,
    };
    Ok((p, o))
}

#[derive(Default)]
struct State {
    qctx: u32,
    p: u32,
    delta: u32,
    prevq: u32,
    s: u32,
    first_len: bool,
    last_len: u32,
    rec: usize,
    ctx: u32,
}

#[inline]
fn update_ctx(pm: &Param, st: &mut State, q: u32) -> usize {
    st.qctx = (st.qctx.wrapping_shl(pm.qshift)).wrapping_add(pm.qtab[q as usize & 255]);
    let mut last = (st.qctx & pm.qmask).wrapping_shl(pm.qloc);
    last = last.wrapping_add(pm.ptab[(st.p as usize).min(1023)]);
    last = last.wrapping_add(pm.dtab[(st.delta as usize).min(255)]);
    last = last.wrapping_add(st.s.wrapping_shl(pm.sloc));
    st.delta += u32::from(st.prevq != q);
    st.prevq = q;
    st.p = st.p.wrapping_sub(1);
    last as usize & (CTX_SIZE - 1)
}

/// Decodes an fqzcomp block into the concatenated qualities of its reads.
pub fn decode(inp: &[u8]) -> Result<Vec<u8>> {
    let mut c = Cursor::new(inp);
    let len = uint7(&mut c)? as usize;
    // global parameters
    let g = &inp[c.pos..];
    if g.len() < 10 || g[0] != FQZ_VERS {
        return fmt_err("fqzcomp: unsupported version or short header");
    }
    let gflags = g[1];
    let mut o = 2;
    let nparam = if gflags & GFLAG_MULTI_PARAM != 0 {
        o += 1;
        g[2] as usize
    } else {
        1
    };
    if nparam == 0 {
        return Err(bad());
    }
    let mut max_sel = if nparam > 1 { nparam } else { 0 };
    let stab: Vec<u32> = if gflags & GFLAG_HAVE_STAB != 0 {
        max_sel = *g.get(o).ok_or_else(bad)? as usize;
        o += 1;
        let (t, n) = read_array(&g[o..], 256)?;
        o += n;
        t
    } else {
        (0..256).map(|i| (i as u32).min(nparam as u32 - 1)).collect()
    };
    let mut params = Vec::with_capacity(nparam);
    let mut max_sym = 0;
    for _ in 0..nparam {
        let (p, n) = read_param(&g[o..])?;
        if p.do_sel && max_sel == 0 {
            return Err(bad());
        }
        max_sym = max_sym.max(p.max_sym);
        params.push(p);
        o += n;
    }
    let mut rc = RangeDecoder::new(&g[o..]);
    // context models, created on first use (htscodecs makes all 65536)
    let mut qual: Vec<Option<Model>> = (0..CTX_SIZE).map(|_| None).collect();
    let mut lens = vec![Model::new(256, 256); 4];
    let mut revcomp = Model::new(2, 2);
    let mut dup = Model::new(2, 2);
    let mut sel = Model::new(256, max_sel + 1);
    let mut out = vec![0u8; len];
    let mut rev_a: Vec<bool> = Vec::new();
    let mut len_a: Vec<usize> = Vec::new();
    let mut st = State { first_len: true, ..Default::default() };
    let pm0 = &params[0];
    let mut rev = false;
    let mut last = 0usize;
    let mut i = 0usize;
    while i < len {
        if st.p == 0 {
            // a new read (htscodecs' decompress_new_read)
            st.s = if pm0.do_sel { sel.decode(&mut rc) as u32 } else { 0 };
            let x = if gflags & GFLAG_HAVE_STAB != 0 { stab[(st.s as usize).min(255)] as usize } else { st.s as usize };
            let pm = params.get(x).ok_or_else(bad)?;
            let mut rlen = st.last_len;
            if !pm.fixed_len || st.first_len {
                rlen = 0;
                for (k, m) in lens.iter_mut().enumerate() {
                    rlen |= (m.decode(&mut rc) as u32) << (8 * k);
                }
                st.first_len = false;
                st.last_len = rlen;
            }
            let rlen_us = rlen as usize;
            if rlen == 0 || rlen_us > len - i {
                return Err(bad());
            }
            if gflags & GFLAG_DO_REV != 0 {
                rev = revcomp.decode(&mut rc) != 0;
                rev_a.resize(st.rec + 1, false);
                len_a.resize(st.rec + 1, 0);
                rev_a[st.rec] = rev;
                len_a[st.rec] = rlen_us;
            }
            if pm.do_dedup && dup.decode(&mut rc) != 0 {
                if rlen_us > i {
                    return Err(bad());
                }
                out.copy_within(i - rlen_us..i, i);
                i += rlen_us;
                st.p = 0;
                st.rec += 1;
                continue;
            }
            st.rec += 1;
            st.p = rlen;
            st.delta = 0;
            st.prevq = 0;
            st.qctx = 0;
            st.ctx = pm.context;
            last = st.ctx as usize;
        }
        loop {
            let m = qual[last].get_or_insert_with(|| Model::new(QMAX, max_sym + 1));
            let q = m.decode(&mut rc) as u32;
            last = update_ctx(pm0, &mut st, q);
            out[i] = pm0.qmap[q as usize & 255];
            i += 1;
            if st.p == 0 || i >= len {
                break;
            }
        }
    }
    if gflags & GFLAG_DO_REV != 0 {
        rev_a.resize(st.rec + 1, false);
        len_a.resize(st.rec + 1, 0);
        rev_a[st.rec] = rev;
        len_a[st.rec] = len;
        let (mut at, mut rec) = (0usize, 0usize);
        while at < len && rec < len_a.len() {
            let l = len_a[rec];
            if rev_a[rec] {
                let end = (at + l).min(len);
                out[at..end].reverse();
            }
            at += l.max(1);
            rec += 1;
        }
    }
    if !rc.ok() {
        return fmt_err("fqzcomp: stream ends early");
    }
    Ok(out)
}
