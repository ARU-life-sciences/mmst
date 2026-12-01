//! rANS 4x8 (CRAM 3.0 block method 4), order 0 and order 1 decoding.
//!
//! Layout: order (1 byte), compressed size (u32 LE), uncompressed size
//! (u32 LE), run-length coded frequency table(s), four rANS states (u32 LE),
//! then renormalisation bytes. Frequencies sum to 4096 (12 bits).

use crate::error::{Error, Result, fmt_err};
use crate::io::Cursor;

const TF_SHIFT: u32 = 12;
const TOTFREQ: u32 = 1 << TF_SHIFT;
const MASK: u32 = TOTFREQ - 1;
const RANS_L: u32 = 1 << 23;

/// Decodes a rANS 4x8 stream (order 0 or 1).
pub fn decode_4x8(inp: &[u8]) -> Result<Vec<u8>> {
    let mut c = Cursor::new(inp);
    let order = c.u8()?;
    let _in_sz = c.u32_le()?;
    let out_sz = c.u32_le()? as usize;
    match order {
        0 => o0_packed(&mut c, out_sz),
        1 => o1_packed(&mut c, out_sz),
        o => Err(Error::Unsupported(format!("rANS 4x8 order {o}"))),
    }
}

/// The straightforward decoders, kept as the reference the packed ones are
/// tested against.
pub fn decode_4x8_reference(inp: &[u8]) -> Result<Vec<u8>> {
    let mut c = Cursor::new(inp);
    let order = c.u8()?;
    let _in_sz = c.u32_le()?;
    let out_sz = c.u32_le()? as usize;
    match order {
        0 => o0(&mut c, out_sz),
        1 => o1(&mut c, out_sz),
        o => Err(Error::Unsupported(format!("rANS 4x8 order {o}"))),
    }
}

/// Slot table entry: (freq - 1) << 20 | (slot - cumfreq) << 8 | symbol, so
/// one load gives everything a decode step needs.
fn packed(f: &[u32; 256], cf: &[u32; 256], out: &mut [u32]) -> Result<()> {
    for s in 0..256 {
        if f[s] == 0 {
            continue;
        }
        let (a, b) = (cf[s] as usize, (cf[s] + f[s]) as usize);
        if b > out.len() {
            return fmt_err("rANS frequencies exceed 4096");
        }
        for (m, e) in out[a..b].iter_mut().enumerate() {
            *e = ((f[s] - 1) << 20) | ((m as u32) << 8) | s as u32;
        }
    }
    Ok(())
}

/// Input with 8 zero bytes of padding, so renormalisation needs no bounds
/// check (a well-formed stream never reads the padding).
struct Input {
    d: Vec<u8>,
    p: usize,
    end: usize,
}

impl Input {
    fn new(data: &[u8]) -> Self {
        let mut d = Vec::with_capacity(data.len() + 8);
        d.extend_from_slice(data);
        d.extend_from_slice(&[0u8; 8]);
        Self { d, p: 0, end: data.len() }
    }
    #[inline(always)]
    fn renorm(&mut self, r: &mut u32) {
        // at most two bytes per step with 12-bit frequencies
        if *r < RANS_L {
            let p = self.p.min(self.end);
            *r = (*r << 8) | self.d[p] as u32;
            self.p += 1;
            if *r < RANS_L {
                let p = self.p.min(self.end);
                *r = (*r << 8) | self.d[p] as u32;
                self.p += 1;
            }
        }
    }
    fn check(&self) -> Result<()> {
        if self.p > self.end + 8 { fmt_err("rANS stream truncated") } else { Ok(()) }
    }
}

#[inline(always)]
fn step(r: &mut u32, e: u32) -> u8 {
    let f = (e >> 20) + 1;
    let b = (e >> 8) & 0xFFF;
    *r = f * (*r >> TF_SHIFT) + b;
    e as u8
}

fn o0_packed(c: &mut Cursor, out_sz: usize) -> Result<Vec<u8>> {
    let mut f = [0u32; 256];
    let mut cf = [0u32; 256];
    read_table(c, &mut f, &mut cf)?;
    let mut t = vec![0u32; TOTFREQ as usize];
    packed(&f, &cf, &mut t)?;
    let mut r = states(c)?;
    let mut inp = Input::new(&c.buf[c.pos..]);
    let mut out = vec![0u8; out_sz];
    let end = out_sz & !3;
    for o in out[..end].chunks_exact_mut(4) {
        for j in 0..4 {
            let e = t[(r[j] & MASK) as usize];
            o[j] = step(&mut r[j], e);
        }
        for rj in r.iter_mut() {
            inp.renorm(rj);
        }
    }
    for j in 0..(out_sz & 3) {
        out[end + j] = t[(r[j] & MASK) as usize] as u8;
    }
    inp.check()?;
    Ok(out)
}

fn o1_packed(c: &mut Cursor, out_sz: usize) -> Result<Vec<u8>> {
    // tables only for contexts that occur
    let mut slot = [u16::MAX; 256];
    let mut tabs: Vec<u32> = Vec::new();
    let mut ctx = c.u8()? as usize;
    let mut rle = 0u32;
    loop {
        let mut f = [0u32; 256];
        let mut cf = [0u32; 256];
        read_table(c, &mut f, &mut cf)?;
        let k = tabs.len() / TOTFREQ as usize;
        tabs.resize(tabs.len() + TOTFREQ as usize, 0);
        packed(&f, &cf, &mut tabs[k * TOTFREQ as usize..])?;
        slot[ctx] = k as u16;
        if rle == 0 && c.peek().map(|b| b as usize) == Some(ctx + 1) {
            ctx = c.u8()? as usize;
            rle = c.u8()? as u32;
        } else if rle > 0 {
            rle -= 1;
            ctx += 1;
            if ctx > 255 {
                return fmt_err("rANS context run past 255");
            }
        } else {
            ctx = c.u8()? as usize;
        }
        if ctx == 0 {
            break;
        }
    }
    // a context with no table decodes from slot 0's (never in valid input)
    let base: [usize; 256] = std::array::from_fn(|x| {
        let k = slot[x];
        if k == u16::MAX { 0 } else { k as usize * TOTFREQ as usize }
    });
    let mut r = states(c)?;
    let mut inp = Input::new(&c.buf[c.pos..]);
    let mut out = vec![0u8; out_sz];
    let q = out_sz >> 2;
    let mut l = [0usize; 4];
    {
        let (o0, rest) = out.split_at_mut(q);
        let (o1, rest) = rest.split_at_mut(q);
        let (o2, rest) = rest.split_at_mut(q);
        let o3 = &mut rest[..q];
        for i in 0..q {
            let e0 = tabs[base[l[0]] + (r[0] & MASK) as usize];
            let s0 = step(&mut r[0], e0);
            let e1 = tabs[base[l[1]] + (r[1] & MASK) as usize];
            let s1 = step(&mut r[1], e1);
            let e2 = tabs[base[l[2]] + (r[2] & MASK) as usize];
            let s2 = step(&mut r[2], e2);
            let e3 = tabs[base[l[3]] + (r[3] & MASK) as usize];
            let s3 = step(&mut r[3], e3);
            o0[i] = s0;
            o1[i] = s1;
            o2[i] = s2;
            o3[i] = s3;
            l = [s0 as usize, s1 as usize, s2 as usize, s3 as usize];
            for rj in r.iter_mut() {
                inp.renorm(rj);
            }
        }
    }
    for o in out.iter_mut().skip(4 * q) {
        let e = tabs[base[l[3]] + (r[3] & MASK) as usize];
        let s = step(&mut r[3], e);
        *o = s;
        inp.renorm(&mut r[3]);
        l[3] = s as usize;
    }
    inp.check()?;
    Ok(out)
}

/// One run-length coded frequency table: (freq, cumulative freq).
fn read_table(c: &mut Cursor, f: &mut [u32; 256], cf: &mut [u32; 256]) -> Result<()> {
    let mut sym = c.u8()? as usize;
    let mut rle = 0u32;
    let mut x = 0u32;
    loop {
        let mut v = c.u8()? as u32;
        if v >= 128 {
            v = ((v & 127) << 8) | c.u8()? as u32;
        }
        f[sym] = v;
        cf[sym] = x;
        x += v;
        if rle == 0 && c.peek().map(|b| b as usize) == Some(sym + 1) {
            sym = c.u8()? as usize;
            rle = c.u8()? as u32;
        } else if rle > 0 {
            rle -= 1;
            sym += 1;
            if sym > 255 {
                return fmt_err("rANS frequency run past 255");
            }
        } else {
            sym = c.u8()? as usize;
        }
        if sym == 0 {
            break;
        }
    }
    if x > TOTFREQ {
        return fmt_err("rANS frequencies exceed 4096");
    }
    Ok(())
}

fn lookup(f: &[u32; 256], cf: &[u32; 256], d: &mut [u8]) {
    for s in 0..256 {
        let (a, b) = (cf[s] as usize, (cf[s] + f[s]) as usize);
        if b > a && b <= d.len() {
            d[a..b].fill(s as u8);
        }
    }
}

#[inline(always)]
fn renorm(r: &mut u32, data: &[u8], p: &mut usize) {
    while *r < RANS_L {
        let b = if *p < data.len() { data[*p] } else { 0 };
        *p += 1;
        *r = (*r << 8) | b as u32;
    }
}

fn states(c: &mut Cursor) -> Result<[u32; 4]> {
    Ok([c.u32_le()?, c.u32_le()?, c.u32_le()?, c.u32_le()?])
}

fn o0(c: &mut Cursor, out_sz: usize) -> Result<Vec<u8>> {
    let mut f = [0u32; 256];
    let mut cf = [0u32; 256];
    read_table(c, &mut f, &mut cf)?;
    let mut d = vec![0u8; TOTFREQ as usize];
    lookup(&f, &cf, &mut d);
    let mut r = states(c)?;
    let data = &c.buf[c.pos..];
    let mut p = 0usize;
    let mut out = vec![0u8; out_sz];
    let end = out_sz & !3;
    let mut i = 0;
    while i < end {
        for j in 0..4 {
            let m = r[j] & MASK;
            let s = d[m as usize];
            out[i + j] = s;
            r[j] = f[s as usize] * (r[j] >> TF_SHIFT) + m - cf[s as usize];
            renorm(&mut r[j], data, &mut p);
        }
        i += 4;
    }
    for j in 0..(out_sz & 3) {
        out[end + j] = d[(r[j] & MASK) as usize];
    }
    if p > data.len() + 8 {
        return fmt_err("rANS order-0 stream truncated");
    }
    Ok(out)
}

fn o1(c: &mut Cursor, out_sz: usize) -> Result<Vec<u8>> {
    let mut f = vec![[0u32; 256]; 256];
    let mut cf = vec![[0u32; 256]; 256];
    let mut used = [false; 256];
    let mut ctx = c.u8()? as usize;
    let mut rle = 0u32;
    loop {
        read_table(c, &mut f[ctx], &mut cf[ctx])?;
        used[ctx] = true;
        if rle == 0 && c.peek().map(|b| b as usize) == Some(ctx + 1) {
            ctx = c.u8()? as usize;
            rle = c.u8()? as u32;
        } else if rle > 0 {
            rle -= 1;
            ctx += 1;
            if ctx > 255 {
                return fmt_err("rANS context run past 255");
            }
        } else {
            ctx = c.u8()? as usize;
        }
        if ctx == 0 {
            break;
        }
    }
    let mut d = vec![0u8; 256 * TOTFREQ as usize];
    for x in 0..256 {
        if used[x] {
            lookup(&f[x], &cf[x], &mut d[x * TOTFREQ as usize..(x + 1) * TOTFREQ as usize]);
        }
    }
    let mut r = states(c)?;
    let data = &c.buf[c.pos..];
    let mut p = 0usize;
    let mut out = vec![0u8; out_sz];
    let q = out_sz >> 2;
    let mut l = [0usize; 4];
    for i in 0..q {
        for j in 0..4 {
            let m = r[j] & MASK;
            let s = d[l[j] * TOTFREQ as usize + m as usize] as usize;
            out[j * q + i] = s as u8;
            r[j] = f[l[j]][s] * (r[j] >> TF_SHIFT) + m - cf[l[j]][s];
            renorm(&mut r[j], data, &mut p);
            l[j] = s;
        }
    }
    // the remainder continues on the fourth state
    for o in out.iter_mut().skip(4 * q) {
        let m = r[3] & MASK;
        let s = d[l[3] * TOTFREQ as usize + m as usize] as usize;
        *o = s as u8;
        r[3] = f[l[3]][s] * (r[3] >> TF_SHIFT) + m - cf[l[3]][s];
        renorm(&mut r[3], data, &mut p);
        l[3] = s;
    }
    if p > data.len() + 8 {
        return fmt_err("rANS order-1 stream truncated");
    }
    Ok(out)
}
