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

pub fn decode_4x8(inp: &[u8]) -> Result<Vec<u8>> {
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
