//! rANS Nx16 (CRAM 3.1 block method 5).
//!
//! Layout: flags byte; uncompressed size (uint7) unless NO_SIZE; then
//! either STRIPE (k sub-streams, each a whole rANS Nx16 stream, interleaved
//! byte by byte), or optional PACK metadata, optional RLE metadata, and the
//! data: stored (CAT), order-0 or order-1 rANS with 4 or 32 interleaved
//! 32-bit states renormalised 16 bits at a time. Decoding undoes the layers
//! in reverse: rANS, then RLE, then bit-packing.

use crate::error::{Result, fmt_err};
use crate::io::Cursor;

const ORDER: u8 = 0x01;
const N32: u8 = 0x04;
const STRIPE: u8 = 0x08;
const NO_SIZE: u8 = 0x10;
const CAT: u8 = 0x20;
const RLE: u8 = 0x40;
const PACK: u8 = 0x80;

/// Big-endian 7-bits-per-byte integer, high bit = more bytes follow.
pub(crate) fn uint7(c: &mut Cursor) -> Result<u32> {
    let mut n = 0u32;
    for _ in 0..5 {
        let b = c.u8()? as u32;
        n = (n << 7) | (b & 0x7F);
        if b & 0x80 == 0 {
            return Ok(n);
        }
    }
    fmt_err("uint7 longer than 5 bytes")
}

/// Decodes a rANS Nx16 stream; `size` is used only when the stream does not
/// carry its own length.
pub fn decode_nx16(inp: &[u8], size: usize) -> Result<Vec<u8>> {
    decode(&mut Cursor::new(inp), size)
}

fn decode(c: &mut Cursor, mut size: usize) -> Result<Vec<u8>> {
    let flags = c.u8()?;
    let n = if flags & N32 != 0 { 32 } else { 4 };
    if flags & NO_SIZE == 0 {
        size = uint7(c)? as usize;
    }
    if flags & STRIPE != 0 {
        return stripe(c, size);
    }
    let pack = if flags & PACK != 0 {
        let k = c.u8()? as usize;
        if k == 0 {
            return fmt_err("bit-pack with no symbols");
        }
        let map = c.bytes(k)?.to_vec();
        let packed = uint7(c)? as usize;
        let full = size;
        size = packed;
        Some((map, full))
    } else {
        None
    };
    let rle = if flags & RLE != 0 {
        let h = uint7(c)?;
        let (ctx_size, compressed) = ((h >> 1) as usize, h & 1 == 0);
        let literals = uint7(c)? as usize;
        let ctx = if compressed {
            let csz = uint7(c)? as usize;
            let mut sub = Cursor::new(c.bytes(csz)?);
            let mut d = vec![0u8; ctx_size];
            order0(&mut sub, &mut d, n)?;
            d
        } else {
            c.bytes(ctx_size)?.to_vec()
        };
        let full = size;
        size = literals;
        Some((ctx, full))
    } else {
        None
    };
    let mut out = vec![0u8; size];
    if flags & CAT != 0 {
        out.copy_from_slice(c.bytes(size)?);
    } else if flags & ORDER != 0 {
        order1(c, &mut out, n)?;
    } else {
        order0(c, &mut out, n)?;
    }
    if let Some((ctx, full)) = rle {
        out = unrle(&out, &ctx, full)?;
    }
    if let Some((map, full)) = pack {
        out = unpack(&out, &map, full)?;
    }
    Ok(out)
}

fn stripe(c: &mut Cursor, size: usize) -> Result<Vec<u8>> {
    let k = c.u8()? as usize;
    if k == 0 {
        return fmt_err("stripe with no sub-streams");
    }
    let csz = (0..k).map(|_| uint7(c).map(|x| x as usize)).collect::<Result<Vec<_>>>()?;
    let mut out = vec![0u8; size];
    for (i, &s) in csz.iter().enumerate() {
        let sub_len = size / k + usize::from(size % k > i);
        let chunk = decode(&mut Cursor::new(c.bytes(s)?), sub_len)?;
        for (j, &b) in chunk.iter().enumerate().take(sub_len) {
            out[j * k + i] = b;
        }
    }
    Ok(out)
}

/// Symbol set: a byte per symbol, a run of consecutive symbols written as
/// its first two then a count of the rest, terminated by 0.
fn alphabet(c: &mut Cursor) -> Result<[bool; 256]> {
    let mut a = [false; 256];
    let mut sym = c.u8()?;
    let mut prev = sym;
    loop {
        a[sym as usize] = true;
        sym = c.u8()?;
        if sym == 0 {
            break;
        }
        if sym.wrapping_sub(1) == prev {
            let run = c.u8()?;
            for _ in 0..run {
                a[sym as usize] = true;
                sym = sym.wrapping_add(1);
            }
        }
        prev = sym;
    }
    Ok(a)
}

/// Scales frequencies up by a power of two to sum to 2^bits.
fn normalise(f: &mut [u32; 256], bits: u32) {
    let mut sum: u32 = f.iter().sum();
    if sum == 0 || sum == 1 << bits {
        return;
    }
    let mut shift = 0;
    while sum < 1 << bits {
        sum *= 2;
        shift += 1;
    }
    for x in f.iter_mut() {
        *x <<= shift;
    }
}

/// Cumulative frequencies and the slot -> symbol table.
fn tables(f: &[u32; 256], bits: u32) -> Result<([u32; 256], Vec<u8>)> {
    let mut cf = [0u32; 256];
    let mut acc = 0u32;
    for s in 0..256 {
        cf[s] = acc;
        acc += f[s];
    }
    if acc > 1 << bits {
        return fmt_err("rANS Nx16 frequencies exceed the total");
    }
    let mut d = vec![0u8; 1 << bits];
    for s in 0..256 {
        if f[s] > 0 {
            d[cf[s] as usize..(cf[s] + f[s]) as usize].fill(s as u8);
        }
    }
    Ok((cf, d))
}

#[inline(always)]
fn renorm(s: &mut u32, c: &mut Cursor) -> Result<()> {
    if *s < 1 << 15 {
        let b = c.bytes(2)?;
        *s = (*s << 16) | u16::from_le_bytes([b[0], b[1]]) as u32;
    }
    Ok(())
}

fn states(c: &mut Cursor, n: usize) -> Result<Vec<u32>> {
    (0..n).map(|_| c.u32_le()).collect()
}

fn order0(c: &mut Cursor, out: &mut [u8], n: usize) -> Result<()> {
    const BITS: u32 = 12;
    let a = alphabet(c)?;
    let mut f = [0u32; 256];
    for s in 0..256 {
        if a[s] {
            f[s] = uint7(c)?;
        }
    }
    normalise(&mut f, BITS);
    let (cf, d) = tables(&f, BITS)?;
    let mut st = states(c, n)?;
    let mask = (1u32 << BITS) - 1;
    for chunk in out.chunks_mut(n) {
        for (o, s) in chunk.iter_mut().zip(st.iter_mut()) {
            let m = *s & mask;
            let sym = d[m as usize];
            *o = sym;
            *s = f[sym as usize] * (*s >> BITS) + m - cf[sym as usize];
            renorm(s, c)?;
        }
    }
    Ok(())
}

fn order1(c: &mut Cursor, out: &mut [u8], n: usize) -> Result<()> {
    let h = c.u8()?;
    let bits = (h >> 4) as u32;
    if !(1..=15).contains(&bits) {
        return fmt_err("rANS Nx16 order-1 bits out of range");
    }
    let mut f = vec![[0u32; 256]; 256];
    let a = if h & 1 != 0 {
        let usz = uint7(c)? as usize;
        let csz = uint7(c)? as usize;
        let mut sub = Cursor::new(c.bytes(csz)?);
        let mut buf = vec![0u8; usz];
        order0(&mut sub, &mut buf, 4)?;
        read_o1_freqs(&mut Cursor::new(&buf), &mut f, bits)?
    } else {
        read_o1_freqs(c, &mut f, bits)?
    };
    let mut cf = vec![[0u32; 256]; 256];
    let mut d = vec![Vec::new(); 256];
    for x in 0..256 {
        if a[x] {
            let (cx, dx) = tables(&f[x], bits)?;
            cf[x] = cx;
            d[x] = dx;
        }
    }
    let mut st = states(c, n)?;
    let mask = (1u32 << bits) - 1;
    let q = out.len() / n;
    let mut prev = vec![0usize; n];
    let sym_at = |d: &Vec<Vec<u8>>, ctx: usize, m: u32| -> Result<u8> {
        match d[ctx].get(m as usize) {
            Some(&s) => Ok(s),
            None => fmt_err("rANS Nx16 order-1 context without a table"),
        }
    };
    for i in 0..q {
        for j in 0..n {
            let ctx = prev[j];
            let s = &mut st[j];
            let m = *s & mask;
            let sym = sym_at(&d, ctx, m)?;
            out[j * q + i] = sym;
            *s = f[ctx][sym as usize] * (*s >> bits) + m - cf[ctx][sym as usize];
            renorm(s, c)?;
            prev[j] = sym as usize;
        }
    }
    let (mut s, mut ctx) = (st[n - 1], prev[n - 1]);
    for o in out.iter_mut().skip(q * n) {
        let m = s & mask;
        let sym = sym_at(&d, ctx, m)?;
        *o = sym;
        s = f[ctx][sym as usize] * (s >> bits) + m - cf[ctx][sym as usize];
        renorm(&mut s, c)?;
        ctx = sym as usize;
    }
    Ok(())
}

/// Order-1 tables: the alphabet, then per context a uint7 frequency per
/// symbol, a zero followed by a byte counting further zeros to skip.
fn read_o1_freqs(c: &mut Cursor, f: &mut [[u32; 256]], bits: u32) -> Result<[bool; 256]> {
    let a = alphabet(c)?;
    let syms: Vec<usize> = (0..256).filter(|&s| a[s]).collect();
    for &x in &syms {
        let mut i = 0;
        while i < syms.len() {
            let v = uint7(c)?;
            f[x][syms[i]] = v;
            i += 1;
            if v == 0 {
                i += c.u8()? as usize;
            }
        }
        normalise(&mut f[x], bits);
    }
    Ok(a)
}

fn unrle(src: &[u8], ctx: &[u8], full: usize) -> Result<Vec<u8>> {
    let mut c = Cursor::new(ctx);
    let k = match c.u8()? {
        0 => 256,
        k => k as usize,
    };
    let mut is_run = [false; 256];
    for _ in 0..k {
        is_run[c.u8()? as usize] = true;
    }
    let mut out = Vec::with_capacity(full);
    for &s in src {
        if out.len() >= full {
            break;
        }
        out.push(s);
        if is_run[s as usize] {
            let r = uint7(&mut c)? as usize;
            let r = r.min(full - out.len());
            out.resize(out.len() + r, s);
        }
    }
    if out.len() != full {
        return fmt_err("rANS Nx16 RLE length mismatch");
    }
    Ok(out)
}

pub(crate) fn unpack(src: &[u8], map: &[u8], full: usize) -> Result<Vec<u8>> {
    let per_byte = match map.len() {
        1 => return Ok(vec![map[0]; full]),
        2 => 8,
        3..=4 => 4,
        5..=16 => 2,
        k => return fmt_err(format!("bit-pack with {k} symbols")),
    };
    let shift = 8 / per_byte;
    let mask = (1u8 << shift) - 1;
    let mut out = Vec::with_capacity(full);
    'outer: for &b in src {
        let mut s = b;
        for _ in 0..per_byte {
            if out.len() == full {
                break 'outer;
            }
            out.push(*map.get((s & mask) as usize).unwrap_or(&0));
            s >>= shift;
        }
    }
    if out.len() != full {
        return fmt_err("rANS Nx16 bit-pack length mismatch");
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    // vectors from the noodles test suite (MIT)
    use super::decode_nx16;

    #[test]
    fn order_0() {
        let src = [
            0x00, 0x07, 0x64, 0x65, 0x00, 0x6c, 0x6e, 0x6f, 0x00, 0x73, 0x00, 0x01, 0x01, 0x01, 0x01, 0x03, 0x01,
            0x00, 0x26, 0x20, 0x00, 0x00, 0xb8, 0x0a, 0x00, 0x00, 0xd8, 0x0a, 0x00, 0x00, 0x00, 0x04, 0x00,
        ];
        assert_eq!(decode_nx16(&src, 0).unwrap(), b"noodles");
    }

    #[test]
    fn order_1() {
        let src = [
            0x01, 0x4d, 0xa0, 0x00, 0x64, 0x65, 0x00, 0x6c, 0x6e, 0x6f, 0x00, 0x73, 0x00, 0x00, 0x00, 0x01, 0x01,
            0x00, 0x00, 0x01, 0x01, 0x00, 0x00, 0x00, 0x00, 0x0f, 0x00, 0x00, 0x01, 0x00, 0x02, 0x00, 0x01, 0x0f,
            0x00, 0x02, 0x01, 0x00, 0x01, 0x01, 0x0f, 0x00, 0x02, 0x00, 0x03, 0x0f, 0x01, 0x00, 0x00, 0x00, 0x00,
            0x01, 0x00, 0x02, 0x0f, 0x00, 0x00, 0x00, 0x05, 0x10, 0x80, 0x72, 0x60, 0x00, 0x80, 0x8b, 0x5f, 0x00,
            0xc0, 0xb0, 0x60, 0x00, 0x40, 0x49, 0x39, 0x00,
        ];
        assert_eq!(
            decode_nx16(&src, 0).unwrap(),
            b"nnnnnnnnnnnnooooooooooooooooddddddddddddddllllllllllllllleeeeeeeeeessssssssss"
        );
    }

    #[test]
    fn stripe() {
        let src = [
            0x08, 0x07, 0x04, 0x17, 0x17, 0x17, 0x15, 0x00, 0x02, 0x6c, 0x6e, 0x00, 0x01, 0x01, 0x00, 0x08, 0x01,
            0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x02, 0x65, 0x6f,
            0x00, 0x01, 0x01, 0x00, 0x08, 0x01, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x80,
            0x00, 0x00, 0x00, 0x02, 0x6f, 0x73, 0x00, 0x01, 0x01, 0x00, 0x00, 0x01, 0x00, 0x00, 0x08, 0x01, 0x00,
            0x00, 0x80, 0x00, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x01, 0x64, 0x00, 0x01, 0x00, 0x80, 0x00, 0x00,
            0x00, 0x80, 0x00, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x02, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x22, 0x00, 0x81, 0x11, 0x01, 0x7f, 0x00,
        ];
        assert_eq!(decode_nx16(&src, 0).unwrap(), b"noodles");
    }

    #[test]
    fn stored() {
        let src = [0x20, 0x07, 0x6e, 0x6f, 0x6f, 0x64, 0x6c, 0x65, 0x73];
        assert_eq!(decode_nx16(&src, 0).unwrap(), b"noodles");
    }

    #[test]
    fn rle() {
        let src = [
            0x40, 0x0d, 0x06, 0x06, 0x17, 0x01, 0x07, 0x6f, 0x00, 0x02, 0x01, 0x01, 0x00, 0x00, 0x01, 0x00, 0x00,
            0x0c, 0x02, 0x00, 0x00, 0x08, 0x02, 0x00, 0x00, 0x80, 0x00, 0x00, 0x64, 0x65, 0x00, 0x6c, 0x6e, 0x6f,
            0x00, 0x73, 0x00, 0x03, 0x01, 0x01, 0x01, 0x01, 0x01, 0x00, 0x3a, 0x20, 0x00, 0x00, 0x7c, 0x20, 0x00,
            0x00, 0x52, 0x01, 0x00, 0x00, 0x08, 0x04, 0x00,
        ];
        assert_eq!(decode_nx16(&src, 0).unwrap(), b"noooooooodles");
    }

    #[test]
    fn bit_pack() {
        let src = [
            0x80, 0x07, 0x06, 0x64, 0x65, 0x6c, 0x6e, 0x6f, 0x73, 0x04, 0x04, 0x05, 0x00, 0x12, 0x43, 0x00, 0x01,
            0x01, 0x01, 0x01, 0x00, 0x0c, 0x02, 0x00, 0x00, 0x00, 0x02, 0x00, 0x00, 0x08, 0x02, 0x00, 0x00, 0x04,
            0x02, 0x00,
        ];
        assert_eq!(decode_nx16(&src, 0).unwrap(), b"noodles");
    }
}
