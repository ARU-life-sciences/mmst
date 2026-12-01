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

// ---------------------------------------------------------------- encoding

/// Big-endian 7-bits-per-byte integer (the inverse of [`uint7`]).
pub(crate) fn put_uint7(out: &mut Vec<u8>, v: u32) {
    let mut groups = [0u8; 5];
    let mut n = 0;
    let mut x = v;
    loop {
        groups[n] = (x & 0x7F) as u8;
        n += 1;
        x >>= 7;
        if x == 0 {
            break;
        }
    }
    for i in (0..n).rev() {
        out.push(groups[i] | if i > 0 { 0x80 } else { 0 });
    }
}

/// The symbol set, as [`alphabet`] reads it.
fn put_alphabet(present: &[bool; 256], out: &mut Vec<u8>) {
    let mut rle = 0usize;
    for j in 0..256 {
        if !present[j] {
            continue;
        }
        if rle > 0 {
            rle -= 1;
            continue;
        }
        out.push(j as u8);
        if j > 0 && present[j - 1] {
            let mut k = j + 1;
            while k < 256 && present[k] {
                k += 1;
            }
            rle = k - (j + 1);
            out.push(rle as u8);
        }
    }
    out.push(0);
}

/// Counts scaled to sum to exactly 2^bits, every present symbol at least 1.
fn scale(c: &[u32; 256], bits: u32) -> [u32; 256] {
    let total: u64 = c.iter().map(|&x| x as u64).sum();
    let target = 1u32 << bits;
    let mut f = [0u32; 256];
    if total == 0 {
        return f;
    }
    let mut sum = 0u32;
    for s in 0..256 {
        if c[s] > 0 {
            f[s] = (((c[s] as u64 * target as u64 + total / 2) / total) as u32).max(1);
            sum += f[s];
        }
    }
    while sum != target {
        let m = (0..256).max_by_key(|&s| f[s]).expect("a symbol");
        if sum < target {
            f[m] += target - sum;
            sum = target;
        } else {
            let d = (sum - target).min(f[m] - 1);
            if d == 0 {
                break;
            }
            f[m] -= d;
            sum -= d;
        }
    }
    f
}

/// A symbol's encoding constants: division by the frequency done as a
/// multiplication by its reciprocal (as in ryg's rans_byte.h).
#[derive(Clone, Copy, Default)]
struct Sym {
    x_max: u32,
    rcp_freq: u32,
    bias: u32,
    cmpl_freq: u16,
    rcp_shift: u16,
}

impl Sym {
    fn new(start: u32, freq: u32, bits: u32) -> Self {
        if freq == 0 {
            return Sym::default();
        }
        let x_max = freq << (31 - bits);
        let cmpl_freq = ((1u32 << bits) - freq) as u16;
        if freq < 2 {
            Sym { x_max, rcp_freq: !0, rcp_shift: 0, bias: start + (1 << bits) - 1, cmpl_freq }
        } else {
            let mut shift = 0;
            while freq > 1 << shift {
                shift += 1;
            }
            let rcp_freq = (((1u64 << (shift + 31)) + freq as u64 - 1) / freq as u64) as u32;
            Sym { x_max, rcp_freq, rcp_shift: (shift - 1) as u16, bias: start, cmpl_freq }
        }
    }
}

/// 16-bit words written backwards from the end of a buffer with room for
/// one per symbol (a symbol emits at most one).
struct Words {
    buf: Vec<u16>,
    at: usize,
}

impl Words {
    fn new(symbols: usize) -> Self {
        Words { buf: vec![0; symbols + 1], at: symbols + 1 }
    }
}

/// Encodes one symbol into state `x`, emitting a 16-bit word when needed.
#[inline(always)]
fn put(x: &mut u32, s: &Sym, w: &mut Words) {
    if *x >= s.x_max {
        w.at -= 1;
        w.buf[w.at] = *x as u16;
        *x >>= 16;
    }
    let q = (((*x as u64) * s.rcp_freq as u64) >> 32) as u32 >> s.rcp_shift;
    *x = *x + s.bias + q * s.cmpl_freq as u32;
}

/// The states (state 0 first) and the words in stream order.
fn flush(st: &[u32], w: Words, out: &mut Vec<u8>) {
    let words = &w.buf[w.at..];
    out.reserve(4 * st.len() + 2 * words.len());
    for x in st {
        out.extend_from_slice(&x.to_le_bytes());
    }
    for v in words {
        out.extend_from_slice(&v.to_le_bytes());
    }
}

fn syms(f: &[u32; 256], bits: u32) -> [Sym; 256] {
    let mut t = [Sym::default(); 256];
    let mut start = 0;
    for s in 0..256 {
        t[s] = Sym::new(start, f[s], bits);
        start += f[s];
    }
    t
}

/// Byte counts, in four tables so runs of one byte do not wait on the
/// previous increment.
pub(crate) fn histogram(data: &[u8]) -> [u32; 256] {
    let mut h = [[0u32; 256]; 4];
    let mut it = data.chunks_exact(4);
    for c in &mut it {
        h[0][c[0] as usize] += 1;
        h[1][c[1] as usize] += 1;
        h[2][c[2] as usize] += 1;
        h[3][c[3] as usize] += 1;
    }
    for &b in it.remainder() {
        h[0][b as usize] += 1;
    }
    std::array::from_fn(|s| h[0][s] + h[1][s] + h[2][s] + h[3][s])
}

/// Order-0 body: frequency table, states, words.
fn enc_order0(data: &[u8], n: usize, out: &mut Vec<u8>) {
    const BITS: u32 = 12;
    let mut c = histogram(data);
    if data.is_empty() {
        c[0] = 1;
    }
    let f = scale(&c, BITS);
    let present: [bool; 256] = std::array::from_fn(|s| f[s] > 0);
    put_alphabet(&present, out);
    for s in 0..256 {
        if present[s] {
            put_uint7(out, f[s]);
        }
    }
    let t = syms(&f, BITS);
    let mut words = Words::new(data.len());
    let mut st = vec![1u32 << 15; n];
    let whole = data.len() / n * n;
    for p in (whole..data.len()).rev() {
        put(&mut st[p % n], &t[data[p] as usize], &mut words);
    }
    if n == 4 {
        let mut x = [st[0], st[1], st[2], st[3]];
        for ch in data[..whole].chunks_exact(4).rev() {
            put(&mut x[3], &t[ch[3] as usize], &mut words);
            put(&mut x[2], &t[ch[2] as usize], &mut words);
            put(&mut x[1], &t[ch[1] as usize], &mut words);
            put(&mut x[0], &t[ch[0] as usize], &mut words);
        }
        st.copy_from_slice(&x);
    } else {
        for p in (0..whole).rev() {
            put(&mut st[p % n], &t[data[p] as usize], &mut words);
        }
    }
    flush(&st, words, out);
}

/// Order-1 body: header byte, frequency tables, states, words. State j
/// codes the j-th quarter of the data (the last also the remainder), each
/// starting from context 0.
fn enc_order1(data: &[u8], n: usize, out: &mut Vec<u8>) {
    const BITS: u32 = 12;
    let q = data.len() / n;
    // contexts are symbols of the data or 0: count rows only for those
    let mut present = [false; 256];
    present[0] = true;
    for (s, &c) in histogram(data).iter().enumerate() {
        present[s] |= c > 0;
    }
    let mut row = [u8::MAX; 256];
    let alpha: Vec<usize> = (0..256).filter(|&s| present[s]).collect();
    for (i, &s) in alpha.iter().enumerate() {
        row[s] = i as u8;
    }
    let mut c = vec![[0u32; 256]; alpha.len()];
    // a run adds to one count: count it once
    for j in 0..n {
        let seg = &data[j * q..if j == n - 1 { data.len() } else { (j + 1) * q }];
        let mut prev = 0u8;
        let mut i = 0;
        while i < seg.len() {
            let b = seg[i];
            let mut k = i + 1;
            while k < seg.len() && seg[k] == b {
                k += 1;
            }
            c[row[prev as usize] as usize][b as usize] += 1;
            c[row[b as usize] as usize][b as usize] += (k - i - 1) as u32;
            prev = b;
            i = k;
        }
    }
    if data.is_empty() {
        c[0][0] = 1;
    }
    // context 0 starts every segment, so the alphabet always lists it
    let f: Vec<[u32; 256]> = c.iter().map(|r| if r.iter().any(|&x| x > 0) { scale(r, BITS) } else { [0; 256] }).collect();
    let mut table = Vec::new();
    put_alphabet(&present, &mut table);
    for &x in &alpha {
        let fx = &f[row[x] as usize];
        let mut i = 0;
        while i < alpha.len() {
            let v = fx[alpha[i]];
            put_uint7(&mut table, v);
            i += 1;
            if v == 0 {
                let mut run = 0;
                while i < alpha.len() && fx[alpha[i]] == 0 && run < 255 {
                    run += 1;
                    i += 1;
                }
                table.push(run as u8);
            }
        }
    }
    // the table itself order-0 coded when that is smaller
    let mut packed = Vec::new();
    if table.len() > 64 {
        enc_order0(&table, 4, &mut packed);
    }
    if !packed.is_empty() && packed.len() + 6 < table.len() {
        out.push((BITS << 4) as u8 | 1);
        put_uint7(out, table.len() as u32);
        put_uint7(out, packed.len() as u32);
        out.extend_from_slice(&packed);
    } else {
        out.push((BITS << 4) as u8);
        out.extend_from_slice(&table);
    }
    // encoding constants for the contexts in use
    let t: Vec<[Sym; 256]> = f.iter().map(|fx| syms(fx, BITS)).collect();
    let sym = |ctx: u8, s: u8| -> &Sym { &t[row[ctx as usize] as usize][s as usize] };
    let mut words = Words::new(data.len());
    let mut st = vec![1u32 << 15; n];
    // the tail continues state n-1's segment and is decoded last
    for p in (n * q..data.len()).rev() {
        let ctx = if p == (n - 1) * q { 0 } else { data[p - 1] };
        put(&mut st[n - 1], sym(ctx, data[p]), &mut words);
    }
    if q > 0 {
        for i in (1..q).rev() {
            for j in (0..n).rev() {
                let p = j * q + i;
                put(&mut st[j], sym(data[p - 1], data[p]), &mut words);
            }
        }
        for j in (0..n).rev() {
            put(&mut st[j], sym(0, data[j * q]), &mut words);
        }
    }
    flush(&st, words, out);
}

/// Bit-packs data of at most 16 distinct symbols; returns (symbol map, packed).
fn pack(data: &[u8]) -> Option<(Vec<u8>, Vec<u8>)> {
    let mut present = [false; 256];
    data.iter().for_each(|&b| present[b as usize] = true);
    let map: Vec<u8> = (0..=255u8).filter(|&s| present[s as usize]).collect();
    if map.is_empty() || map.len() > 16 {
        return None;
    }
    let mut idx = [0u8; 256];
    for (i, &s) in map.iter().enumerate() {
        idx[s as usize] = i as u8;
    }
    let per_byte = match map.len() {
        1 => return Some((map, Vec::new())),
        2 => 8,
        3..=4 => 4,
        _ => 2,
    };
    let shift = 8 / per_byte;
    let packed = data
        .chunks(per_byte)
        .map(|c| c.iter().enumerate().fold(0u8, |b, (k, &s)| b | idx[s as usize] << (k * shift)))
        .collect();
    Some((map, packed))
}

/// Run-length codes symbols that come in runs: (metadata, literals).
fn rle(data: &[u8]) -> Option<(Vec<u8>, Vec<u8>)> {
    // a symbol is worth run-coding when its runs are long on average
    let mut count = [0u64; 256];
    let mut runs = [0u64; 256];
    let mut prev: Option<u8> = None;
    for &b in data {
        count[b as usize] += 1;
        if prev != Some(b) {
            runs[b as usize] += 1;
        }
        prev = Some(b);
    }
    let is_run: Vec<bool> = (0..256).map(|s| runs[s] > 0 && count[s] >= 2 * runs[s]).collect();
    let k = is_run.iter().filter(|&&x| x).count();
    if k == 0 {
        return None;
    }
    let mut meta = Vec::new();
    meta.push(if k == 256 { 0 } else { k as u8 });
    for s in 0..256 {
        if is_run[s] {
            meta.push(s as u8);
        }
    }
    let mut lits = Vec::with_capacity(data.len() / 2);
    let mut i = 0;
    while i < data.len() {
        let s = data[i];
        lits.push(s);
        if is_run[s as usize] {
            let mut j = i + 1;
            while j < data.len() && data[j] == s {
                j += 1;
            }
            put_uint7(&mut meta, (j - i - 1) as u32);
            i = j;
        } else {
            i += 1;
        }
    }
    Some((meta, lits))
}

/// A rANS Nx16 stream with the given order and optional transforms (4
/// interleaved states).
pub fn encode_nx16(data: &[u8], order: u8, use_pack: bool, use_rle: bool) -> Vec<u8> {
    const N: usize = 4;
    let mut flags = if order == 1 { ORDER } else { 0 };
    let mut body = data.to_vec();
    let mut head = Vec::new();
    if use_pack && let Some((map, packed)) = pack(&body) {
        flags |= PACK;
        head.push(map.len() as u8);
        head.extend_from_slice(&map);
        put_uint7(&mut head, packed.len() as u32);
        body = packed;
    }
    if use_rle && let Some((meta, lits)) = rle(&body) {
        flags |= RLE;
        let mut packed = Vec::new();
        if meta.len() > 64 {
            enc_order0(&meta, N, &mut packed);
        }
        if !packed.is_empty() && packed.len() + 4 < meta.len() {
            // run metadata order-0 coded (h & 1 = 0)
            put_uint7(&mut head, (meta.len() as u32) << 1);
            put_uint7(&mut head, lits.len() as u32);
            put_uint7(&mut head, packed.len() as u32);
            head.extend_from_slice(&packed);
        } else {
            // stored raw (h & 1 = 1)
            put_uint7(&mut head, ((meta.len() as u32) << 1) | 1);
            put_uint7(&mut head, lits.len() as u32);
            head.extend_from_slice(&meta);
        }
        body = lits;
    }
    let mut out = vec![flags];
    put_uint7(&mut out, data.len() as u32);
    out.extend_from_slice(&head);
    if body.is_empty() {
        // nothing left to entropy-code (a single packed symbol)
        out[0] |= CAT;
        return out;
    }
    if order == 1 {
        enc_order1(&body, N, &mut out);
    } else {
        enc_order0(&body, N, &mut out);
    }
    out
}

/// `k` interleaved lanes (byte i to lane i % k), each coded on its own
/// with the smallest of order 0 and 1: for arrays of little-endian
/// integers, whose high bytes are mostly zero.
pub fn encode_stripe(data: &[u8], k: usize) -> Vec<u8> {
    let k = k.clamp(1, 255);
    let mut out = vec![STRIPE];
    put_uint7(&mut out, data.len() as u32);
    out.push(k as u8);
    let mut subs = Vec::with_capacity(k);
    for i in 0..k {
        let lane: Vec<u8> = data.iter().skip(i).step_by(k).copied().collect();
        let mut best: Option<Vec<u8>> = None;
        for (o, p, r) in [(0, false, false), (1, false, false)] {
            let mut e = encode_nx16(&lane, o, p, r);
            // the decoder passes each lane's size: drop it
            e = without_size(&e);
            if best.as_ref().is_none_or(|b| e.len() < b.len()) {
                best = Some(e);
            }
        }
        subs.push(best.expect("a codec"));
    }
    for s in &subs {
        put_uint7(&mut out, s.len() as u32);
    }
    for s in subs {
        out.extend_from_slice(&s);
    }
    out
}

/// The same stream with NO_SIZE set and the size field removed.
fn without_size(e: &[u8]) -> Vec<u8> {
    let mut c = Cursor::new(&e[1..]);
    let _ = uint7(&mut c);
    let at = e.len() - c.remaining();
    let mut v = Vec::with_capacity(e.len());
    v.push(e[0] | NO_SIZE);
    v.extend_from_slice(&e[at..]);
    v
}

#[cfg(test)]
mod enc_tests {
    use super::*;

    #[test]
    fn round_trip() {
        let mut x = 99u64;
        let mut rnd = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let mut cases: Vec<Vec<u8>> = vec![vec![], vec![5], vec![1, 2, 3], vec![7; 1000], b"AACCGGTTNNNN".repeat(50)];
        for n in [3usize, 4, 5, 31, 32, 33, 1000, 65_537] {
            cases.push((0..n).map(|_| b"FF:,F#"[(rnd() % 6) as usize]).collect());
            cases.push((0..n).map(|_| (rnd() % 256) as u8).collect());
            // runs of a few symbols, as quantised qualities
            let mut v = Vec::new();
            while v.len() < n {
                let s = b"!+5?"[(rnd() % 4) as usize];
                let r = 1 + (rnd() % 40) as usize;
                v.extend(std::iter::repeat_n(s, r));
            }
            v.truncate(n);
            cases.push(v);
        }
        for d in &cases {
            for order in [0, 1] {
                for (p, r) in [(false, false), (true, false), (false, true), (true, true)] {
                    let enc = encode_nx16(d, order, p, r);
                    assert_eq!(&decode_nx16(&enc, 0).unwrap(), d, "order {order} pack {p} rle {r}, {} bytes", d.len());
                }
            }
            for k in [1, 2, 4] {
                assert_eq!(&decode_nx16(&encode_stripe(d, k), 0).unwrap(), d, "stripe {k}, {} bytes", d.len());
            }
        }
    }
}
