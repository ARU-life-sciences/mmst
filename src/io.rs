//! Byte cursor with CRAM's integer encodings (ITF8, LTF8, little-endian).

use crate::error::{Result, fmt_err};

/// A position in a byte buffer.
#[derive(Clone, Debug)]
pub struct Cursor<'a> {
    /// The buffer.
    pub buf: &'a [u8],
    /// The next byte to read.
    pub pos: usize,
}

impl<'a> Cursor<'a> {
    /// A cursor at the start of `buf`.
    pub fn new(buf: &'a [u8]) -> Self {
        Self { buf, pos: 0 }
    }

    /// Bytes left.
    pub fn remaining(&self) -> usize {
        self.buf.len() - self.pos
    }

    /// True when no bytes are left.
    pub fn is_empty(&self) -> bool {
        self.pos >= self.buf.len()
    }

    /// Next byte.
    #[inline]
    pub fn u8(&mut self) -> Result<u8> {
        match self.buf.get(self.pos) {
            Some(&b) => {
                self.pos += 1;
                Ok(b)
            }
            None => fmt_err("unexpected end of data"),
        }
    }

    /// Next byte, without moving.
    #[inline]
    pub fn peek(&self) -> Option<u8> {
        self.buf.get(self.pos).copied()
    }

    /// Next `n` bytes.
    #[inline]
    pub fn bytes(&mut self, n: usize) -> Result<&'a [u8]> {
        if n > self.remaining() {
            return fmt_err(format!("need {n} bytes, {} left", self.remaining()));
        }
        let s = &self.buf[self.pos..self.pos + n];
        self.pos += n;
        Ok(s)
    }

    /// Little-endian u32.
    pub fn u32_le(&mut self) -> Result<u32> {
        let b = self.bytes(4)?;
        Ok(u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }

    /// Little-endian i32.
    pub fn i32_le(&mut self) -> Result<i32> {
        Ok(self.u32_le()? as i32)
    }

    /// ITF8: 1-5 bytes, the leading bits giving the length.
    #[inline]
    pub fn itf8(&mut self) -> Result<i32> {
        let b0 = self.u8()? as u32;
        let v = if b0 < 0x80 {
            b0
        } else if b0 < 0xC0 {
            ((b0 & 0x3F) << 8) | self.u8()? as u32
        } else if b0 < 0xE0 {
            let b = self.bytes(2)?;
            ((b0 & 0x1F) << 16) | (b[0] as u32) << 8 | b[1] as u32
        } else if b0 < 0xF0 {
            let b = self.bytes(3)?;
            ((b0 & 0x0F) << 24) | (b[0] as u32) << 16 | (b[1] as u32) << 8 | b[2] as u32
        } else {
            let b = self.bytes(4)?;
            ((b0 & 0x0F) << 28) | (b[0] as u32) << 20 | (b[1] as u32) << 12 | (b[2] as u32) << 4 | (b[3] as u32 & 0x0F)
        };
        Ok(v as i32)
    }

    /// LTF8: 1-9 bytes.
    pub fn ltf8(&mut self) -> Result<i64> {
        let b0 = self.u8()? as u64;
        let (n, init) = if b0 < 0x80 {
            return Ok(b0 as i64);
        } else if b0 < 0xC0 {
            (1, b0 & 0x3F)
        } else if b0 < 0xE0 {
            (2, b0 & 0x1F)
        } else if b0 < 0xF0 {
            (3, b0 & 0x0F)
        } else if b0 < 0xF8 {
            (4, b0 & 0x07)
        } else if b0 < 0xFC {
            (5, b0 & 0x03)
        } else if b0 < 0xFE {
            (6, b0 & 0x01)
        } else if b0 < 0xFF {
            (7, 0)
        } else {
            (8, 0)
        };
        let mut v = init;
        for &b in self.bytes(n)? {
            v = (v << 8) | b as u64;
        }
        Ok(v as i64)
    }

    /// An ITF8 count followed by that many ITF8 values.
    pub fn itf8_array(&mut self) -> Result<Vec<i32>> {
        let n = self.itf8()?;
        if n < 0 || n as usize > self.remaining() {
            return fmt_err(format!("bad array length {n}"));
        }
        (0..n).map(|_| self.itf8()).collect()
    }

    /// An ITF8 length followed by that many bytes.
    pub fn byte_array(&mut self) -> Result<&'a [u8]> {
        let n = self.itf8()?;
        if n < 0 {
            return fmt_err("negative byte array length");
        }
        self.bytes(n as usize)
    }
}

/// Appends `v` as ITF8.
pub fn put_itf8(out: &mut Vec<u8>, v: i32) {
    let v = v as u32;
    if v < 0x80 {
        out.push(v as u8);
    } else if v < 0x4000 {
        out.extend_from_slice(&[0x80 | (v >> 8) as u8, v as u8]);
    } else if v < 0x20_0000 {
        out.extend_from_slice(&[0xC0 | (v >> 16) as u8, (v >> 8) as u8, v as u8]);
    } else if v < 0x1000_0000 {
        out.extend_from_slice(&[0xE0 | (v >> 24) as u8, (v >> 16) as u8, (v >> 8) as u8, v as u8]);
    } else {
        out.extend_from_slice(&[0xF0 | (v >> 28) as u8, (v >> 20) as u8, (v >> 12) as u8, (v >> 4) as u8, (v & 0xF) as u8]);
    }
}

/// Appends `v` as LTF8.
pub fn put_ltf8(out: &mut Vec<u8>, v: i64) {
    let u = v as u64;
    if u < 0x80 {
        out.push(u as u8);
    } else if u < 0x4000 {
        out.extend_from_slice(&[0x80 | (u >> 8) as u8, u as u8]);
    } else if u < 0x20_0000 {
        out.extend_from_slice(&[0xC0 | (u >> 16) as u8, (u >> 8) as u8, u as u8]);
    } else if u < 0x1000_0000 {
        out.extend_from_slice(&[0xE0 | (u >> 24) as u8, (u >> 16) as u8, (u >> 8) as u8, u as u8]);
    } else if u < 0x8_0000_0000 {
        out.push(0xF0 | (u >> 32) as u8);
        out.extend_from_slice(&(u as u32).to_be_bytes());
    } else if u < 0x400_0000_0000 {
        out.push(0xF8 | (u >> 40) as u8);
        out.extend_from_slice(&u.to_be_bytes()[3..]);
    } else if u < 0x2_0000_0000_0000 {
        out.push(0xFC | (u >> 48) as u8);
        out.extend_from_slice(&u.to_be_bytes()[2..]);
    } else if u < 0x100_0000_0000_0000 {
        out.push(0xFE);
        out.extend_from_slice(&u.to_be_bytes()[1..]);
    } else {
        out.push(0xFF);
        out.extend_from_slice(&u.to_be_bytes());
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn enc_itf8(v: i32) -> Vec<u8> {
        let v = v as u32;
        if v < 0x80 {
            vec![v as u8]
        } else if v < 0x4000 {
            vec![0x80 | (v >> 8) as u8, v as u8]
        } else if v < 0x20_0000 {
            vec![0xC0 | (v >> 16) as u8, (v >> 8) as u8, v as u8]
        } else if v < 0x1000_0000 {
            vec![0xE0 | (v >> 24) as u8, (v >> 16) as u8, (v >> 8) as u8, v as u8]
        } else {
            vec![0xF0 | (v >> 28) as u8, (v >> 20) as u8, (v >> 12) as u8, (v >> 4) as u8, (v & 0xF) as u8]
        }
    }

    #[test]
    fn itf8_roundtrip() {
        for v in [0, 1, 127, 128, 16383, 16384, 2_097_151, 2_097_152, 268_435_455, 268_435_456, i32::MAX, -1, -2, i32::MIN] {
            let b = enc_itf8(v);
            assert_eq!(Cursor::new(&b).itf8().unwrap(), v, "{v}");
            let mut p = Vec::new();
            put_itf8(&mut p, v);
            assert_eq!(p, b, "{v}");
        }
    }

    #[test]
    fn ltf8_round_trip() {
        for v in [0i64, 1, 127, 128, 16383, 16384, 1 << 21, (1 << 28) - 1, 1 << 28, 1 << 35, 1 << 42, 1 << 49, 1 << 56, i64::MAX, -1] {
            let mut b = Vec::new();
            put_ltf8(&mut b, v);
            assert_eq!(Cursor::new(&b).ltf8().unwrap(), v, "{v}");
        }
    }

    #[test]
    fn ltf8_values() {
        assert_eq!(Cursor::new(&[0x05]).ltf8().unwrap(), 5);
        assert_eq!(Cursor::new(&[0x81, 0x00]).ltf8().unwrap(), 256);
        assert_eq!(Cursor::new(&[0xFF, 0, 0, 0, 0, 0, 0, 1, 0]).ltf8().unwrap(), 256);
    }
}
