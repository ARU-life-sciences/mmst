//! CRAM data-series encodings, and the streams they read from.

use crate::error::{Error, Result, fmt_err};
use crate::io::Cursor;

/// How a data series or tag is encoded.
#[derive(Clone, Debug, PartialEq)]
pub enum Encoding {
    /// Series absent.
    Null,
    /// Values in the external block with this content ID (ITF8 for
    /// integers, raw bytes otherwise).
    External(i32),
    /// Canonical Huffman code in the core bit stream; a single symbol of
    /// length 0 reads no bits.
    Huffman(Huffman),
    /// A length (first encoding), then that many bytes (second encoding).
    ByteArrayLen(Box<Encoding>, Box<Encoding>),
    /// Bytes up to a stop byte, in the external block with this content ID.
    ByteArrayStop(u8, i32),
    /// Fixed-width integer from the core stream.
    Beta {
        /// subtracted from the value read
        offset: i32,
        /// bits per value
        nbits: u32,
    },
    /// Sub-exponential code from the core stream.
    Subexp {
        /// subtracted from the value read
        offset: i32,
        /// code parameter
        k: u32,
    },
    /// Elias gamma code from the core stream.
    Gamma {
        /// subtracted from the value read
        offset: i32,
    },
}

/// Canonical Huffman code.
#[derive(Clone, Debug, PartialEq)]
pub struct Huffman {
    /// (code length, code, symbol), sorted by length then code
    codes: Vec<(u32, u32, i32)>,
    single: Option<i32>,
}

impl Huffman {
    fn new(alphabet: Vec<i32>, lens: Vec<i32>) -> Result<Self> {
        if alphabet.len() != lens.len() || alphabet.is_empty() {
            return fmt_err("bad Huffman alphabet");
        }
        if alphabet.len() == 1 {
            return Ok(Self { codes: vec![(0, 0, alphabet[0])], single: Some(alphabet[0]) });
        }
        let mut syms: Vec<(u32, i32)> = lens.iter().zip(&alphabet).map(|(&l, &s)| (l as u32, s)).collect();
        syms.sort();
        let mut codes = Vec::with_capacity(syms.len());
        let (mut code, mut prev_len) = (0u32, syms[0].0);
        for (i, &(len, s)) in syms.iter().enumerate() {
            if i > 0 {
                code += 1;
            }
            if len > prev_len {
                code <<= len - prev_len;
                prev_len = len;
            }
            codes.push((len, code, s));
        }
        let single = if codes.len() == 1 || codes.iter().all(|c| c.0 == 0) { Some(codes[0].2) } else { None };
        Ok(Self { codes, single })
    }

    fn reads_core(&self) -> bool {
        self.single.is_none()
    }

    fn decode(&self, bits: &mut BitReader) -> Result<i32> {
        if let Some(s) = self.single {
            return Ok(s);
        }
        let (mut code, mut len) = (0u32, 0u32);
        for &(l, c, s) in &self.codes {
            while len < l {
                code = (code << 1) | bits.bit()?;
                len += 1;
            }
            if c == code {
                return Ok(s);
            }
        }
        fmt_err("Huffman code not found")
    }
}

impl Encoding {
    /// Parses an encoding (codec ID and parameters).
    pub fn parse(c: &mut Cursor) -> Result<Self> {
        let id = c.itf8()?;
        let params = c.byte_array()?;
        let mut p = Cursor::new(params);
        Ok(match id {
            0 => Encoding::Null,
            1 => Encoding::External(p.itf8()?),
            3 => {
                let a = p.itf8_array()?;
                let l = p.itf8_array()?;
                Encoding::Huffman(Huffman::new(a, l)?)
            }
            4 => {
                let len = Encoding::parse(&mut p)?;
                let val = Encoding::parse(&mut p)?;
                Encoding::ByteArrayLen(Box::new(len), Box::new(val))
            }
            5 => {
                let stop = p.u8()?;
                Encoding::ByteArrayStop(stop, p.itf8()?)
            }
            6 => Encoding::Beta { offset: p.itf8()?, nbits: p.itf8()? as u32 },
            7 => Encoding::Subexp { offset: p.itf8()?, k: p.itf8()? as u32 },
            9 => Encoding::Gamma { offset: p.itf8()? },
            other => return Err(Error::Unsupported(format!("CRAM encoding {other}"))),
        })
    }

    /// Does decoding consume bits from the shared core block?
    pub fn reads_core(&self) -> bool {
        match self {
            Encoding::Null | Encoding::External(_) | Encoding::ByteArrayStop(..) => false,
            Encoding::Huffman(h) => h.reads_core(),
            Encoding::ByteArrayLen(a, b) => a.reads_core() || b.reads_core(),
            Encoding::Beta { nbits, .. } => *nbits > 0,
            Encoding::Subexp { .. } | Encoding::Gamma { .. } => true,
        }
    }

    /// External blocks this encoding reads.
    pub fn external_ids(&self, out: &mut Vec<i32>) {
        match self {
            Encoding::External(id) | Encoding::ByteArrayStop(_, id) => out.push(*id),
            Encoding::ByteArrayLen(a, b) => {
                a.external_ids(out);
                b.external_ids(out);
            }
            _ => {}
        }
    }
}

/// MSB-first bit reader over the core block.
pub struct BitReader<'a> {
    buf: &'a [u8],
    byte: usize,
    bit: u32,
}

impl<'a> BitReader<'a> {
    /// A reader at the first bit of `buf`.
    pub fn new(buf: &'a [u8]) -> Self {
        Self { buf, byte: 0, bit: 0 }
    }

    /// Next bit.
    #[inline]
    pub fn bit(&mut self) -> Result<u32> {
        let Some(&b) = self.buf.get(self.byte) else {
            return fmt_err("core block exhausted");
        };
        let v = (b >> (7 - self.bit)) & 1;
        self.bit += 1;
        if self.bit == 8 {
            self.bit = 0;
            self.byte += 1;
        }
        Ok(v as u32)
    }

    /// Next `n` bits as an integer, most significant first.
    #[inline]
    pub fn bits(&mut self, n: u32) -> Result<u32> {
        let mut v = 0u32;
        for _ in 0..n {
            v = (v << 1) | self.bit()?;
        }
        Ok(v)
    }
}

/// Where a series' values come from in one slice, resolved once so that
/// each value is a direct read (see [`Streams::resolve`]).
#[derive(Clone, Copy, Debug)]
pub enum Src<'e> {
    /// Nothing stored: every value is 0.
    Null,
    /// Every value is this (a single-symbol Huffman code, or Beta with no bits).
    Const(i32),
    /// ITF8 values or bytes in the external block at this slot (decompressed).
    Ext(usize),
    /// Anything else, decoded through the encoding.
    Other(&'e Encoding),
}

/// The streams of one slice: the core bit stream and external blocks
/// (decompressed on first use).
pub struct Streams<'a> {
    /// The core bit stream.
    pub core: BitReader<'a>,
    ext: Vec<(i32, crate::block::RawBlock<'a>, Option<Vec<u8>>, usize)>,
    /// slot + 1 of content IDs below 64 (0: look further)
    small: [u8; 64],
}

impl<'a> Streams<'a> {
    /// Streams over a slice's core and external blocks.
    pub fn new(core: &'a [u8], ext: Vec<crate::block::RawBlock<'a>>) -> Self {
        let ext: Vec<_> = ext.into_iter().map(|b| (b.content_id, b, None, 0)).collect();
        let mut small = [0u8; 64];
        for (i, e) in ext.iter().enumerate().rev() {
            if (0..64).contains(&e.0) && i < 255 {
                small[e.0 as usize] = i as u8 + 1;
            }
        }
        Self { core: BitReader::new(core), ext, small }
    }

    #[inline]
    fn ext(&mut self, id: i32) -> Result<(&[u8], &mut usize)> {
        let slot = match usize::try_from(id).ok().and_then(|i| self.small.get(i)) {
            Some(&k) if k > 0 => Some(k as usize - 1),
            _ => self.ext.iter().position(|e| e.0 == id),
        };
        let Some(e) = slot.map(|k| &mut self.ext[k]) else {
            return fmt_err(format!("external block {id} missing from slice"));
        };
        if e.2.is_none() {
            e.2 = Some(e.1.decode()?);
        }
        Ok((e.2.as_deref().expect("decoded"), &mut e.3))
    }

    /// Resolves an encoding to a direct source, decompressing its external
    /// block now if the slice has it.
    pub fn resolve<'e>(&mut self, enc: &'e Encoding) -> Result<Src<'e>> {
        Ok(match enc {
            Encoding::Null => Src::Null,
            Encoding::External(id) => match self.slot(*id) {
                Some(k) => {
                    self.ext(*id)?;
                    Src::Ext(k)
                }
                None => Src::Other(enc),
            },
            Encoding::Huffman(h) if h.single.is_some() => Src::Const(h.single.expect("single")),
            Encoding::Beta { offset, nbits: 0 } => Src::Const(-offset),
            e => Src::Other(e),
        })
    }

    #[inline]
    fn slot(&self, id: i32) -> Option<usize> {
        match usize::try_from(id).ok().and_then(|i| self.small.get(i)) {
            Some(&k) if k > 0 => Some(k as usize - 1),
            _ => self.ext.iter().position(|e| e.0 == id),
        }
    }

    /// An integer value from a resolved source.
    #[inline]
    pub fn int_src(&mut self, s: &Src) -> Result<i32> {
        match *s {
            Src::Ext(k) => {
                let e = &mut self.ext[k];
                let buf = e.2.as_deref().unwrap_or(&[]);
                match buf.get(e.3) {
                    Some(&b) if b < 0x80 => {
                        e.3 += 1;
                        Ok(b as i32)
                    }
                    _ => {
                        let mut c = Cursor { buf, pos: e.3 };
                        let v = c.itf8()?;
                        e.3 = c.pos;
                        Ok(v)
                    }
                }
            }
            Src::Const(v) => Ok(v),
            Src::Null => Ok(0),
            Src::Other(enc) => self.int(enc),
        }
    }

    /// A byte value from a resolved source.
    #[inline]
    pub fn byte_src(&mut self, s: &Src) -> Result<u8> {
        match *s {
            Src::Ext(k) => {
                let e = &mut self.ext[k];
                let Some(&b) = e.2.as_deref().and_then(|b| b.get(e.3)) else {
                    return fmt_err("external block exhausted");
                };
                e.3 += 1;
                Ok(b)
            }
            Src::Const(v) => Ok(v as u8),
            Src::Null => Ok(0),
            Src::Other(enc) => self.byte(enc),
        }
    }

    /// An integer value.
    pub fn int(&mut self, enc: &Encoding) -> Result<i32> {
        match enc {
            Encoding::External(id) => {
                let (buf, pos) = self.ext(*id)?;
                let mut c = Cursor { buf, pos: *pos };
                let v = c.itf8()?;
                *pos = c.pos;
                Ok(v)
            }
            Encoding::Huffman(h) => h.decode(&mut self.core),
            Encoding::Beta { offset, nbits } => Ok(self.core.bits(*nbits)? as i32 - offset),
            Encoding::Gamma { offset } => {
                let mut n = 0;
                while self.core.bit()? == 0 {
                    n += 1;
                    if n > 31 {
                        return fmt_err("gamma code too long");
                    }
                }
                let v = (1u32 << n) | self.core.bits(n)?;
                Ok(v as i32 - offset)
            }
            Encoding::Subexp { offset, k } => {
                let mut i = 0u32;
                while self.core.bit()? == 1 {
                    i += 1;
                    if i > 32 {
                        return fmt_err("subexp code too long");
                    }
                }
                let v = if i == 0 {
                    self.core.bits(*k)?
                } else {
                    let b = i + k - 1;
                    (1u32 << b) | self.core.bits(b)?
                };
                Ok(v as i32 - offset)
            }
            Encoding::Null => Ok(0),
            e => fmt_err(format!("integer series with {e:?}")),
        }
    }

    /// A byte value.
    pub fn byte(&mut self, enc: &Encoding) -> Result<u8> {
        match enc {
            Encoding::External(id) => {
                let (buf, pos) = self.ext(*id)?;
                let Some(&b) = buf.get(*pos) else { return fmt_err("external block exhausted") };
                *pos += 1;
                Ok(b)
            }
            _ => Ok(self.int(enc)? as u8),
        }
    }

    /// A byte array; `n` is the length for encodings that do not carry one.
    pub fn bytes(&mut self, enc: &Encoding, n: usize, out: &mut Vec<u8>) -> Result<()> {
        match enc {
            Encoding::ByteArrayStop(stop, id) => {
                let (buf, pos) = self.ext(*id)?;
                let rest = &buf[(*pos).min(buf.len())..];
                let Some(k) = rest.iter().position(|b| b == stop) else {
                    return fmt_err("byte array without its stop byte");
                };
                out.extend_from_slice(&rest[..k]);
                *pos += k + 1;
                Ok(())
            }
            Encoding::ByteArrayLen(len, val) => {
                let n = self.int(len)?;
                if n < 0 {
                    return fmt_err("negative byte array length");
                }
                self.bytes(val, n as usize, out)
            }
            Encoding::External(id) => {
                let (buf, pos) = self.ext(*id)?;
                if *pos + n > buf.len() {
                    return fmt_err("external block exhausted");
                }
                out.extend_from_slice(&buf[*pos..*pos + n]);
                *pos += n;
                Ok(())
            }
            Encoding::Null => Ok(()),
            _ => {
                for _ in 0..n {
                    out.push(self.int(enc)? as u8);
                }
                Ok(())
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn canonical_huffman() {
        // lengths: A=1, B=2, C=3, D=3 -> codes 0, 10, 110, 111
        let h = Huffman::new(vec![65, 66, 67, 68], vec![1, 2, 3, 3]).unwrap();
        let data = [0b0101_1011, 0b1000_0000]; // 0 10 110 111 0...
        let mut b = BitReader::new(&data);
        let got: Vec<i32> = (0..5).map(|_| h.decode(&mut b).unwrap()).collect();
        assert_eq!(got, vec![65, 66, 67, 68, 65]);
        let one = Huffman::new(vec![7], vec![0]).unwrap();
        assert!(!one.reads_core());
    }
}
