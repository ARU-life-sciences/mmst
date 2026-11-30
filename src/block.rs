//! CRAM blocks: header, compression method, lazy decompression.

use crate::error::{Error, Result, fmt_err};
use crate::io::Cursor;
use std::io::Read;

/// Block content types.
pub const FILE_HEADER: u8 = 0;
pub const COMPRESSION_HEADER: u8 = 1;
pub const SLICE_HEADER: u8 = 2;
pub const EXTERNAL: u8 = 4;
pub const CORE: u8 = 5;

/// A block as stored: header fields and its (still compressed) bytes.
#[derive(Clone, Debug)]
pub struct RawBlock<'a> {
    pub method: u8,
    pub content_type: u8,
    pub content_id: i32,
    pub raw_size: usize,
    pub data: &'a [u8],
}

pub fn read_block<'a>(c: &mut Cursor<'a>, crc: bool) -> Result<RawBlock<'a>> {
    let method = c.u8()?;
    let content_type = c.u8()?;
    let content_id = c.itf8()?;
    let size = c.itf8()?;
    let raw_size = c.itf8()?;
    if size < 0 || raw_size < 0 {
        return fmt_err("negative block size");
    }
    let data = c.bytes(size as usize)?;
    if crc {
        c.bytes(4)?;
    }
    Ok(RawBlock { method, content_type, content_id, raw_size: raw_size as usize, data })
}

pub fn method_name(m: u8) -> &'static str {
    match m {
        0 => "raw",
        1 => "gzip",
        2 => "bzip2",
        3 => "lzma",
        4 => "rans4x8",
        5 => "ransNx16",
        6 => "arith",
        7 => "fqzcomp",
        8 => "tok3",
        _ => "unknown",
    }
}

impl RawBlock<'_> {
    /// The block's bytes, decompressed.
    pub fn decode(&self) -> Result<Vec<u8>> {
        let out = match self.method {
            0 => self.data.to_vec(),
            1 => {
                let mut v = Vec::with_capacity(self.raw_size);
                flate2::read::MultiGzDecoder::new(self.data).read_to_end(&mut v)?;
                v
            }
            2 => {
                let mut v = Vec::with_capacity(self.raw_size);
                bzip2::read::MultiBzDecoder::new(self.data).read_to_end(&mut v)?;
                v
            }
            4 => crate::rans::decode_4x8(self.data)?,
            5 => crate::rans_nx16::decode_nx16(self.data, self.raw_size)?,
            m => {
                return Err(Error::Unsupported(format!(
                    "block compression {} (method {m}) in block {}",
                    method_name(m),
                    self.content_id
                )));
            }
        };
        if out.len() != self.raw_size {
            return fmt_err(format!(
                "block {} ({}) decoded to {} bytes, header says {}",
                self.content_id,
                method_name(self.method),
                out.len(),
                self.raw_size
            ));
        }
        Ok(out)
    }
}
