//! CRAM blocks: header, compression method, lazy decompression.

use crate::error::{Error, Result, fmt_err};
use crate::io::Cursor;
use std::io::Read;

/// Block content type: the SAM header (first container only).
pub const FILE_HEADER: u8 = 0;
/// Block content type: a container's compression header.
pub const COMPRESSION_HEADER: u8 = 1;
/// Block content type: a slice header.
pub const SLICE_HEADER: u8 = 2;
/// Block content type: external data (one or more data series).
pub const EXTERNAL: u8 = 4;
/// Block content type: the slice's core bit stream.
pub const CORE: u8 = 5;

/// A block as stored: header fields and its (still compressed) bytes.
#[derive(Clone, Debug)]
pub struct RawBlock<'a> {
    /// Compression method (0 raw, 1 gzip, 2 bzip2, 3 lzma, 4 rANS 4x8,
    /// 5 rANS Nx16, 6 arith, 7 fqzcomp, 8 tok3).
    pub method: u8,
    /// Content type ([`FILE_HEADER`], [`EXTERNAL`], ...).
    pub content_type: u8,
    /// Content ID: which data series an external block holds.
    pub content_id: i32,
    /// Size once decompressed.
    pub raw_size: usize,
    /// The stored (compressed) bytes.
    pub data: &'a [u8],
}

/// Reads one block header and its bytes (and the CRC32 when `crc`, CRAM 3).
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

/// Name of a compression method.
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

thread_local! {
    /// A gzip decompressor per thread, its tables reused from block to block.
    static GUNZIP: std::cell::RefCell<zflate::Decompressor> = std::cell::RefCell::new(zflate::Decompressor::new());
}

impl RawBlock<'_> {
    /// The block's bytes, decompressed.
    pub fn decode(&self) -> Result<Vec<u8>> {
        // An empty block is empty whatever its method, as in htslib (cram_uncompress_block):
        // htsjdk writes rANS blocks of 0 bytes (hts-specs 1301_slice_aux.cram)
        if self.raw_size == 0 {
            return Ok(Vec::new());
        }
        let out = match self.method {
            0 => self.data.to_vec(),
            1 => {
                // as htslib reads it (libdeflate): one gzip member, which must inflate to
                // the stated size; data after it is ignored
                let mut v = vec![0u8; self.raw_size];
                let n = GUNZIP
                    .with_borrow_mut(|d| d.gzip_decompress(self.data, &mut v))
                    .map_err(|e| Error::Format(format!("block {} (gzip) does not inflate: {e}", self.content_id)))?;
                v.truncate(n);
                v
            }
            2 => {
                let mut v = Vec::with_capacity(self.raw_size);
                bzip2::read::MultiBzDecoder::new(self.data).read_to_end(&mut v)?;
                v
            }
            4 => crate::rans::decode_4x8(self.data)?,
            5 => crate::rans_nx16::decode_nx16(self.data, self.raw_size)?,
            6 => crate::arith::decode(self.data, self.raw_size)?,
            7 => crate::fqzcomp::decode(self.data)?,
            8 => crate::tok3::decode(self.data)?,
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
