//! BGZF compression: gzip in independent blocks of at most 64 KiB, which
//! any gzip reader can read and htslib can index. Blocks compress
//! independently, so output can be compressed on many threads and the
//! pieces concatenated in order. Finish a file with [`EOF`].
//!
//! The blocks are compressed with libdeflate, through the mm* tools' shared
//! writer ([`mmio::bgzf`]); for a whole file written from one thread,
//! [`mmio::bgzf::ParWriter`] compresses on worker threads.
//!
//! ```
//! let data = b"@r1\nACGT\n+\nFFFF\n".repeat(10_000);
//! let mut gz = Vec::new();
//! mmst::bgzf::compress(&data, 1, &mut gz);
//! gz.extend_from_slice(mmst::bgzf::EOF);
//! let mut back = Vec::new();
//! use std::io::Read;
//! flate2::read::MultiGzDecoder::new(&gz[..]).read_to_end(&mut back).unwrap();
//! assert_eq!(back, data);
//! ```

/// Uncompressed bytes per block (as bgzip: room for incompressible data).
pub const BLOCK: usize = mmio::bgzf::BLOCK_DATA;

/// The empty block that ends a BGZF file.
pub const EOF: &[u8; 28] = &mmio::bgzf::EOF;

/// Appends `data` to `out` as BGZF blocks of [`BLOCK`] bytes (the last one
/// shorter) at `level`: libdeflate's, 0-12 (higher means 12). Up to 0.2.4
/// this was zlib-rs, 0-9, whose sizes libdeflate's match within 0.2%, except
/// at level 1, where libdeflate's files are about 40% smaller.
pub fn compress(data: &[u8], level: u32, out: &mut Vec<u8>) {
    mmio::bgzf::compress(data, level, out);
}

/// Appends one BGZF block holding `data` (at most [`BLOCK`] bytes) at
/// `level`, as [`compress`].
pub fn block(data: &[u8], level: u32, out: &mut Vec<u8>) {
    mmio::bgzf::Compressor::new(level).block(data, out);
}
