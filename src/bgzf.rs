//! BGZF compression: gzip in independent blocks of at most 64 KiB, which
//! any gzip reader can read and htslib can index. Blocks compress
//! independently, so output can be compressed on many threads and the
//! pieces concatenated in order. Finish a file with [`EOF`].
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

use flate2::Compression;
use std::io::Write;

/// Uncompressed bytes per block (as bgzip: room for incompressible data).
pub const BLOCK: usize = 0xff00;

/// The empty block that ends a BGZF file.
pub const EOF: &[u8; 28] = b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00";

/// Appends `data` to `out` as BGZF blocks at `level` (0-9).
pub fn compress(data: &[u8], level: u32, out: &mut Vec<u8>) {
    for chunk in data.chunks(BLOCK) {
        block(chunk, level, out);
    }
}

/// Appends one BGZF block holding `data` (at most [`BLOCK`] bytes).
pub fn block(data: &[u8], level: u32, out: &mut Vec<u8>) {
    debug_assert!(data.len() <= BLOCK);
    let start = out.len();
    out.extend_from_slice(&[0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0, 0, 0]);
    let body = out.len();
    let mut e = flate2::write::DeflateEncoder::new(std::mem::take(out), Compression::new(level.min(9)));
    e.write_all(data).expect("writing to memory");
    *out = e.finish().expect("writing to memory");
    if out.len() - body > 65536 - 26 {
        // incompressible: store it
        out.truncate(body);
        let mut e = flate2::write::DeflateEncoder::new(std::mem::take(out), Compression::none());
        e.write_all(data).expect("writing to memory");
        *out = e.finish().expect("writing to memory");
    }
    let mut crc = flate2::Crc::new();
    crc.update(data);
    out.extend_from_slice(&crc.sum().to_le_bytes());
    out.extend_from_slice(&(data.len() as u32).to_le_bytes());
    let bsize = (out.len() - start - 1) as u16;
    out[start + 16..start + 18].copy_from_slice(&bsize.to_le_bytes());
}
