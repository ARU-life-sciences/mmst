#![warn(missing_docs)]
//! A minimal SAM/BAM/CRAM toolkit that decodes only the fields you need.
//!
//! CRAM stores each field (flags, positions, mapping quality, names, bases,
//! qualities, tags) as its own data series, usually in its own compressed
//! block. mmst decodes the series asked for in a [`Want`]. It also decodes
//! those it cannot skip: series in the shared core bit stream, and series
//! sharing a block with a wanted one. Blocks nothing reads are never
//! decompressed, so positions and mates can be read from a Hi-C CRAM
//! without touching names or qualities.
//!
//! Supported:
//! - **Formats:** CRAM 3.0 and 3.1.
//! - **Encodings:** all CRAM 3.0 encodings ([`encoding`]).
//! - **Block codecs:**
//!   - raw;
//!   - gzip (zlib-rs);
//!   - bzip2 (libbz2-rs-sys);
//!   - rANS 4x8 ([`rans`]);
//!   - rANS Nx16 ([`rans_nx16`]).
//!
//! The rest of CRAM 3.1 (arithmetic coding, tok3, fqzcomp), lzma, BAM, and
//! the bases of mapped reads (which need the reference) are not supported
//! yet.
//!
//! # Reading records
//!
//! ```no_run
//! use mmst::{Want, cram::decode_slice};
//!
//! let mut r = mmst::open_cram("sample.cram")?;
//! let want = Want { mapq: true, mate: true, tags: vec![*b"SA"], ..Default::default() };
//! while let Some(c) = r.next_container()? {
//!     let (ch, slices) = c.parse()?;
//!     for s in &slices {
//!         for rec in decode_slice(&ch, s, &want)? {
//!             println!("{} {} {} {:?}", rec.ref_id, rec.pos, rec.mapq, rec.tag(b"SA"));
//!         }
//!     }
//! }
//! # Ok::<(), mmst::Error>(())
//! ```
//!
//! [`Record`] positions are 1-based; `ref_id` indexes [`SamHeader::refs`].
//!
//! # In parallel
//!
//! Containers are independent.
//! - [`par::for_each_container`] keeps a reader thread ahead, decodes and
//!   processes containers on rayon's pool, and hands back results in file
//!   order.
//! - [`par::for_each_container_unordered`] drops the ordering and the batch
//!   barriers, for when order does not matter.
//! - [`hic::contacts`] streams Hi-C contacts. Paired files give read pairs
//!   (counted once, filtered on duplicates and MAPQ). Read-1-only files
//!   give chimeric `SA:Z` alignments.
//!
//! ```no_run
//! let mut r = mmst::open_cram("hic.cram")?;
//! let opts = mmst::hic::ContactOptions { min_mapq: 10, ..Default::default() };
//! let mut n = 0u64;
//! let stats = mmst::hic::contacts(&mut r, &opts, |cs| n += cs.len() as u64)?;
//! println!("{n} contacts from {} records", stats.records);
//! # Ok::<(), mmst::Error>(())
//! ```

pub mod block;
pub mod cram;
pub mod encoding;
/// Error type.
pub mod error;
pub mod hic;
pub mod io;
pub mod par;
pub mod rans;
pub mod rans_nx16;

pub use cram::{Reader, Record, SamHeader, Want};
pub use error::{Error, Result};

use std::fs::File;
use std::io::BufReader;
use std::path::Path;

/// Opens a CRAM file and reads its SAM header.
pub fn open_cram(path: impl AsRef<Path>) -> Result<Reader<BufReader<File>>> {
    Reader::new(BufReader::with_capacity(4 << 20, File::open(path)?))
}

// compile the README's examples as doctests
#[doc = include_str!("../README.md")]
#[cfg(doctest)]
pub struct ReadmeDoctests;
