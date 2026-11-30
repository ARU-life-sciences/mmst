//! # mmst: a minimal SAM/BAM/CRAM toolkit
//!
//! Pure-Rust reading of aligned reads, built for decoding only what a tool
//! needs. Version 0.1 reads CRAM 3.0 (gzip, raw and rANS 4x8 blocks; all
//! CRAM 3.0 encodings) and extracts Hi-C contacts without touching read
//! names, bases or qualities.
//!
//! ```no_run
//! let mut r = mmst::open_cram("sample.cram")?;
//! let want = mmst::Want { mapq: true, mate: true, tags: vec![*b"SA"] };
//! while let Some(c) = r.next_container()? {
//!     let (ch, slices) = c.parse()?;
//!     for s in &slices {
//!         for rec in mmst::cram::decode_slice(&ch, s, &want)? {
//!             println!("{} {} {}", rec.ref_id, rec.pos, rec.mapq);
//!         }
//!     }
//! }
//! # Ok::<(), mmst::Error>(())
//! ```

pub mod block;
pub mod cram;
pub mod encoding;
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
