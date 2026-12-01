#![warn(missing_docs)]
//! A minimal SAM/BAM/CRAM toolkit that decodes only the fields you need.
//!
//! CRAM stores each field (flags, positions, mapping quality, names, bases,
//! qualities, tags) as its own data series, usually in its own compressed
//! block. mmst decodes the series asked for in a [`Want`]. It also decodes
//! those it cannot skip: series in the shared core bit stream, and series
//! sharing a block with a wanted one. Blocks nothing reads are never
//! decompressed, and when the file can seek they are not even read from
//! disk ([`Reader::next_container_for`]). Counting flags in a Hi-C CRAM
//! reads about 4% of the file.
//!
//! Decoding everything gives records identical to samtools': names, CIGAR,
//! bases (rebuilt from a [`Reference`] for mapped reads), qualities, tags,
//! MD and NM regenerated as htslib does, and template lengths of attached
//! mates.
//!
//! Supported:
//! - **Formats:** reading CRAM 3.0 and 3.1, every profile samtools writes
//!   (fast, normal, small, archive), BAM and SAM; writing CRAM 3.1 and 3.0
//!   ([`write`](mod@write)).
//! - **Block codecs:** raw, gzip (zlib-rs), bzip2 (libbz2-rs-sys), rANS 4x8
//!   ([`rans`]), rANS Nx16 ([`rans_nx16`]), the adaptive arithmetic coder
//!   ([`arith`]), the quality codec ([`fqzcomp`]) and the name tokeniser
//!   ([`tok3`]). Not lzma, which samtools does not use by default.
//! - **Encodings:** all CRAM 3.0 encodings ([`encoding`]).
//! - **References:** plain or BGZF FASTA with a `.fai`, any FASTA loaded
//!   into memory ([`reference`](mod@reference)), or references embedded in the file.
//! - **Index:** region queries through a `.crai` ([`index`]).
//! - **Output and summaries:** SAM ([`sam`]); flagstat, idxstats, window
//!   coverage and FASTQ as samtools gives them ([`stats`]).
//!
//! Not yet: BAM and SAM input, and writing CRAM.
//!
//! # Reading records
//!
//! ```no_run
//! use mmst::{Want, cram::decode_slice};
//!
//! let mut r = mmst::open_cram("sample.cram")?;
//! let want = Want { mapq: true, mate: true, tags: vec![*b"SA"], ..Default::default() };
//! while let Some(c) = r.next_container_for(&want)? {
//!     let (ch, slices) = c.parse()?;
//!     for s in &slices {
//!         for rec in decode_slice(&ch, s, &want)? {
//!             println!("{} {} {} {:?}", rec.ref_id, rec.pos, rec.mapq, rec.tag_str(b"SA"));
//!         }
//!     }
//! }
//! # Ok::<(), mmst::Error>(())
//! ```
//!
//! [`Record`] positions are 1-based; `ref_id` indexes [`SamHeader::refs`].
//! [`cram::decode_slice_into`] decodes into reusable [`Records`] storage
//! instead of new vectors.
//!
//! # Whole records, as SAM
//!
//! Bases of mapped reads need the reference, through a [`Context`]:
//!
//! ```no_run
//! use mmst::{Context, Fasta, Want};
//!
//! let mut r = mmst::open_cram("aln.cram")?;
//! let header = r.header.clone();
//! let fasta = Fasta::open("ref.fa.gz")?; // with ref.fa.gz.fai (and .gzi)
//! let ctx = Context { header: Some(&header), reference: Some(&fasta), name_prefix: "aln.cram", ..Default::default() };
//! let want = Want::all();
//! let mut out = Vec::new();
//! mmst::par::for_each_container_with(&mut r, 16, &want, &ctx, |_, recs| {
//!     let mut sam = Vec::new();
//!     for rec in recs {
//!         mmst::sam::format_record(&mut sam, rec, &header);
//!     }
//!     Ok(sam)
//! }, |sam| { out.extend_from_slice(&sam); true })?;
//! # Ok::<(), mmst::Error>(())
//! ```
//!
//! # In parallel
//!
//! Containers are independent.
//! - [`par::for_each_container`] keeps a reader thread ahead, decodes and
//!   processes containers on rayon's pool, and hands back results in file
//!   order.
//! - [`par::for_each_container_unordered`] drops the ordering and the batch
//!   barriers, for when order does not matter.
//! - The `_with` variants take a [`Context`] (header and reference).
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

pub mod arith;
pub mod bam;
pub mod bgzf;
pub mod block;
pub mod cram;
pub mod encoding;
/// Error type.
pub mod error;
pub mod fqzcomp;
pub mod hic;
pub mod index;
pub mod io;
pub mod par;
pub mod rans;
pub mod rans_nx16;
pub mod reference;
pub mod sam;
pub mod source;
pub mod stats;
pub mod tok3;
pub mod write;

pub use cram::{Context, Reader, Record, Records, SamHeader, Tag, Want};
pub use reference::{Fasta, Reference};
pub use source::{AnyReader, Source};
pub use error::{Error, Result};

use std::fs::File;
use std::io::BufReader;
use std::path::Path;

/// Opens a CRAM file and reads its SAM header.
pub fn open_cram(path: impl AsRef<Path>) -> Result<Reader<BufReader<File>>> {
    // small, so container data (usually larger) is read straight into place
    Ok(Reader::new(BufReader::with_capacity(128 << 10, File::open(path)?))?.seekable())
}

/// Opens a CRAM, BAM or SAM file (plain or gzip), whichever it holds.
pub fn open(path: impl AsRef<Path>) -> Result<AnyReader> {
    let path = path.as_ref();
    Ok(match source::detect(path)? {
        "cram" => AnyReader::Cram(open_cram(path)?),
        "bam" => AnyReader::Bam(bam::Reader::new(BufReader::with_capacity(1 << 20, File::open(path)?))?),
        kind => {
            let r: Box<dyn std::io::BufRead + Send> = if kind == "sam.gz" {
                Box::new(BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(File::open(path)?)))
            } else {
                Box::new(BufReader::with_capacity(1 << 20, File::open(path)?))
            };
            AnyReader::Sam(sam::Reader::new(r)?)
        }
    })
}

// compile the README's examples as doctests
#[doc = include_str!("../README.md")]
#[cfg(doctest)]
pub struct ReadmeDoctests;
