#![warn(missing_docs)]
//! A minimal SAM/BAM/CRAM toolkit that decodes only the fields you need.
//!
//! mmst reads CRAM (3.0 and 3.1, every profile samtools writes), BAM and
//! SAM (plain or gzip), and writes CRAM (3.1 or 3.0) and BAM. Decoded in
//! full, records are identical to samtools': names, CIGAR, bases,
//! qualities, tags, MD/NM and template lengths.
//!
//! CRAM stores each field (flags, positions, mapping quality, names,
//! bases, qualities, tags) as its own data series, usually in its own
//! compressed block. mmst decodes the series asked for in a [`Want`], plus
//! those it cannot skip, and never decompresses the rest; when the file can
//! seek, it does not even read them from disk. Counting flags in a Hi-C
//! CRAM reads about 4% of the file. BAM and SAM store whole records, so
//! there every byte is read, but unwanted fields are still not parsed.
//!
//! # Quick start
//!
//! [`open`] any file, say which fields you want, and iterate. Flags,
//! reference IDs and positions always come; everything else is off until
//! asked for (or [`Want::all`]).
//!
//! ```no_run
//! use mmst::{Source, Want};
//!
//! let mut r = mmst::open("aln.bam")?; // CRAM, BAM or SAM, by content
//! let header = r.header().clone();
//! let want = Want { mapq: true, ..Default::default() };
//! for rec in r.records(&want) {
//!     let rec = rec?;
//!     if rec.is_primary() && rec.is_mapped() && rec.mapq >= 30 {
//!         println!("{}\t{}", rec.ref_name(&header).unwrap_or("*"), rec.pos);
//!     }
//! }
//! # Ok::<(), mmst::Error>(())
//! ```
//!
//! [`Record`] positions are 1-based (0: unplaced); `ref_id` indexes
//! [`SamHeader::refs`] (-1: none); tags are read with
//! [`Record::tag`], [`Record::tag_int`] and [`Record::tag_str`]; flags with
//! [`Record::is_reverse`], [`Record::is_primary`] and the like.
//!
//! # Cookbook
//!
//! **Whole records, as SAM.** CRAM stores the bases of mapped reads as
//! differences from the reference, so give it in a [`Context`] (or get
//! [`Error::Reference`]):
//!
//! ```no_run
//! use mmst::{Context, Fasta, Source, Want};
//!
//! let fasta = Fasta::open("ref.fa.gz")?; // plain or BGZF with .fai (and .gzi)
//! let mut r = mmst::open("aln.cram")?;
//! let header = r.header().clone();
//! let ctx = Context { header: Some(&header), reference: Some(&fasta), ..Default::default() };
//! let mut out = Vec::new();
//! for rec in r.records_with(&Want::all(), ctx) {
//!     mmst::sam::format_record(&mut out, &rec?, &header);
//! }
//! # Ok::<(), mmst::Error>(())
//! ```
//!
//! **Counting on all threads**: [`par::for_each_record`], or samtools'
//! summaries ready-made in [`stats`]:
//!
//! ```no_run
//! use std::sync::Mutex;
//! use mmst::stats::Flagstat;
//!
//! let mut r = mmst::open("aln.cram")?;
//! let total = Mutex::new(Flagstat::default());
//! mmst::par::for_each_container_unordered(&mut r, &Flagstat::want(), |_, recs| {
//!     let mut f = Flagstat::default();
//!     recs.iter().for_each(|rec| f.add(rec));
//!     Ok(f)
//! }, |f| { total.lock().unwrap().merge(&f); true })?;
//! total.into_inner().unwrap().write(&mut std::io::stdout())?;
//! # Ok::<(), mmst::Error>(())
//! ```
//!
//! **A region**, through the `.crai` index ([`index::build`] makes one):
//!
//! ```no_run
//! use mmst::index::{Crai, Region, query};
//!
//! let mut r = mmst::open_cram("aln.cram")?;
//! let crai = Crai::read("aln.cram.crai")?;
//! let region = Region::parse("chr2:1,000,000-1,100,000", &r.header).expect("known sequence");
//! let want = mmst::Want { mapq: true, ..Default::default() };
//! query(&mut r, &crai, &region, &want, &Default::default(), |recs| {
//!     println!("{} records", recs.len());
//!     true // false stops
//! })?;
//! # Ok::<(), mmst::Error>(())
//! ```
//!
//! **To CRAM** (3.1 by default; mapped reads need the reference):
//!
//! ```no_run
//! let fasta = mmst::Fasta::open("ref.fa.gz")?;
//! let (n, index) = mmst::write::convert("aln.bam", "aln.cram", Some(&fasta), &Default::default())?;
//! index.write("aln.cram.crai")?;
//! # Ok::<(), mmst::Error>(())
//! ```
//!
//! **To BAM**, as `samtools view -b` writes it (see [`bam::write`]):
//!
//! ```no_run
//! let fasta = mmst::Fasta::open("ref.fa.gz")?;
//! let n = mmst::bam::write::convert("aln.cram", "aln.bam", Some(&fasta), &Default::default())?;
//! # Ok::<(), mmst::Error>(())
//! ```
//!
//! **FASTQ**, as samtools fastq (reverse-strand reads reverse-complemented):
//!
//! ```no_run
//! use mmst::Source;
//!
//! let mut r = mmst::open("hifi.bam")?;
//! let mut out = Vec::new();
//! for rec in r.records(&mmst::stats::fastq_want()) {
//!     let rec = rec?;
//!     if rec.is_primary() {
//!         mmst::stats::format_fastq(&mut out, &rec, false);
//!     }
//! }
//! # Ok::<(), mmst::Error>(())
//! ```
//!
//! **Hi-C contacts**, from read pairs or chimeric `SA:Z` alignments:
//!
//! ```no_run
//! let mut r = mmst::open_cram("hic.cram")?;
//! let opts = mmst::hic::ContactOptions { min_mapq: 10, ..Default::default() };
//! let mut n = 0u64;
//! let stats = mmst::hic::contacts(&mut r, &opts, |cs| n += cs.len() as u64)?;
//! println!("{n} contacts from {} records", stats.records);
//! # Ok::<(), mmst::Error>(())
//! ```
//!
//! # Speed
//!
//! - [`Source::records`] decodes on the calling thread. For whole files use
//!   the [`par`] walkers: a reader thread runs ahead while rayon's pool
//!   decodes containers (in file order, or in any order without barriers).
//! - Ask only for what you need: bases and qualities are most of a file.
//! - [`Records`] storage and the `_into` decoders reuse buffers across
//!   containers instead of allocating.
//! - Writing CRAM: [`write::Encoder`] learns each block's codecs from the
//!   first container; [`write::convert`] does it all on every thread.
//! - Writing BAM: [`bam::Writer`] compresses its blocks on threads of its
//!   own; [`bam::write::write_records`] decodes on rayon's pool meanwhile,
//!   and copies BAM records as they are, decoding only what filters need.
//!
//! # Supported
//!
//! - **Formats:** reading CRAM 3.0 and 3.1, every profile samtools writes
//!   (fast, normal, small, archive), BAM and SAM; writing CRAM 3.1 and 3.0
//!   ([`write`](mod@write)) and BAM ([`bam::write`]).
//! - **Block codecs:** raw, gzip (zlib-rs), bzip2 (libbz2-rs-sys), rANS 4x8
//!   ([`rans`]), rANS Nx16 ([`rans_nx16`]), the adaptive arithmetic coder
//!   ([`arith`]), the quality codec ([`fqzcomp`]) and the name tokeniser
//!   ([`tok3`]). Not lzma, which samtools does not use by default.
//! - **Encodings:** all CRAM 3.0 encodings ([`encoding`]).
//! - **References:** plain or BGZF FASTA with a `.fai`, any FASTA loaded
//!   into memory ([`reference`](mod@reference)), references embedded in
//!   the file, or your own [`Reference`].
//! - **Index:** building and querying `.crai` ([`index`]).
//! - **Output and summaries:** SAM ([`sam`]); flagstat, idxstats, window
//!   coverage and FASTQ as samtools gives them ([`stats`]).
//!
//! The containers, slices and codecs underneath are public too
//! ([`Reader::next_container_for`], [`cram::decode_slice_into`]), for when
//! the walkers do not fit.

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
pub mod hts_index;
pub mod index;
pub mod io;
pub mod par;
pub mod rans;
pub mod rans_nx16;
pub mod reference;
pub mod sam;
pub mod source;
pub mod tabix;
pub mod stats;
pub mod tok3;
pub mod write;

pub use cram::{Context, Reader, Record, Records, SamHeader, Tag, Want};
pub use reference::{Fasta, Reference};
pub use source::{AnyReader, RecordIter, Source};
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
