//! Record sources: CRAM, BAM and SAM readers behind one trait, so the
//! parallel walkers ([`crate::par`]) and the commands work on all three.
//! [`open`](crate::open) picks the reader from a file's contents.

use crate::cram::{Container, Context, Records, SamHeader, Want, decode_slice_into};
use crate::error::Result;
use std::io::{BufRead, Read};

/// A reader that hands out chunks of records (CRAM containers, runs of
/// BAM records, runs of SAM lines), decoded on any thread.
pub trait Source: Send {
    /// What [`next_chunk`](Source::next_chunk) returns.
    type Chunk: Send + Sync;
    /// The SAM header.
    fn header(&self) -> &SamHeader;
    /// The next chunk, holding what `want` needs (CRAM readers may leave
    /// out blocks `want` does not read), or None at the end.
    fn next_chunk(&mut self, want: &Want) -> Result<Option<Self::Chunk>>;
    /// Decodes a chunk's records into `out` (appending).
    fn decode(chunk: &Self::Chunk, want: &Want, ctx: &Context, out: &mut Records) -> Result<()>;
}

impl<R: Read + Send> Source for crate::cram::Reader<R> {
    type Chunk = Container;
    fn header(&self) -> &SamHeader {
        &self.header
    }
    fn next_chunk(&mut self, want: &Want) -> Result<Option<Container>> {
        self.next_container_for(want)
    }
    fn decode(c: &Container, want: &Want, ctx: &Context, out: &mut Records) -> Result<()> {
        if c.n_records > 0 {
            let (ch, slices) = c.parse()?;
            for s in &slices {
                decode_slice_into(&ch, s, want, ctx, out)?;
            }
        }
        Ok(())
    }
}

impl<R: Read + Send> Source for crate::bam::Reader<R> {
    type Chunk = crate::bam::Chunk;
    fn header(&self) -> &SamHeader {
        &self.header
    }
    fn next_chunk(&mut self, _want: &Want) -> Result<Option<Self::Chunk>> {
        crate::bam::Reader::next_chunk(self)
    }
    fn decode(c: &Self::Chunk, want: &Want, ctx: &Context, out: &mut Records) -> Result<()> {
        crate::bam::decode_chunk(c, want, ctx, out)
    }
}

impl<R: BufRead + Send> Source for crate::sam::Reader<R> {
    type Chunk = crate::sam::Chunk;
    fn header(&self) -> &SamHeader {
        &self.header
    }
    fn next_chunk(&mut self, _want: &Want) -> Result<Option<Self::Chunk>> {
        crate::sam::Reader::next_chunk(self)
    }
    fn decode(c: &Self::Chunk, want: &Want, _ctx: &Context, out: &mut Records) -> Result<()> {
        crate::sam::decode_chunk(c, want, out)
    }
}

type File = std::io::BufReader<std::fs::File>;

/// A CRAM, BAM or SAM file, as [`open`](crate::open) found it.
pub enum AnyReader {
    /// CRAM.
    Cram(crate::cram::Reader<File>),
    /// BAM.
    Bam(crate::bam::Reader<File>),
    /// SAM, plain or gzip-compressed.
    Sam(crate::sam::Reader<Box<dyn BufRead + Send>>),
}

/// A chunk of any of the three.
pub enum AnyChunk {
    /// A CRAM container.
    Cram(Container),
    /// BAM records.
    Bam(crate::bam::Chunk),
    /// SAM lines.
    Sam(crate::sam::Chunk),
}

impl Source for AnyReader {
    type Chunk = AnyChunk;
    fn header(&self) -> &SamHeader {
        match self {
            AnyReader::Cram(r) => &r.header,
            AnyReader::Bam(r) => &r.header,
            AnyReader::Sam(r) => &r.header,
        }
    }
    fn next_chunk(&mut self, want: &Want) -> Result<Option<AnyChunk>> {
        Ok(match self {
            AnyReader::Cram(r) => r.next_chunk(want)?.map(AnyChunk::Cram),
            AnyReader::Bam(r) => crate::bam::Reader::next_chunk(r)?.map(AnyChunk::Bam),
            AnyReader::Sam(r) => crate::sam::Reader::next_chunk(r)?.map(AnyChunk::Sam),
        })
    }
    fn decode(c: &AnyChunk, want: &Want, ctx: &Context, out: &mut Records) -> Result<()> {
        match c {
            AnyChunk::Cram(c) => <crate::cram::Reader<File> as Source>::decode(c, want, ctx, out),
            AnyChunk::Bam(c) => crate::bam::decode_chunk(c, want, ctx, out),
            AnyChunk::Sam(c) => crate::sam::decode_chunk(c, want, out),
        }
    }
}

/// Which format a file holds, from its first bytes.
pub fn detect(path: &std::path::Path) -> Result<&'static str> {
    let mut f = std::fs::File::open(path)?;
    let mut head = [0u8; 18];
    let n = f.read(&mut head)?;
    if n >= 4 && &head[..4] == b"CRAM" {
        return Ok("cram");
    }
    if n >= 2 && head[0] == 0x1f && head[1] == 0x8b {
        // gzip: BAM if the first block inflates to the BAM magic
        let mut first = Vec::new();
        let mut gz = flate2::read::GzDecoder::new(std::fs::File::open(path)?);
        let _ = (&mut gz).take(4).read_to_end(&mut first);
        return Ok(if first == b"BAM\x01" { "bam" } else { "sam.gz" });
    }
    Ok("sam")
}
