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

    /// The next chunk, of up to `records` records or `bases` bases where
    /// the format lets the reader cut it so, for a writer that makes a CRAM
    /// container of each chunk ([`crate::write::convert_with`]): BAM is cut
    /// so ([`crate::bam::Reader::next_records`]); CRAM gives its containers
    /// and SAM its chunks of lines, as [`next_chunk`](Source::next_chunk)
    /// (the default).
    fn next_chunk_of(&mut self, want: &Want, records: usize, bases: usize) -> Result<Option<Self::Chunk>> {
        let _ = (records, bases);
        self.next_chunk(want)
    }

    /// The records one at a time, in file order, decoding what `want` asks
    /// for (on this thread; for speed see [`crate::par`]). Without a
    /// reference: for mapped reads' bases from CRAM use
    /// [`records_with`](Source::records_with).
    ///
    /// ```no_run
    /// use mmst::{Source, Want};
    /// let mut r = mmst::open("aln.bam")?;
    /// let want = Want { mapq: true, ..Default::default() };
    /// let mut n = 0;
    /// for rec in r.records(&want) {
    ///     let rec = rec?;
    ///     n += usize::from(rec.is_primary() && rec.is_mapped() && rec.mapq >= 30);
    /// }
    /// # Ok::<(), mmst::Error>(())
    /// ```
    fn records(&mut self, want: &Want) -> RecordIter<'_, Self>
    where
        Self: Sized,
    {
        self.records_with(want, Context::default())
    }

    /// [`records`](Source::records) with a [`Context`]: the header and a
    /// reference, for the bases of mapped reads in CRAM.
    fn records_with<'a>(&'a mut self, want: &Want, ctx: Context<'a>) -> RecordIter<'a, Self>
    where
        Self: Sized,
    {
        RecordIter { src: self, want: want.clone(), ctx, buf: Records::new(), at: 0, done: false }
    }
}

/// Records one at a time, from [`Source::records`].
pub struct RecordIter<'a, S: Source> {
    src: &'a mut S,
    want: Want,
    ctx: Context<'a>,
    buf: Records,
    at: usize,
    done: bool,
}

impl<S: Source> Iterator for RecordIter<'_, S> {
    type Item = Result<crate::Record>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            if self.at < self.buf.len() {
                let r = std::mem::take(&mut self.buf[self.at]);
                self.at += 1;
                return Some(Ok(r));
            }
            if self.done {
                return None;
            }
            self.buf.clear();
            self.at = 0;
            let step = self.src.next_chunk(&self.want).and_then(|c| match c {
                Some(c) => S::decode(&c, &self.want, &self.ctx, &mut self.buf).map(|_| true),
                None => Ok(false),
            });
            match step {
                Ok(true) => {}
                Ok(false) => {
                    self.done = true;
                    return None;
                }
                Err(e) => {
                    self.done = true;
                    return Some(Err(e));
                }
            }
        }
    }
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
    fn next_chunk_of(&mut self, _want: &Want, records: usize, bases: usize) -> Result<Option<Self::Chunk>> {
        self.next_records(records, bases)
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
    fn next_chunk_of(&mut self, want: &Want, records: usize, bases: usize) -> Result<Option<AnyChunk>> {
        Ok(match self {
            AnyReader::Bam(r) => r.next_records(records, bases)?.map(AnyChunk::Bam),
            _ => self.next_chunk(want)?,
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
