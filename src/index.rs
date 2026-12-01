//! Region queries through a CRAM index (`.crai`).
//!
//! A `.crai` lists every slice with its reference span and the file offset
//! of its container. [`query`] reads only the containers whose slices
//! overlap a region, decodes them in parallel and keeps the records that
//! overlap it, in file order.
//!
//! ```no_run
//! use mmst::index::{Crai, Region, query};
//!
//! let mut r = mmst::open_cram("aln.cram")?;
//! let crai = Crai::read("aln.cram.crai")?;
//! let region = Region::parse("chr2:100000-200000", &r.header).expect("known sequence");
//! let want = mmst::Want { mapq: true, ..Default::default() };
//! query(&mut r, &crai, &region, &want, &mmst::Context::default(), |recs| {
//!     println!("{} records", recs.len());
//!     true
//! })?;
//! # Ok::<(), mmst::Error>(())
//! ```

use crate::cram::{Context, Reader, Record, SamHeader, Want, decode_slice_with};
use crate::error::{Error, Result, fmt_err};
use rayon::prelude::*;
use std::io::{BufRead, BufReader, Read, Seek};
use std::path::Path;

/// One `.crai` line: a slice and where its container starts.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CraiEntry {
    /// Reference ID (-1 for unmapped reads).
    pub ref_id: i32,
    /// First alignment position (1-based).
    pub start: i64,
    /// Alignment span.
    pub span: i64,
    /// File offset of the container.
    pub container: u64,
    /// Offset of the slice within the container's data.
    pub slice: u64,
    /// Size of the slice in bytes.
    pub size: u64,
}

/// A CRAM index.
#[derive(Clone, Debug, Default)]
pub struct Crai(pub Vec<CraiEntry>);

impl Crai {
    /// Reads a `.crai` file (gzip-compressed, as samtools writes it, or plain).
    pub fn read(path: impl AsRef<Path>) -> Result<Self> {
        let mut f = std::fs::File::open(path)?;
        let mut magic = [0u8; 2];
        let n = f.read(&mut magic)?;
        f.rewind()?;
        let r: Box<dyn BufRead> = if n == 2 && magic == [0x1f, 0x8b] {
            Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(f)))
        } else {
            Box::new(BufReader::new(f))
        };
        let mut v = Vec::new();
        for line in r.lines() {
            let line = line?;
            if line.trim().is_empty() {
                continue;
            }
            let f: Vec<i64> = line
                .split('\t')
                .map(|x| x.trim().parse::<i64>().map_err(|_| Error::Format(format!("bad .crai line: {line}"))))
                .collect::<Result<_>>()?;
            if f.len() < 6 {
                return fmt_err(format!("short .crai line: {line}"));
            }
            v.push(CraiEntry {
                ref_id: f[0] as i32,
                start: f[1],
                span: f[2],
                container: f[3] as u64,
                slice: f[4] as u64,
                size: f[5] as u64,
            });
        }
        Ok(Self(v))
    }

    /// File offsets of the containers holding slices that overlap `region`,
    /// in file order.
    pub fn containers(&self, region: &Region) -> Vec<u64> {
        let mut v: Vec<u64> = self
            .0
            .iter()
            .filter(|e| {
                e.ref_id == region.ref_id
                    && (region.ref_id < 0 || (e.start <= region.end && e.start + e.span.max(1) > region.start))
            })
            .map(|e| e.container)
            .collect();
        v.sort_unstable();
        v.dedup();
        v
    }
}

/// A reference interval, 1-based and inclusive (`ref_id` -1: unmapped
/// reads without a position).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Region {
    /// Reference ID.
    pub ref_id: i32,
    /// First position.
    pub start: i64,
    /// Last position.
    pub end: i64,
}

impl Region {
    /// Parses `name`, `name:start`, `name:start-end` (commas allowed in
    /// numbers) or `*` for unplaced unmapped reads. None for an unknown
    /// sequence or bad numbers.
    pub fn parse(s: &str, h: &SamHeader) -> Option<Self> {
        if s == "*" {
            return Some(Self { ref_id: -1, start: 0, end: i64::MAX });
        }
        let whole = |name: &str| h.ref_id(name).map(|i| (i, h.refs[i].1 as i64));
        // a name may itself contain ':'
        if let Some((i, len)) = whole(s) {
            return Some(Self { ref_id: i as i32, start: 1, end: len });
        }
        let (name, range) = s.rsplit_once(':')?;
        let (i, len) = whole(name)?;
        let num = |x: &str| x.replace(',', "").parse::<i64>().ok();
        let (a, b) = match range.split_once('-') {
            Some((a, "")) => (num(a)?, len),
            Some((a, b)) => (num(a)?, num(b)?),
            None => (num(range)?, len),
        };
        (a >= 1 && b >= a).then_some(Self { ref_id: i as i32, start: a, end: b.min(len.max(a)) })
    }

    /// Does a record fall in the region? Mapped records by alignment
    /// overlap (needs the CIGAR for their end), others by position.
    pub fn contains(&self, r: &Record) -> bool {
        r.ref_id == self.ref_id && (self.ref_id < 0 || (r.pos <= self.end && r.end.max(r.pos) >= self.start))
    }
}

impl<R: Read + Seek> Reader<R> {
    /// Moves to the container starting at file offset `offset` (from the
    /// index); the next [`next_container`](Reader::next_container) reads it.
    pub fn seek(&mut self, offset: u64) -> Result<()> {
        self.inner_mut().seek(std::io::SeekFrom::Start(offset))?;
        Ok(())
    }
}

/// Decodes the records of `region` through the index, in parallel batches,
/// and hands `sink` each container's matching records in file order
/// (`false` stops). The CIGAR is decoded for the overlap test whatever
/// `want` says.
pub fn query<R, S>(reader: &mut Reader<R>, crai: &Crai, region: &Region, want: &Want, ctx: &Context, mut sink: S) -> Result<()>
where
    R: Read + Seek,
    S: FnMut(Vec<Record>) -> bool,
{
    let mut want = want.clone();
    want.cigar = true;
    let offsets = crai.containers(region);
    let batch = 2 * rayon::current_num_threads().max(1);
    for chunk in offsets.chunks(batch) {
        let mut cs = Vec::with_capacity(chunk.len());
        for &off in chunk {
            reader.seek(off)?;
            match reader.next_container_for(&want)? {
                Some(c) => cs.push(c),
                None => return fmt_err(format!("index points past the end of the file ({off})")),
            }
        }
        let out: Vec<Vec<Record>> = cs
            .par_iter()
            .map(|c| -> Result<Vec<Record>> {
                let mut recs = Vec::new();
                if c.n_records > 0 {
                    let (ch, slices) = c.parse()?;
                    for s in &slices {
                        let h = &s.header;
                        let overlaps = h.ref_id == -2
                            || (h.ref_id == region.ref_id
                                && (region.ref_id < 0
                                    || (h.start as i64 <= region.end && (h.start + h.span.max(1)) as i64 > region.start)));
                        if overlaps {
                            recs.extend(decode_slice_with(&ch, s, &want, ctx)?.into_iter().filter(|r| region.contains(r)));
                        }
                    }
                }
                Ok(recs)
            })
            .collect::<Result<_>>()?;
        for recs in out {
            if !recs.is_empty() && !sink(recs) {
                return Ok(());
            }
        }
    }
    Ok(())
}

impl Crai {
    /// The index as text, one line per slice (per reference for slices
    /// over several references), as samtools writes it.
    pub fn to_text(&self) -> String {
        let mut s = String::new();
        for e in &self.0 {
            s.push_str(&format!("{}\t{}\t{}\t{}\t{}\t{}\n", e.ref_id, e.start, e.span, e.container, e.slice, e.size));
        }
        s
    }

    /// Writes the index BGZF-compressed (gzip-readable), as samtools does.
    pub fn write(&self, path: impl AsRef<Path>) -> Result<()> {
        let mut out = Vec::new();
        crate::bgzf::compress(self.to_text().as_bytes(), 6, &mut out);
        out.extend_from_slice(crate::bgzf::EOF);
        std::fs::write(path, out)?;
        Ok(())
    }
}

/// Builds the index of a sorted CRAM file (`samtools index` for CRAM).
/// Slices over several references are decoded (in parallel) to find each
/// reference's span; the rest come from the slice headers.
pub fn build(path: impl AsRef<Path>) -> Result<Crai> {
    let mut r = crate::open_cram(path)?;
    let want = Want { cigar: true, ..Default::default() };
    let mut entries = Vec::new();
    let batch = 4 * rayon::current_num_threads().max(1);
    loop {
        // read a batch of containers with their file offsets
        let mut cs = Vec::with_capacity(batch);
        for _ in 0..batch {
            let at = r.inner_mut().stream_position()?;
            // whole containers: slice sizes are those on disk
            match r.next_container()? {
                Some(c) => cs.push((at, c)),
                None => break,
            }
        }
        if cs.is_empty() {
            break;
        }
        let done = cs.len() < batch;
        let lines: Vec<Vec<CraiEntry>> = cs
            .par_iter()
            .map(|(at, c)| container_entries(*at, c, &want))
            .collect::<Result<_>>()?;
        entries.extend(lines.into_iter().flatten());
        if done {
            break;
        }
    }
    Ok(Crai(entries))
}

fn container_entries(at: u64, c: &crate::cram::Container, want: &Want) -> Result<Vec<CraiEntry>> {
    let mut out = Vec::new();
    if c.n_records <= 0 || c.landmarks.is_empty() {
        return Ok(out);
    }
    let (ch, slices) = c.parse()?;
    for (j, s) in slices.iter().enumerate() {
        let slice = c.landmarks[j] as u64;
        let end = c.landmarks.get(j + 1).map_or(c.data.len() as u64, |&l| l as u64);
        let size = end - slice;
        let h = &s.header;
        if h.ref_id != -2 {
            out.push(CraiEntry { ref_id: h.ref_id, start: h.start as i64, span: h.span as i64, container: at, slice, size });
            continue;
        }
        // several references: one line per run of records on a reference
        let recs = decode_slice_with(&ch, s, want, &Context::default())?;
        let mut cur: Option<(i32, i64, i64)> = None;
        for r in &recs {
            match cur.as_mut() {
                Some((id, _, e)) if *id == r.ref_id => *e = (*e).max(r.end),
                _ => {
                    if let Some((id, s0, e)) = cur {
                        out.push(CraiEntry { ref_id: id, start: s0, span: e - s0 + 1, container: at, slice, size });
                    }
                    cur = Some((r.ref_id, r.pos, r.end));
                }
            }
        }
        if let Some((id, s0, e)) = cur {
            out.push(CraiEntry { ref_id: id, start: s0, span: e - s0 + 1, container: at, slice, size });
        }
    }
    Ok(out)
}
