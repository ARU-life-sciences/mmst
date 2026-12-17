//! BAM writing, laid out as htslib (samtools 1.20) lays it out, and
//! compressed on all threads.
//!
//! Records are encoded as htslib encodes them ([`encode_record`]): the bin
//! from [`reg2bin`] (an unmapped read, or one without a CIGAR, counts as
//! covering one base), 4-bit bases, qualities (0xFF when there are none),
//! tags in their order and with their types, the read group of a CRAM
//! record as a last `RG:Z` tag, and a CIGAR of more than 65535 operations
//! moved into a `CG:B:I` tag behind a placeholder CIGAR. A BAM record from
//! a BAM file is copied as it was read ([`Batch::push_raw`]), with the
//! changes htslib makes when it reads and writes it again: the bin worked
//! out again when there is a CIGAR, a CIGAR stored in a `CG` tag moved back,
//! and a read name without its final NUL given one. So the uncompressed
//! stream is byte for byte what `samtools view -b` writes.
//!
//! The [`Writer`] packs records into BGZF blocks as htslib's `bam_write1`
//! does: the header in blocks of its own, then records, a new block begun
//! before any record that does not fit in the current one (only a record
//! bigger than a block is split), and the empty end-of-file block. Blocks
//! are compressed with libdeflate on worker threads and written in order,
//! so the file is the same for any number of threads.
//!
//! # Indexing while writing
//!
//! With [`Options::offsets`] on, the writer reports where each record went
//! as a [`Placed`]: its reference, its alignment span as htslib's index
//! sees it, and the virtual offsets (compressed address of the block << 16
//! | offset in the inflated block) of its first byte and just past its last
//! byte. Placements come in file order, once the blocks holding them are
//! compressed: collect them with [`Writer::drain_placed`] after writing
//! (and once more after [`Writer::finish`]). An index
//! ([`crate::hts_index::Builder`]) gets, for each record, what htslib's
//! `bam_write_idx1` gives `hts_idx_push`: reference, `beg`, `end`, `stop`
//! as the offset after the record, and `mapped`; `start` is where htslib's
//! `hts_idx_amend_last` moves the end of the record before (the start of a
//! new block when the record began one). The index starts where the first
//! record does, and ends at [`Writer::eof_offset`]. This is how `mmst view
//! --write-index` makes the `.csi` (or `.bai`) samtools makes:
//!
//! ```no_run
//! use mmst::bam::write::{Options, Writer};
//! use mmst::hts_index::Builder;
//! use mmst::Source;
//!
//! let mut r = mmst::open("in.sam")?;
//! let header = r.header().clone();
//! let out = std::fs::File::create("out.bam")?;
//! let mut w = Writer::new(out, &header, &Options { offsets: true, ..Default::default() })?;
//! let max_len = header.refs.iter().map(|(_, len)| *len as i64).max().unwrap_or(0);
//! let (mut index, mut placed) = (None, Vec::new());
//! let mut add = |placed: &mut Vec<_>, index: &mut Option<Builder>| -> mmst::Result<()> {
//!     for p in placed.drain(..) {
//!         let p: mmst::bam::write::Placed = p;
//!         let b = index.get_or_insert_with(|| Builder::csi(header.refs.len(), p.start, 14, max_len));
//!         b.amend_last(p.start);
//!         b.push(p.ref_id, p.beg, p.end, p.stop, p.mapped)?; // errors on unsorted records
//!     }
//!     Ok(())
//! };
//! for rec in r.records(&mmst::Want::all()) {
//!     w.write_record(&rec?)?;
//!     w.drain_placed(&mut placed);
//!     add(&mut placed, &mut index)?;
//! }
//! w.finish()?;
//! w.drain_placed(&mut placed);
//! add(&mut placed, &mut index)?;
//! let eof = w.eof_offset().expect("finished");
//! let mut b = index.unwrap_or_else(|| Builder::csi(header.refs.len(), eof, 14, max_len));
//! b.amend_last(eof);
//! b.finish(eof)?.write("out.bam.csi")?;
//! # Ok::<(), mmst::Error>(())
//! ```

use crate::cram::{Context, Record, Records, SamHeader, Want, aux_value_len};
use crate::error::{Error, Result, fmt_err};
use crate::source::{AnyChunk, Source};
use mmio::bgzf::{BLOCK_DATA, Compressor, EOF};
use std::any::Any;
use std::collections::{BTreeMap, VecDeque};
use std::io::{self, Write};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc::{Receiver, Sender, SyncSender, channel, sync_channel};
use std::sync::{Arc, Condvar, Mutex, PoisonError};
use std::thread::{self, JoinHandle};

/// The default compression level, libdeflate's: samtools 1.20's default
/// (zlib's level 6, which htslib maps to libdeflate's 7), so files are the
/// same size as samtools', and usually the same bytes.
pub const DEFAULT_LEVEL: u32 = 7;

/// libdeflate's level for a zlib-style level, as htslib 1.20 maps it
/// (`samtools view --output-fmt bam,level=N`): 0 stores, 1 to 9 become
/// 1, 2, 3, 5, 6, 7, 8, 10 and 12, and higher levels 12.
pub fn level_from_zlib(level: u32) -> u32 {
    [0, 1, 2, 3, 5, 6, 7, 8, 10, 12][level.min(9) as usize]
}

/// How to write BAM.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Options {
    /// libdeflate's level, 0-12 (higher values mean 12): 0 stores blocks
    /// uncompressed (as `samtools view -u`), 1 is fastest, 6 the default.
    /// htslib's zlib levels 1-9 are libdeflate's 1, 2, 3, 5, 6, 7, 8, 10, 12.
    pub level: u32,
    /// Compression threads (0: as many as rayon's pool has).
    pub threads: usize,
    /// Report where each record went ([`Placed`]), for an index.
    pub offsets: bool,
}

impl Default for Options {
    fn default() -> Self {
        Options { level: DEFAULT_LEVEL, threads: 0, offsets: false }
    }
}

/// Where a record went in the file, for an index (see the module docs).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Placed {
    /// Reference ID (-1: none).
    pub ref_id: i32,
    /// 0-based leftmost position (-1: unplaced).
    pub beg: i64,
    /// 0-based end, exclusive, as htslib's `bam_endpos`: `beg` plus the
    /// reference bases the CIGAR covers, or plus 1 for an unmapped read or
    /// one without a CIGAR (or covering none).
    pub end: i64,
    /// Virtual offset of the record's first byte.
    pub start: u64,
    /// Virtual offset just past its last byte, as htslib's `bgzf_tell`
    /// after writing it (the start of the next block when the record
    /// filled its block).
    pub stop: u64,
    /// Mapped (flag 0x4 not set).
    pub mapped: bool,
}

/// htslib's `hts_reg2bin(beg, end, 14, 5)`: the smallest bin of BAM's
/// binning scheme holding the 0-based, end-exclusive interval [beg, end),
/// cut to the 16 bits a BAM record holds (as htslib stores it).
pub fn reg2bin(beg: i64, end: i64) -> u16 {
    let end = end - 1;
    let (mut s, mut t, mut l) = (14, 4681i64, 5);
    while l > 0 {
        if beg >> s == end >> s {
            return (t + (beg >> s)) as u16;
        }
        l -= 1;
        s += 3;
        t -= 1 << (3 * l);
    }
    0
}

/// Reference bases a CIGAR covers: M, D, N, = and X, as htslib's
/// `bam_cigar2rlen`.
fn ref_len(cigar: impl Iterator<Item = u32>) -> i64 {
    cigar.filter(|&c| matches!(c & 15, 0 | 2 | 3 | 7 | 8)).map(|c| (c >> 4) as i64).sum()
}

/// What an index needs of one record in a [`Batch`].
#[derive(Clone, Copy, Debug)]
struct Info {
    /// where the record ends in the batch's bytes
    end_at: usize,
    ref_id: i32,
    beg: i64,
    end: i64,
    mapped: bool,
}

/// Records encoded as BAM, one after another, ready for
/// [`Writer::write_batch`]. Encoding is independent of the file, so
/// batches can be filled on many threads and written in order.
#[derive(Clone, Debug, Default)]
pub struct Batch {
    data: Vec<u8>,
    recs: Vec<Info>,
}

fn put_i32(out: &mut Vec<u8>, v: i32) {
    out.extend_from_slice(&v.to_le_bytes());
}

fn le_i32(b: &[u8], at: usize) -> i32 {
    i32::from_le_bytes(b[at..at + 4].try_into().expect("4 bytes"))
}

fn le_u32(b: &[u8], at: usize) -> u32 {
    u32::from_le_bytes(b[at..at + 4].try_into().expect("4 bytes"))
}

fn le_u16(b: &[u8], at: usize) -> u16 {
    u16::from_le_bytes([b[at], b[at + 1]])
}

/// The 4-bit codes of two bases in one byte.
fn pack_seq(out: &mut Vec<u8>, seq: &[u8]) {
    let code = crate::sam::nt16_code;
    let (pairs, last) = seq.as_chunks::<2>();
    out.extend(pairs.iter().map(|&[a, b]| code(a) << 4 | code(b)));
    if let [a] = last {
        out.push(code(*a) << 4);
    }
}

/// The fixed fields of a BAM record (htslib's `bam1_core_t` as written).
struct Core {
    ref_id: i32,
    pos: i32,
    l_name: u8,
    mapq: u8,
    bin: u16,
    n_cigar: u16,
    flag: u16,
    l_seq: i32,
    mate_ref: i32,
    mate_pos: i32,
    tlen: i32,
}

/// Appends the block size (to fill in later) and the fixed fields.
fn put_core(out: &mut Vec<u8>, c: &Core) {
    out.extend_from_slice(&[0; 4]);
    put_i32(out, c.ref_id);
    put_i32(out, c.pos);
    out.push(c.l_name);
    out.push(c.mapq);
    out.extend_from_slice(&c.bin.to_le_bytes());
    out.extend_from_slice(&c.n_cigar.to_le_bytes());
    out.extend_from_slice(&c.flag.to_le_bytes());
    put_i32(out, c.l_seq);
    put_i32(out, c.mate_ref);
    put_i32(out, c.mate_pos);
    put_i32(out, c.tlen);
}

/// Fills in the block size of the record that starts at `start`.
fn seal(out: &mut [u8], start: usize) -> Result<()> {
    let n = u32::try_from(out.len() - start - 4).ok().filter(|&n| n <= i32::MAX as u32).ok_or_else(|| Error::Format("record too large for BAM".into()))?;
    out[start..start + 4].copy_from_slice(&n.to_le_bytes());
    Ok(())
}

/// A CIGAR of more than 65535 operations, as htslib's `bam_write1` writes
/// it: the placeholder `<read length>S<reference length>N` (after the read
/// name), and the real one in a `CG:B:I` tag after all the others.
fn long_cigar(cigar: &[u32], l_seq: usize, what: &[u8]) -> Result<([u32; 2], i64)> {
    let rlen = ref_len(cigar.iter().copied());
    if rlen >= 1 << 28 {
        return fmt_err(format!(
            "{}: {} CIGAR operations covering {rlen} reference bases cannot be written in BAM",
            String::from_utf8_lossy(what),
            cigar.len()
        ));
    }
    Ok(([(l_seq as u32) << 4 | crate::cram::cigar::S, (rlen as u32) << 4 | crate::cram::cigar::N], rlen))
}

fn put_cg(out: &mut Vec<u8>, cigar: &[u32]) {
    out.extend_from_slice(b"CGBI");
    out.extend_from_slice(&(cigar.len() as u32).to_le_bytes());
    for &c in cigar {
        out.extend_from_slice(&c.to_le_bytes());
    }
}

/// Appends `r` to `out` as one BAM record (its block size first), as htslib
/// encodes it (see the module docs); `header` names the record's read group,
/// if it has one (CRAM). Errors for what BAM cannot hold: a read name over
/// 254 characters, positions or template lengths beyond 32 bits, qualities
/// and bases of different lengths.
pub fn encode_record(out: &mut Vec<u8>, r: &Record, header: &SamHeader) -> Result<()> {
    encode(out, r, &header.read_groups).map(|_| ())
}

/// [`encode_record`], returning what an index needs.
fn encode(out: &mut Vec<u8>, r: &Record, read_groups: &[String]) -> Result<Info> {
    let name: &[u8] = if r.name.is_empty() { b"*" } else { &r.name };
    if name.len() > 254 {
        return fmt_err(format!("query name longer than 254 characters: {}", String::from_utf8_lossy(name)));
    }
    let l_seq = r.seq.len();
    if l_seq > 0 && !r.qual.is_empty() && r.qual.len() != l_seq {
        return fmt_err(format!("{}: {} bases but {} qualities", String::from_utf8_lossy(name), l_seq, r.qual.len()));
    }
    let i32_of = |v: i64, what: &str| {
        i32::try_from(v).map_err(|_| Error::Format(format!("{}: {what} {v} too large for BAM", String::from_utf8_lossy(name))))
    };
    let beg = r.pos - 1;
    let (pos, mate_pos, tlen) = (i32_of(beg, "position")?, i32_of(r.mate_pos - 1, "mate position")?, i32_of(r.tlen, "template length")?);
    let l_seq32 = i32_of(l_seq as i64, "read length")?;
    let rlen = if r.flag & 4 == 0 { ref_len(r.cigar.iter().copied()) } else { 0 };
    let span = rlen.max(1);
    let long = r.cigar.len() > 0xffff;
    let start = out.len();
    put_core(
        out,
        &Core {
            ref_id: r.ref_id,
            pos,
            l_name: (name.len() + 1) as u8,
            mapq: r.mapq,
            bin: reg2bin(beg, beg + span),
            n_cigar: if long { 2 } else { r.cigar.len() as u16 },
            flag: r.flag,
            l_seq: l_seq32,
            mate_ref: r.mate_ref,
            mate_pos,
            tlen,
        },
    );
    out.extend_from_slice(name);
    out.push(0);
    if long {
        for c in long_cigar(&r.cigar, l_seq, name)?.0 {
            out.extend_from_slice(&c.to_le_bytes());
        }
    } else {
        for &c in &r.cigar {
            out.extend_from_slice(&c.to_le_bytes());
        }
    }
    pack_seq(out, &r.seq);
    if r.qual.len() == l_seq {
        out.extend_from_slice(&r.qual);
    } else {
        out.resize(out.len() + l_seq, 0xff);
    }
    out.extend_from_slice(&r.aux);
    if r.read_group >= 0
        && let Some(id) = read_groups.get(r.read_group as usize)
    {
        out.extend_from_slice(b"RGZ");
        out.extend_from_slice(id.as_bytes());
        out.push(0);
    }
    if long {
        put_cg(out, &r.cigar);
    }
    seal(out, start)?;
    Ok(Info { end_at: out.len(), ref_id: r.ref_id, beg, end: beg + span, mapped: r.flag & 4 == 0 })
}

/// The `CG:B:I` (or `B:i`) tag in `aux` that htslib's `bam_tag2cigar` would
/// move into the CIGAR: its place (tag start, length) and its operations.
fn cg_tag(aux: &[u8], n_cigar: usize) -> Option<(usize, usize, &[u8])> {
    let mut at = 0;
    while at + 3 <= aux.len() {
        let ty = aux[at + 2];
        let len = 3 + aux_value_len(ty, &aux[at + 3..])?.min(aux.len() - at - 3);
        if &aux[at..at + 2] == b"CG" {
            // htslib looks only at the first CG tag
            let v = &aux[at + 3..at + len];
            if ty != b'B' || !matches!(v.first(), Some(b'I' | b'i')) || v.len() < 5 {
                return None;
            }
            let n = le_u32(v, 1) as usize;
            if n < n_cigar || n >= 1 << 29 || v.len() < 5 + 4 * n {
                return None;
            }
            return Some((at, len, &v[5..5 + 4 * n]));
        }
        at += len;
    }
    None
}

impl Batch {
    /// An empty batch.
    pub fn new() -> Self {
        Self::default()
    }

    /// Records in the batch.
    pub fn len(&self) -> usize {
        self.recs.len()
    }

    /// True when the batch holds no records.
    pub fn is_empty(&self) -> bool {
        self.recs.is_empty()
    }

    /// The records' bytes (each with its block size), one after another.
    pub fn bytes(&self) -> &[u8] {
        &self.data
    }

    /// Empties the batch, keeping its storage.
    pub fn clear(&mut self) {
        self.data.clear();
        self.recs.clear();
    }

    /// Keeps the first `n` records.
    pub fn truncate(&mut self, n: usize) {
        if n < self.recs.len() {
            self.data.truncate(if n == 0 { 0 } else { self.recs[n - 1].end_at });
            self.recs.truncate(n);
        }
    }

    /// Encodes a record ([`encode_record`]) into the batch.
    pub fn push(&mut self, r: &Record, header: &SamHeader) -> Result<()> {
        let info = encode(&mut self.data, r, &header.read_groups)?;
        self.recs.push(info);
        Ok(())
    }

    /// Adds the records of a BAM chunk (as stored) that `keep` keeps, each
    /// as [`Batch::push_raw`] adds it; `recs` are the chunk's records
    /// decoded ([`crate::bam::decode_chunk`]), in order, for `keep` to see.
    pub fn push_chunk(&mut self, chunk: &crate::bam::Chunk, recs: &[Record], keep: impl Fn(&Record) -> bool) -> Result<()> {
        let (data, mut at) = (&chunk.0, 0);
        for r in recs {
            let rec = data
                .get(at..at + 4)
                .map(|n| at + 4 + u32::from_le_bytes(n.try_into().expect("4 bytes")) as usize)
                .and_then(|end| data.get(at..end))
                .ok_or_else(|| Error::Format("BAM chunk and its records disagree".into()))?;
            if keep(r) {
                self.push_raw(rec)?;
            }
            at += rec.len();
        }
        if at != data.len() {
            return fmt_err("BAM chunk and its records disagree");
        }
        Ok(())
    }

    /// Adds a record as stored in a BAM file (its block size first), with
    /// the changes htslib makes to it when it reads it and writes it again
    /// (see the module docs); everything else is copied as it is, the bin
    /// of a record without a CIGAR included.
    pub fn push_raw(&mut self, rec: &[u8]) -> Result<()> {
        let short = || Error::Format("BAM record truncated".into());
        let body = rec.get(4..).ok_or_else(short)?;
        if body.len() < 32 || le_u32(rec, 0) as usize != body.len() {
            return Err(short());
        }
        let ref_id = le_i32(body, 0);
        let pos = le_i32(body, 4);
        let l_name = body[8] as usize;
        let n_cigar = le_u16(body, 12) as usize;
        let flag = le_u16(body, 14);
        let l_seq = le_i32(body, 16);
        if l_name == 0 || l_seq < 0 {
            return fmt_err("BAM record without a read name, or with a negative length");
        }
        let l_seq = l_seq as usize;
        let cig_at = 32 + l_name;
        let seq_at = cig_at + 4 * n_cigar;
        let aux_at = seq_at + l_seq.div_ceil(2) + l_seq;
        if aux_at > body.len() {
            return fmt_err("BAM record fields overrun the record");
        }
        let cigar = |b: &[u8]| -> Vec<u32> { b.as_chunks::<4>().0.iter().map(|&c| u32::from_le_bytes(c)).collect() };
        let aux = &body[aux_at..];
        // bam_tag2cigar: a CIGAR in a CG tag behind a placeholder
        let cg = if n_cigar > 0 && ref_id >= 0 && pos >= 0 && le_u32(body, cig_at) & 15 == crate::cram::cigar::S && (le_u32(body, cig_at) >> 4) as usize == l_seq {
            cg_tag(aux, n_cigar)
        } else {
            None
        };
        let name_ok = body[cig_at - 1] == 0;
        let start = self.data.len();
        let mapped = flag & 4 == 0;
        let rlen = if cg.is_none() && name_ok {
            // as read: copied, the bin worked out again when there is a CIGAR
            self.data.extend_from_slice(rec);
            let ops = body[cig_at..seq_at].as_chunks::<4>().0.iter().map(|&c| u32::from_le_bytes(c));
            let rlen = if mapped { ref_len(ops) } else { 0 };
            if n_cigar > 0 {
                let bin = reg2bin(pos as i64, pos as i64 + rlen.max(1));
                self.data[start + 14..start + 16].copy_from_slice(&bin.to_le_bytes());
            }
            rlen
        } else {
            // rebuilt: the read name ended with a NUL, the CIGAR from the CG tag
            let mut name = body[32..cig_at].to_vec();
            if !name_ok {
                name.push(0);
            }
            if name.len() > 255 {
                return fmt_err(format!("query name longer than 254 characters: {}", String::from_utf8_lossy(&name)));
            }
            let (real, aux_rest): (Vec<u32>, Vec<u8>) = match cg {
                Some((at, len, ops)) => (cigar(ops), [&aux[..at], &aux[at + len..]].concat()),
                None => (cigar(&body[cig_at..seq_at]), aux.to_vec()),
            };
            let rlen = if mapped { ref_len(real.iter().copied()) } else { 0 };
            let long = real.len() > 0xffff;
            put_core(
                &mut self.data,
                &Core {
                    ref_id,
                    pos,
                    l_name: name.len() as u8,
                    mapq: body[9],
                    bin: if real.is_empty() { le_u16(body, 10) } else { reg2bin(pos as i64, pos as i64 + rlen.max(1)) },
                    n_cigar: if long { 2 } else { real.len() as u16 },
                    flag,
                    l_seq: l_seq as i32,
                    mate_ref: le_i32(body, 20),
                    mate_pos: le_i32(body, 24),
                    tlen: le_i32(body, 28),
                },
            );
            self.data.extend_from_slice(&name);
            if long {
                for c in long_cigar(&real, l_seq, &name)?.0 {
                    self.data.extend_from_slice(&c.to_le_bytes());
                }
            } else {
                for &c in &real {
                    self.data.extend_from_slice(&c.to_le_bytes());
                }
            }
            self.data.extend_from_slice(&body[seq_at..aux_at]);
            self.data.extend_from_slice(&aux_rest);
            if long {
                put_cg(&mut self.data, &real);
            }
            seal(&mut self.data, start)?;
            rlen
        };
        self.recs.push(Info { end_at: self.data.len(), ref_id, beg: pos as i64, end: pos as i64 + rlen.max(1), mapped });
        Ok(())
    }
}

/// Blocks per job handed to a compression thread (about 0.5 MiB; 2 MiB up
/// to 0.3.0). Jobs only group blocks for the threads, so the file does not
/// depend on it; the writer holds a few jobs per thread.
const BLOCKS_PER_JOB: usize = 8;

/// A position in the uncompressed stream: (block number, offset in it).
type At = (u64, u64);

/// A record's place, before its blocks' addresses are known.
#[derive(Clone, Copy, Debug)]
struct Pending {
    start: At,
    stop: At,
    ref_id: i32,
    beg: i64,
    end: i64,
    mapped: bool,
}

/// Full blocks to compress, and the placements they complete.
struct Job {
    seq: u64,
    raw: Vec<u8>,
    lens: Vec<u32>,
    first_block: u64,
    places: Vec<Pending>,
    /// blocks before this one hold no record still to be placed
    keep_from: u64,
}

/// A job, compressed.
struct Done {
    seq: u64,
    out: Vec<u8>,
    sizes: Vec<u32>,
    first_block: u64,
    places: Vec<Pending>,
    keep_from: u64,
}

fn lock<T>(m: &Mutex<T>) -> std::sync::MutexGuard<'_, T> {
    m.lock().unwrap_or_else(PoisonError::into_inner)
}

/// The jobs queue between the caller's thread and the compression threads:
/// bounded, and any idle thread takes the next job (as mmio's BGZF writer).
struct Jobs {
    q: Mutex<JobsState>,
    ready: Condvar,
    room: Condvar,
}

struct JobsState {
    jobs: VecDeque<Job>,
    cap: usize,
    closed: bool,
    workers: usize,
}

impl Jobs {
    /// Queues a job, waiting while the queue is full; false once no worker is left.
    fn push(&self, job: Job) -> bool {
        let mut q = lock(&self.q);
        while q.jobs.len() >= q.cap && q.workers > 0 {
            q = self.room.wait(q).unwrap_or_else(PoisonError::into_inner);
        }
        if q.workers == 0 {
            return false;
        }
        q.jobs.push_back(job);
        drop(q);
        self.ready.notify_one();
        true
    }

    fn pop(&self) -> Option<Job> {
        let mut q = lock(&self.q);
        loop {
            if let Some(job) = q.jobs.pop_front() {
                drop(q);
                self.room.notify_one();
                return Some(job);
            }
            if q.closed {
                return None;
            }
            q = self.ready.wait(q).unwrap_or_else(PoisonError::into_inner);
        }
    }

    fn close(&self) {
        lock(&self.q).closed = true;
        self.ready.notify_all();
    }
}

/// Counts a worker out when it ends, even by a panic, so `push` never waits
/// for a worker that is gone.
struct WorkerExit(Arc<Jobs>);

impl Drop for WorkerExit {
    fn drop(&mut self) {
        lock(&self.0.q).workers -= 1;
        self.0.room.notify_all();
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum State {
    Open,
    Finished,
    Failed,
}

/// Writes a BAM file: the header (at [`Writer::new`]), then records, in
/// BGZF blocks laid out as htslib lays them out and compressed on worker
/// threads; [`Writer::finish`] ends the file. A writer thread owns the
/// output. Dropped without `finish`, the writer still writes what it has,
/// but not the end-of-file block, so an unfinished file does not pass for
/// a complete one.
pub struct Writer<W: Write + Send + 'static> {
    offsets: bool,
    /// the job's finished blocks, then the open block
    job: Vec<u8>,
    /// lengths of the job's finished blocks
    lens: Vec<u32>,
    /// where the open block starts in `job`
    open_at: usize,
    /// number of the open block in the file
    block_no: u64,
    /// number of the job's first block
    first_block: u64,
    pending: VecDeque<Pending>,
    seq: u64,
    jobs: Arc<Jobs>,
    spare: Receiver<Vec<u8>>,
    workers: Vec<JoinHandle<()>>,
    writer: Option<JoinHandle<io::Result<(W, u64)>>>,
    /// after finish: where the end-of-file block starts
    eof_at: Option<u64>,
    finished: Arc<AtomicU64>,
    placed: Receiver<Vec<Placed>>,
    state: State,
    inner: Option<W>,
    read_groups: Vec<String>,
    scratch: Batch,
}

impl<W: Write + Send + 'static> Writer<W> {
    /// Starts a BAM file on `w` and writes `header`: its text, and its
    /// references' names and lengths.
    pub fn new(w: W, header: &SamHeader, o: &Options) -> Result<Self> {
        Self::with_text(w, header, header.text.as_bytes(), o)
    }

    /// As [`Writer::new`], with the header text given as the bytes to
    /// write, such as a BAM file's own ([`crate::bam::Reader::header_bytes`]:
    /// with any NUL padding, which samtools keeps when it does not change
    /// the header). The references are still `header`'s.
    pub fn with_text(w: W, header: &SamHeader, text: &[u8], o: &Options) -> Result<Self> {
        let threads = if o.threads == 0 { rayon::current_num_threads().max(1) } else { o.threads };
        let level = o.level.min(mmio::bgzf::MAX_LEVEL);
        let jobs = Arc::new(Jobs {
            q: Mutex::new(JobsState { jobs: VecDeque::with_capacity(2 * threads), cap: 2 * threads, closed: false, workers: threads }),
            ready: Condvar::new(),
            room: Condvar::new(),
        });
        let (done_tx, done_rx) = sync_channel::<Done>(4 * threads);
        let (spare_tx, spare_rx) = sync_channel::<Vec<u8>>(4 * threads);
        let pool: Arc<Mutex<Vec<Vec<u8>>>> = Arc::default();
        let mut workers = Vec::with_capacity(threads);
        for i in 0..threads {
            let (jobs, done_tx, spare_tx, pool) = (Arc::clone(&jobs), done_tx.clone(), spare_tx.clone(), Arc::clone(&pool));
            let worker = thread::Builder::new().name(format!("mmst-bam-{i}")).spawn(move || compress_jobs(&jobs, level, &done_tx, &spare_tx, &pool))?;
            workers.push(worker);
        }
        drop(done_tx);
        let (placed_tx, placed_rx) = channel();
        let finished = Arc::new(AtomicU64::new(0));
        let total = Arc::clone(&finished);
        let writer = thread::Builder::new().name("mmst-bam-write".into()).spawn(move || write_blocks(w, &done_rx, &pool, threads, &placed_tx, &total))?;
        let mut s = Writer {
            offsets: o.offsets,
            job: Vec::with_capacity(BLOCK_DATA * BLOCKS_PER_JOB),
            lens: Vec::with_capacity(BLOCKS_PER_JOB),
            open_at: 0,
            block_no: 0,
            first_block: 0,
            pending: VecDeque::new(),
            seq: 0,
            jobs,
            spare: spare_rx,
            workers,
            writer: Some(writer),
            eof_at: None,
            finished,
            placed: placed_rx,
            state: State::Open,
            inner: None,
            read_groups: header.read_groups.clone(),
            scratch: Batch::new(),
        };
        // bam_hdr_write: magic, text, references, then a block boundary
        let mut h = Vec::with_capacity(16 + text.len() + 32 * header.refs.len());
        h.extend_from_slice(b"BAM\x01");
        let l_text = u32::try_from(text.len()).map_err(|_| Error::Format("header too long for BAM".into()))?;
        h.extend_from_slice(&l_text.to_le_bytes());
        h.extend_from_slice(text);
        h.extend_from_slice(&(header.refs.len() as u32).to_le_bytes());
        for (name, len) in &header.refs {
            h.extend_from_slice(&(name.len() as u32 + 1).to_le_bytes());
            h.extend_from_slice(name.as_bytes());
            h.push(0);
            h.extend_from_slice(&((*len).min(u32::MAX as u64) as u32).to_le_bytes());
        }
        s.put(&h);
        s.end_block()?;
        Ok(s)
    }

    fn open_len(&self) -> usize {
        self.job.len() - self.open_at
    }

    /// Appends bytes, ending blocks as they fill (htslib's `bgzf_write`).
    /// The job is not sent here, in the middle of a record (BW-05).
    fn put(&mut self, mut data: &[u8]) {
        while !data.is_empty() {
            let n = (BLOCK_DATA - self.open_len()).min(data.len());
            self.job.extend_from_slice(&data[..n]);
            data = &data[n..];
            if self.open_len() == BLOCK_DATA {
                self.close_block();
            }
        }
    }

    /// Ends the open block, if it holds anything.
    fn close_block(&mut self) {
        let n = self.open_len();
        if n == 0 {
            return;
        }
        self.lens.push(n as u32);
        self.open_at = self.job.len();
        self.block_no += 1;
    }

    /// Ends the open block, if it holds anything (htslib's `bgzf_flush`),
    /// between records, and sends the job once it is full.
    fn end_block(&mut self) -> Result<()> {
        self.close_block();
        self.send_if_full()
    }

    /// Sends the job if it is full and the open block empty. Called only
    /// between records, so every record written goes with the job holding
    /// its end, and starts in that job's blocks: up to BW-05 a record that
    /// filled the job's last block exactly (or spanned blocks) sent the job
    /// before its placement was noted, and the address of the block it
    /// began in was dropped (a panic in the writer thread, with offsets on).
    fn send_if_full(&mut self) -> Result<()> {
        if self.lens.len() >= BLOCKS_PER_JOB && self.open_len() == 0 {
            self.send()?;
        }
        Ok(())
    }

    /// Hands the job's finished blocks (the open block is empty) to the
    /// compression threads, with the placements they complete.
    fn send(&mut self) -> Result<()> {
        if self.lens.is_empty() {
            return Ok(());
        }
        let after = self.block_no;
        let mut places = Vec::new();
        while let Some(p) = self.pending.front() {
            if p.stop.0 < after || (p.stop.0 == after && p.stop.1 == 0) {
                places.push(*p);
                self.pending.pop_front();
            } else {
                break;
            }
        }
        let keep_from = self.pending.front().map_or(after, |p| p.start.0);
        let fresh = self.spare.try_recv().unwrap_or_else(|_| Vec::with_capacity(BLOCK_DATA * BLOCKS_PER_JOB));
        let job = Job {
            seq: self.seq,
            raw: std::mem::replace(&mut self.job, fresh),
            lens: std::mem::replace(&mut self.lens, Vec::with_capacity(BLOCKS_PER_JOB)),
            first_block: self.first_block,
            places,
            keep_from,
        };
        if !self.jobs.push(job) {
            return Err(self.fail().into());
        }
        self.seq += 1;
        self.first_block = after;
        self.open_at = 0;
        Ok(())
    }

    /// One encoded record (htslib's `bgzf_flush_try`, then `bgzf_write`).
    fn put_record(&mut self, rec: &[u8], info: &Info) -> Result<()> {
        if self.open_len() + rec.len() > BLOCK_DATA {
            self.end_block()?;
        }
        let start = (self.block_no, self.open_len() as u64);
        self.put(rec);
        if self.offsets {
            let stop = (self.block_no, self.open_len() as u64);
            self.pending.push_back(Pending { start, stop, ref_id: info.ref_id, beg: info.beg, end: info.end, mapped: info.mapped });
        }
        self.send_if_full()
    }

    fn check_open(&self) -> Result<()> {
        match self.state {
            State::Open => Ok(()),
            _ => Err(closed().into()),
        }
    }

    /// Writes the records of a batch, in order.
    pub fn write_batch(&mut self, b: &Batch) -> Result<()> {
        self.check_open()?;
        let mut at = 0;
        for info in &b.recs {
            self.put_record(&b.data[at..info.end_at], info)?;
            at = info.end_at;
        }
        Ok(())
    }

    /// Encodes and writes one record ([`encode_record`]). For many records,
    /// encoding [`Batch`]es on several threads is faster.
    pub fn write_record(&mut self, r: &Record) -> Result<()> {
        let mut b = std::mem::take(&mut self.scratch);
        b.clear();
        let res = encode(&mut b.data, r, &self.read_groups).map(|info| b.recs.push(info)).and_then(|_| self.write_batch(&b));
        self.scratch = b;
        res
    }

    /// Appends the placements of records whose blocks are written so far
    /// (with [`Options::offsets`]; nothing otherwise), in file order.
    pub fn drain_placed(&mut self, out: &mut Vec<Placed>) {
        while let Ok(v) = self.placed.try_recv() {
            out.extend_from_slice(&v);
        }
    }

    /// Writes the last block and the end-of-file block, waits until all is
    /// written, and reports the first error. The remaining placements are
    /// then ready for [`Writer::drain_placed`].
    pub fn finish(&mut self) -> Result<()> {
        match self.state {
            State::Finished => return Ok(()),
            State::Failed => return Err(closed().into()),
            State::Open => {}
        }
        let r = self.end_block().and_then(|_| self.send()).and_then(|_| self.close(true).map_err(Error::from));
        self.state = if r.is_ok() { State::Finished } else { State::Failed };
        r
    }

    /// After a successful [`Writer::finish`], the virtual offset of the
    /// end-of-file block (its address `<< 16`): where htslib ends a BAI or
    /// CSI built while writing (`hts_idx_amend_last` and `hts_idx_finish`).
    pub fn eof_offset(&self) -> Option<u64> {
        self.eof_at.map(|a| a << 16)
    }

    /// The output, after a successful [`Writer::finish`].
    pub fn into_inner(mut self) -> Option<W> {
        self.inner.take()
    }

    /// The pipeline stopped (the writer thread failed): shut it down and
    /// return the writer's error.
    fn fail(&mut self) -> io::Error {
        self.state = State::Failed;
        self.jobs.close();
        for w in self.workers.drain(..) {
            let _ = w.join();
        }
        match self.writer.take().map(JoinHandle::join) {
            Some(Ok(Err(e))) => e,
            Some(Err(_)) => io::Error::other("BAM writer thread panicked"),
            _ => io::Error::other("BAM writer stopped"),
        }
    }

    /// Closes the pipeline and waits; `complete` ends the file with EOF.
    fn close(&mut self, complete: bool) -> io::Result<()> {
        if complete {
            self.finished.store(self.seq + 1, Ordering::Release);
        }
        self.jobs.close();
        let mut died = false;
        for w in self.workers.drain(..) {
            died |= w.join().is_err();
        }
        let r = match self.writer.take() {
            Some(w) => w.join().unwrap_or_else(|_| Err(io::Error::other("BAM writer thread panicked"))),
            None => return Ok(()),
        };
        let (inner, eof_at) = r?;
        self.inner = Some(inner);
        if complete {
            self.eof_at = Some(eof_at);
        }
        if died {
            return Err(io::Error::other("a BGZF compression thread panicked"));
        }
        Ok(())
    }
}

fn closed() -> io::Error {
    io::Error::other("the BAM writer is closed (finished, or stopped by an earlier error)")
}

impl<W: Write + Send + 'static> Drop for Writer<W> {
    fn drop(&mut self) {
        if self.state == State::Open {
            // what was written, without the end-of-file block
            let _ = self.end_block();
            let _ = self.send();
            let _ = self.close(false);
        }
    }
}

/// A compression thread: jobs in, compressed blocks out.
fn compress_jobs(jobs: &Arc<Jobs>, level: u32, done: &SyncSender<Done>, spare: &SyncSender<Vec<u8>>, pool: &Mutex<Vec<Vec<u8>>>) {
    let _exit = WorkerExit(Arc::clone(jobs));
    let mut c = Compressor::new(level);
    while let Some(job) = jobs.pop() {
        let mut out = lock(pool).pop().unwrap_or_else(|| Vec::with_capacity(job.raw.len() / 2 + 1024));
        let mut sizes = Vec::with_capacity(job.lens.len());
        let mut at = 0;
        for &n in &job.lens {
            let before = out.len();
            c.block(&job.raw[at..at + n as usize], &mut out);
            sizes.push((out.len() - before) as u32);
            at += n as usize;
        }
        let mut raw = job.raw;
        raw.clear();
        let _ = spare.try_send(raw);
        let d = Done { seq: job.seq, out, sizes, first_block: job.first_block, places: job.places, keep_from: job.keep_from };
        if done.send(d).is_err() {
            break;
        }
    }
}

/// The writer thread: compressed jobs in file order to the output, block
/// addresses noted to place records; the EOF block when the file is complete.
/// Returns the output and the address after the last data block.
fn write_blocks<W: Write>(mut inner: W, done: &Receiver<Done>, pool: &Mutex<Vec<Vec<u8>>>, threads: usize, placed: &Sender<Vec<Placed>>, total: &AtomicU64) -> io::Result<(W, u64)> {
    let mut pending = BTreeMap::new();
    let mut next = 0u64;
    let mut addr = 0u64;
    // addresses of blocks from `base` on, while a record still to be placed starts there
    let (mut addrs, mut base) = (VecDeque::<u64>::new(), 0u64);
    while let Ok(d) = done.recv() {
        pending.insert(d.seq, d);
        while let Some(mut d) = pending.remove(&next) {
            inner.write_all(&d.out)?;
            for &s in &d.sizes {
                addrs.push_back(addr);
                addr += s as u64;
            }
            let after = d.first_block + d.sizes.len() as u64;
            if !d.places.is_empty() {
                let voff = |(b, off): At| -> io::Result<u64> {
                    let a = if b == after { Some(addr) } else { b.checked_sub(base).and_then(|i| addrs.get(i as usize).copied()) };
                    a.map(|a| a << 16 | off).ok_or_else(|| io::Error::other(format!("BAM writer: the address of block {b} is no longer known")))
                };
                let v = d
                    .places
                    .iter()
                    .map(|p| {
                        Ok(Placed { ref_id: p.ref_id, beg: p.beg, end: p.end, start: voff(p.start)?, stop: voff(p.stop)?, mapped: p.mapped })
                    })
                    .collect::<io::Result<Vec<_>>>()?;
                let _ = placed.send(v);
            }
            while base < d.keep_from && !addrs.is_empty() {
                addrs.pop_front();
                base += 1;
            }
            next += 1;
            d.out.clear();
            let mut p = lock(pool);
            if p.len() < 6 * threads {
                p.push(d.out);
            }
        }
    }
    match total.load(Ordering::Acquire) {
        0 => {}
        t if t - 1 == next => inner.write_all(&EOF)?,
        t => return Err(io::Error::other(format!("BAM output incomplete: {next} of {} jobs written", t - 1))),
    }
    inner.flush()?;
    Ok((inner, addr))
}

/// The records of a BAM chunk, if `chunk` is one.
fn as_bam(chunk: &dyn Any) -> Option<&crate::bam::Chunk> {
    if let Some(c) = chunk.downcast_ref::<crate::bam::Chunk>() {
        return Some(c);
    }
    match chunk.downcast_ref::<AnyChunk>() {
        Some(AnyChunk::Bam(c)) => Some(c),
        _ => None,
    }
}

/// A source whose BAM chunks decode only what the filter needs (their
/// records are copied as they are); other chunks decode in full.
struct Lean<'a, S> {
    inner: &'a mut S,
    filter: Arc<Want>,
}

/// A chunk of [`Lean`]'s, with what to decode of BAM records.
struct LeanChunk<C> {
    chunk: C,
    filter: Arc<Want>,
}

impl<S: Source> Source for Lean<'_, S>
where
    S::Chunk: 'static,
{
    type Chunk = LeanChunk<S::Chunk>;
    fn header(&self) -> &SamHeader {
        self.inner.header()
    }
    fn next_chunk(&mut self, want: &Want) -> Result<Option<Self::Chunk>> {
        Ok(self.inner.next_chunk(want)?.map(|chunk| LeanChunk { chunk, filter: Arc::clone(&self.filter) }))
    }
    fn decode(c: &Self::Chunk, want: &Want, ctx: &Context, out: &mut Records) -> Result<()> {
        match as_bam(&c.chunk) {
            Some(b) => crate::bam::decode_chunk(b, &c.filter, ctx, out),
            None => S::decode(&c.chunk, want, ctx, out),
        }
    }
}

/// Writes the records of any input (CRAM, BAM or SAM) to `w`, on all
/// threads: chunks are decoded and encoded on rayon's pool and written in
/// order, so the file is the same for any number of threads. Records from
/// BAM input are copied as stored ([`Batch::push_raw`]); `keep` sees the
/// fields `filter` asks for (flags, positions and reference IDs always),
/// and from CRAM and SAM every field. At most `limit` records are written;
/// `placed` gets the placements as they become known (with
/// [`Options::offsets`]; the last ones come from [`Writer::drain_placed`]
/// after [`Writer::finish`]), and an error from it stops the writing and is
/// returned. Returns how many records were written; `w` still needs
/// finishing.
pub fn write_records<S, W, K, P>(input: &mut S, ctx: &Context, w: &mut Writer<W>, filter: &Want, limit: u64, keep: K, mut placed: P) -> Result<u64>
where
    S: Source,
    S::Chunk: 'static,
    W: Write + Send + 'static,
    K: Fn(&Record) -> bool + Sync,
    P: FnMut(&[Placed]) -> Result<()>,
{
    if limit == 0 {
        return Ok(0);
    }
    let header = input.header().clone();
    let pool: Mutex<Vec<Batch>> = Mutex::new(Vec::new());
    let (mut n, mut err, mut buf) = (0u64, None, Vec::new());
    let threads = rayon::current_num_threads().max(1);
    crate::par::for_each_container_with(
        &mut Lean { inner: input, filter: Arc::new(filter.clone()) },
        // as view to SAM: 4 per thread took no less time on whole ToL files, and 0.45 GB more
        // memory on a raw HiFi BAM (1.7 GB against 1.25 GB, 8 threads)
        2 * threads,
        &Want::all(),
        ctx,
        |chunk, recs| {
            let mut b = lock(&pool).pop().unwrap_or_default();
            b.clear();
            if let Some(raw) = as_bam(&chunk.chunk) {
                b.push_chunk(raw, recs, &keep)?;
            } else {
                for r in recs.iter().filter(|r| keep(r)) {
                    b.push(r, &header)?;
                }
            }
            Ok(b)
        },
        |mut b| {
            if n + b.len() as u64 > limit {
                b.truncate((limit - n) as usize);
            }
            n += b.len() as u64;
            if let Err(e) = w.write_batch(&b) {
                err = Some(e);
                return false;
            }
            buf.clear();
            w.drain_placed(&mut buf);
            if !buf.is_empty()
                && let Err(e) = placed(&buf)
            {
                err = Some(e);
                return false;
            }
            lock(&pool).push(b);
            n < limit
        },
    )?;
    if let Some(e) = err {
        return Err(e);
    }
    Ok(n)
}

/// Converts a file of any format (CRAM, BAM or SAM) to a BAM file, keeping
/// every record; mapped reads in CRAM need the reference. Returns how many
/// records were written.
///
/// ```no_run
/// let fasta = mmst::Fasta::open("ref.fa.gz")?;
/// let n = mmst::bam::write::convert("aln.cram", "aln.bam", Some(&fasta), &Default::default())?;
/// println!("{n} records");
/// # Ok::<(), mmst::Error>(())
/// ```
pub fn convert(
    input: impl AsRef<std::path::Path>,
    output: impl AsRef<std::path::Path>,
    reference: Option<&dyn crate::reference::Reference>,
    o: &Options,
) -> Result<u64> {
    let mut r = crate::open(input.as_ref())?;
    let header = r.header().clone();
    let prefix = input.as_ref().file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_default();
    let ctx = Context { header: Some(&header), reference, name_prefix: &prefix, ..Default::default() };
    let out = std::io::BufWriter::with_capacity(4 << 20, std::fs::File::create(output)?);
    let mut w = Writer::new(out, &header, o)?;
    let n = write_records(&mut r, &ctx, &mut w, &Want::default(), u64::MAX, |_| true, |_| Ok(()))?;
    w.finish()?;
    Ok(n)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// htslib's hts_reg2bin, transcribed loop for loop.
    fn hts_reg2bin(beg: i64, end: i64) -> i32 {
        let (min_shift, n_lvls) = (14, 5);
        let mut s = min_shift;
        let mut t = ((1i64 << ((n_lvls << 1) + n_lvls)) - 1) / 7;
        let end = end - 1;
        let mut l = n_lvls;
        while l > 0 {
            if beg >> s == end >> s {
                return (t + (beg >> s)) as i32;
            }
            l -= 1;
            s += 3;
            t -= 1 << ((l << 1) + l);
        }
        0
    }

    #[test]
    fn bins() {
        // unplaced, one base at 0, the first 16 kb, across 16 kb bins, the top bin
        assert_eq!(reg2bin(-1, 0), 4680);
        assert_eq!(reg2bin(0, 1), 4681);
        assert_eq!(reg2bin(0, 16384), 4681);
        assert_eq!(reg2bin(16383, 16385), 585);
        assert_eq!(reg2bin(0, 1 << 29), 0);
        let mut x = 0x9e37_79b9_7f4a_7c15u64;
        for _ in 0..20_000 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            let beg = (x % (1 << 31)) as i64 - 1;
            let end = beg + 1 + (x >> 40) as i64 % [10, 1000, 100_000, 10_000_000][(x >> 60) as usize % 4];
            assert_eq!(reg2bin(beg, end), hts_reg2bin(beg, end) as u16, "{beg}-{end}");
        }
    }

    fn rec(name: &str, flag: u16, pos: i64, cigar: &[u32], seq: &[u8]) -> Record {
        Record {
            name: name.as_bytes().to_vec(),
            flag,
            ref_id: if pos > 0 { 0 } else { -1 },
            pos,
            mapq: 60,
            cigar: cigar.to_vec(),
            mate_ref: -1,
            read_group: -1,
            seq: seq.to_vec(),
            ..Default::default()
        }
    }

    /// Records go back and forth through mmst's BAM reader unchanged, and
    /// raw copies of them equal their encoding.
    #[test]
    fn encode_then_read() {
        let h = SamHeader::parse("@SQ\tSN:chr1\tLN:100000\n@RG\tID:g1\n");
        let mut long: Vec<u32> = (0..70_000).map(|i| if i % 2 == 0 { 1 << 4 } else { 1 << 4 | 1 }).collect();
        long.push(5 << 4);
        let long_seq = vec![b'A'; 35_005];
        let mut recs = vec![
            rec("r1", 0, 100, &[4 << 4], b"ACGT"),
            rec("r2", 4, 0, &[], b"ACGTN"),
            rec("", 4, 0, &[], b""),
            rec("r4", 16, 200, &[2 << 4 | 4, 3 << 4, 1 << 4 | 2], b"ACMGR"),
            rec("long", 0, 300, &long, &long_seq),
        ];
        recs[0].qual = vec![30, 31, 32, 33];
        recs[0].aux = b"NMC\x01XZZhello\0".to_vec();
        recs[1].read_group = 0;
        let mut b = Batch::new();
        for r in &recs {
            b.push(r, &h).expect("encode");
        }
        let mut raw = Batch::new();
        let mut at = 0;
        for _ in &recs {
            let n = 4 + le_u32(&b.data, at) as usize;
            raw.push_raw(&b.data[at..at + n]).expect("raw");
            at += n;
        }
        assert_eq!(raw.data, b.data);
        let chunk = crate::bam::Chunk(b.data.clone());
        let mut out = Records::new();
        crate::bam::decode_chunk(&chunk, &Want::all(), &Context::default(), &mut out).expect("decode");
        assert_eq!(out.len(), recs.len());
        for (got, want) in out.iter().zip(&recs) {
            assert_eq!(got.name, if want.name.is_empty() { b"*".to_vec() } else { want.name.clone() });
            assert_eq!(got.cigar, want.cigar);
            assert_eq!(got.seq, want.seq);
            assert_eq!(got.pos, want.pos);
            if !want.qual.is_empty() {
                assert_eq!(got.qual, want.qual);
            } else {
                assert!(got.qual.iter().all(|&q| q == 0xff));
            }
        }
        assert_eq!(out[1].tags().next().map(|t| t.name), Some(*b"RG"));
        // the long CIGAR: a placeholder, and CG:B:I last
        let n_cigar = u16::from_le_bytes([b.data[b.recs[3].end_at + 16], b.data[b.recs[3].end_at + 17]]);
        assert_eq!(n_cigar, 2);
    }
}
