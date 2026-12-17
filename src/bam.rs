//! BAM reading. The compressed file is read in batches of BGZF blocks;
//! several batches inflate at once on all threads while the next is read,
//! and each is cut into chunks of whole records, which [`decode_chunk`]
//! parses (on any thread) into the same [`Record`](crate::Record)s CRAM
//! gives, decoding only what [`Want`] asks for. BAM already stores tags in
//! the layout [`Record::aux`](crate::Record::aux) uses.
//!
//! The reader also knows where each record is in the file: its virtual
//! offset, the compressed block's file offset `<< 16` plus the offset in the
//! inflated block, as htslib gives it. [`Reader::next_placed`] returns
//! chunks with their records' offsets (for indexing:
//! [`crate::hts_index`]), and [`Reader::seek_virtual`] moves to a record
//! (for region queries).
//!
//! Writing BAM, as samtools writes it, is in [`write`](mod@write) ([`Writer`]).

pub mod write;

pub use write::Writer;

use crate::cram::{Context, Records, SamHeader, Want};
use crate::error::{Error, Result, fmt_err};
use rayon::prelude::*;
use std::collections::VecDeque;
use std::io::Read;
use std::mem::MaybeUninit;
use std::sync::mpsc;

/// Compressed bytes read per batch of BGZF blocks (a few blocks: 4 MiB up
/// to 0.3.0). Each batch becomes a chunk of records, and the commands keep
/// a few chunks per thread on their way, so this sets how much memory a
/// walk over a BAM file takes: indexing a Hi-C BAM on 8 threads took 0.45
/// GB with 4 MiB, 80 MB with this, and less time.
const BATCH: usize = 128 << 10;

/// Batches inflating at once per thread, so that reading the file,
/// inflating and decoding records overlap and every thread has blocks to
/// inflate.
const IN_FLIGHT_PER_THREAD: usize = 8;

/// The largest block BGZF allows, compressed or not.
const MAX_BLOCK: usize = 1 << 16;

/// Compressed bytes, and the range of each whole BGZF block in them.
type Batch = (Vec<u8>, Vec<(usize, usize)>);

/// Where a BGZF block's bytes are: `start` and `len` in the inflated
/// stream (counted from the start of the file, or of the block a seek went
/// to), `addr` and `clen` in the file.
#[derive(Clone, Copy, Debug)]
struct Span {
    start: u64,
    len: u32,
    addr: u64,
    clen: u32,
}

/// A batch, inflated.
struct Inflated {
    data: Vec<u8>,
    /// for each block: where it starts in `data`, and where the records
    /// walked from there (as if one began there) stop; blocks whose walk
    /// finds no whole record are left out
    scanned: Vec<(usize, usize)>,
    /// the compressed bytes' buffer, to reuse
    raw: Vec<u8>,
}

/// Reads a BAM file chunk by chunk.
pub struct Reader<R: Read> {
    r: R,
    /// inflates blocks; its own pool, because the parallel walkers' workers
    /// may all be waiting on this reader (inflating on the global pool from
    /// the walker's reader thread would then never finish)
    pool: rayon::ThreadPool,
    /// compressed bytes read after the last whole block
    raw: Vec<u8>,
    /// buffers for compressed batches, to reuse
    spare: Vec<Vec<u8>>,
    /// compressed bytes per batch
    batch: usize,
    /// batches being inflated, oldest first
    inflating: VecDeque<mpsc::Receiver<Result<Inflated>>>,
    /// how many may be ([`IN_FLIGHT_PER_THREAD`] per thread of the pool)
    in_flight: usize,
    /// decompressed bytes not yet handed out (a record may span batches)
    pending: Vec<u8>,
    /// whole records read but not yet handed out (by [`Reader::next_records`]),
    /// before `pending`
    carry: Vec<u8>,
    /// the compressed input is all read
    eof: bool,
    /// file offset of `raw[0]`: where the next batch's bytes start
    raw_addr: u64,
    /// blocks read whose inflated bytes are not all handed out, in file order
    spans: VecDeque<Span>,
    /// stream offset where the next block read starts
    stream_end: u64,
    /// stream offset of `pending[0]`: the end of what was handed out
    handed: u64,
    /// virtual offset where the next chunk's first record starts
    next_voff: u64,
    /// virtual offset just past the header
    header_voff: u64,
    /// read no block starting at or after this file offset (after a seek)
    stop: Option<u64>,
    /// the virtual offset a seek's records are wanted up to
    until: u64,
    /// reading ended at `stop`
    stopped: bool,
    /// inflated bytes to drop at the start of the next batch (after a seek)
    skip: usize,
    /// The SAM header (text, and the reference list BAM stores).
    pub header: SamHeader,
    /// the header text as stored (`l_text` bytes)
    text: Vec<u8>,
}

/// Whole BAM records, still in their binary form.
pub struct Chunk(pub Vec<u8>);

/// A [`Chunk`] with the virtual offsets of its records, from
/// [`Reader::next_placed`]. Offsets are those htslib's `bgzf_tell` gives
/// before and after reading each record: a record that ends exactly at the
/// end of a block ends at the next block's address `<< 16`.
pub struct Placed {
    /// The records.
    pub chunk: Chunk,
    /// Virtual offset where the first record starts.
    pub start: u64,
    /// Virtual offset just past the last record.
    pub end: u64,
    /// the blocks holding the chunk's bytes: (start in the chunk, which may
    /// be negative, inflated length, file address, compressed length)
    blocks: Vec<(i64, u32, u64, u32)>,
}

impl Placed {
    /// The virtual offset of the chunk's byte `at` (0 to its length): a
    /// record starting or ending there starts or ends at this offset.
    pub fn voffset(&self, at: usize) -> u64 {
        if at == 0 {
            return self.start;
        }
        if at >= self.chunk.0.len() || self.blocks.is_empty() {
            return self.end;
        }
        let b = (at - 1) as i64;
        let i = self.blocks.partition_point(|x| x.0 + x.1 as i64 <= b);
        Self::voff_in(&self.blocks[i.min(self.blocks.len() - 1)], at)
    }

    fn voff_in(blk: &(i64, u32, u64, u32), at: usize) -> u64 {
        let (s, len, addr, clen) = *blk;
        let rel = at as i64 - s;
        if rel < len as i64 { (addr << 16) | rel as u64 } else { (addr + clen as u64) << 16 }
    }

    /// Each record: its start and end virtual offsets and its bytes (the
    /// record after its 4-byte length, as [`record_span`] takes it).
    pub fn records(&self) -> PlacedRecords<'_> {
        PlacedRecords { p: self, at: 0, voff: self.start, blk: 0 }
    }
}

/// The records of a [`Placed`] chunk with their virtual offsets.
pub struct PlacedRecords<'a> {
    p: &'a Placed,
    at: usize,
    voff: u64,
    blk: usize,
}

impl<'a> Iterator for PlacedRecords<'a> {
    /// (start virtual offset, end virtual offset, record bytes)
    type Item = (u64, u64, &'a [u8]);

    fn next(&mut self) -> Option<Self::Item> {
        let b = &self.p.chunk.0;
        if self.at + 4 > b.len() {
            return None;
        }
        let bs = u32::from_le_bytes(b[self.at..self.at + 4].try_into().expect("4 bytes")) as usize;
        let end = (self.at + 4 + bs).min(b.len());
        let rec = &b[self.at + 4..end];
        let last = (end - 1) as i64;
        let bl = &self.p.blocks;
        while self.blk + 1 < bl.len() && bl[self.blk].0 + bl[self.blk].1 as i64 <= last {
            self.blk += 1;
        }
        let ev = if end == b.len() || bl.is_empty() { self.p.end } else { Placed::voff_in(&bl[self.blk], end) };
        let item = (self.voff, ev, rec);
        self.voff = ev;
        self.at = end;
        Some(item)
    }
}

/// A BAM record's reference, start and end (0-based, end exclusive) and
/// flags, as htslib reads them for indexing and region queries:
/// `(tid, pos, bam_endpos, flag)`. The end is the start plus the CIGAR's
/// reference length (from a `CG:B:I` tag when the CIGAR is the placeholder
/// for one), at least 1; unmapped records span 1 base. `rec` is the record
/// after its 4-byte length. Errors as htslib's `bam_read1`: a record too
/// short for its fields, and a mapped read whose CIGAR's query length is
/// not its sequence length.
pub fn record_span(rec: &[u8]) -> Result<(i32, i64, i64, u16)> {
    if rec.len() < 32 {
        return fmt_err("BAM record too short");
    }
    let tid = le_i32(rec, 0);
    let pos = le_i32(rec, 4) as i64;
    let l_name = rec[8] as usize;
    let n_cigar = u16::from_le_bytes([rec[12], rec[13]]) as usize;
    let flag = u16::from_le_bytes([rec[14], rec[15]]);
    let l_seq = le_i32(rec, 16);
    if l_seq < 0 || l_name < 1 {
        return fmt_err("BAM record fields overrun the record");
    }
    let l_seq = l_seq as usize;
    let cig_at = 32 + l_name;
    let aux_at = cig_at + 4 * n_cigar + l_seq.div_ceil(2) + l_seq;
    if aux_at > rec.len() {
        return fmt_err("BAM record fields overrun the record");
    }
    let op = |cig: &[u8], k: usize| u32::from_le_bytes(cig[4 * k..4 * k + 4].try_into().expect("4 bytes"));
    let mut cig = &rec[cig_at..cig_at + 4 * n_cigar];
    let mut n = n_cigar;
    // htslib's bam_tag2cigar: the real CIGAR of a long alignment is in CG:B:I
    if n > 0 && tid >= 0 && pos >= 0 && op(cig, 0) & 15 == crate::cram::cigar::S && (op(cig, 0) >> 4) as usize == l_seq {
        let aux = &rec[aux_at..];
        let mut at = 0;
        for tag in crate::cram::Tags::new(aux) {
            if &tag.name == b"CG" {
                if tag.ty == b'B' && matches!(tag.value.first(), Some(b'I' | b'i')) && tag.value.len() >= 5 {
                    let k = u32::from_le_bytes(tag.value[1..5].try_into().expect("4 bytes")) as usize;
                    if k >= n && k < 1 << 29 && tag.value.len() >= 5 + 4 * k {
                        cig = &aux[at + 3 + 5..at + 3 + 5 + 4 * k];
                        n = k;
                    }
                }
                break;
            }
            at += 3 + tag.value.len();
        }
    }
    let (mut rlen, mut qlen) = (0i64, 0i64);
    for k in 0..n {
        let c = op(cig, k);
        let (o, l) = (c & 15, (c >> 4) as i64);
        // htslib's bam_cigar_type: bit 1 query, bit 2 reference
        let ty = (0x3C1A7u32 >> (o << 1)) & 3;
        if ty & 1 != 0 {
            qlen += l;
        }
        if ty & 2 != 0 {
            rlen += l;
        }
    }
    if n > 0 && l_seq > 0 && flag & 4 == 0 && qlen != l_seq as i64 {
        return fmt_err(format!(
            "CIGAR and query sequence lengths differ for {}",
            String::from_utf8_lossy(record_name(rec))
        ));
    }
    if flag & 4 != 0 || rlen == 0 {
        rlen = 1;
    }
    Ok((tid, pos, pos + rlen, flag))
}

/// A BAM record's name (`rec` after its 4-byte length).
pub fn record_name(rec: &[u8]) -> &[u8] {
    let l = rec.get(8).map_or(0, |&l| l as usize);
    let n = rec.get(32..32 + l).unwrap_or(&[]);
    n.strip_suffix(b"\0").unwrap_or(n)
}

/// One whole BGZF block (as [`read_block`] gives it), inflated.
pub(crate) fn inflate_block(d: &mut zflate::Decompressor, block: &[u8]) -> Result<Vec<u8>> {
    let n = inflated_len(block)?;
    let mut v = Vec::with_capacity(n);
    inflate_into(d, block, &mut v.spare_capacity_mut()[..n])?;
    // SAFETY: inflate_into wrote all `n` bytes
    unsafe { v.set_len(n) };
    Ok(v)
}

/// The length of the BGZF block whose 18-byte header starts `h`.
pub(crate) fn block_len(h: &[u8]) -> Result<usize> {
    if h[0] != 0x1f || h[1] != 0x8b || h[3] & 4 == 0 || &h[12..14] != b"BC" {
        return fmt_err("not BGZF (is this a BAM file?)");
    }
    let n = u16::from_le_bytes([h[16], h[17]]) as usize + 1;
    if n < 18 + 8 {
        return fmt_err("BGZF block too short");
    }
    Ok(n)
}

/// One BGZF block, still compressed, or None at the end of the input.
pub(crate) fn read_block<R: Read>(r: &mut R) -> Result<Option<Vec<u8>>> {
    let mut h = [0u8; 18];
    let mut got = 0;
    while got < 18 {
        match r.read(&mut h[got..])? {
            0 if got == 0 => return Ok(None),
            0 => return fmt_err("BGZF block header truncated"),
            k => got += k,
        }
    }
    let mut b = vec![0u8; block_len(&h)?];
    b[..18].copy_from_slice(&h);
    r.read_exact(&mut b[18..])?;
    Ok(Some(b))
}

/// The bytes a whole block inflates to (its ISIZE field).
fn inflated_len(block: &[u8]) -> Result<usize> {
    let n = u32::from_le_bytes(block[block.len() - 4..].try_into().expect("4 bytes")) as usize;
    if n > MAX_BLOCK {
        return fmt_err("BGZF block claims more than 64 KiB");
    }
    Ok(n)
}

/// Inflates a whole block into `out`, which is exactly its ISIZE long,
/// checks its CRC and returns the bytes. `d` is reused from block to block.
fn inflate_into<'a>(d: &mut zflate::Decompressor, block: &[u8], out: &'a mut [MaybeUninit<u8>]) -> Result<&'a [u8]> {
    let n = block.len();
    let xlen = u16::from_le_bytes([block[10], block[11]]) as usize;
    if 12 + xlen + 8 > n {
        return fmt_err("BGZF block too short");
    }
    let data = &block[12 + xlen..n - 8];
    let crc = u32::from_le_bytes(block[n - 8..n - 4].try_into().expect("4 bytes"));
    // zflate writes to initialised memory: zeroed here, a block at a time, while in cache
    out.fill(MaybeUninit::new(0));
    // SAFETY: every byte of `out` was just written
    let out = unsafe { std::slice::from_raw_parts_mut(out.as_mut_ptr().cast::<u8>(), out.len()) };
    // the empty end-of-file block still has a deflate stream to check: a stream that
    // inflates to more than ISIZE fails for want of room
    let got = d
        .deflate_decompress(data, out)
        .map_err(|e| Error::Format(format!("BGZF block does not inflate: {e}")))?;
    if got != out.len() {
        return fmt_err("BGZF block does not inflate to its stated size");
    }
    if zflate::crc32(0, out) != crc {
        return fmt_err("BGZF block fails its CRC check");
    }
    Ok(out)
}

/// Inflates a batch of whole blocks (`raw[s..e]` for each range) into one
/// buffer, in order, on the current pool. Each block's records are walked
/// as soon as it is inflated, while its bytes are in cache, as if one began
/// at its start; [`whole_records_from`] uses the walks where that is so.
fn inflate_batch(raw: Vec<u8>, blocks: &[(usize, usize)]) -> Result<Inflated> {
    let sizes = blocks.iter().map(|&(s, e)| inflated_len(&raw[s..e])).collect::<Result<Vec<_>>>()?;
    let total: usize = sizes.iter().sum();
    let mut data = Vec::with_capacity(total);
    let mut parts = Vec::with_capacity(blocks.len());
    let mut rest = &mut data.spare_capacity_mut()[..total];
    let mut at = 0;
    for (&(s, e), &n) in blocks.iter().zip(&sizes) {
        let (here, after) = std::mem::take(&mut rest).split_at_mut(n);
        parts.push((&raw[s..e], here, at));
        rest = after;
        at += n;
    }
    let walks = parts
        .into_par_iter()
        .map_init(
            zflate::Decompressor::new,
            |d, (block, out, at)| Ok((at, at + whole_records(inflate_into(d, block, out)?))),
        )
        .collect::<Result<Vec<_>>>()?;
    // SAFETY: every block filled its part in full (inflate_into checks)
    unsafe { data.set_len(total) };
    let scanned = walks.into_iter().filter(|&(s, e)| e > s).collect();
    Ok(Inflated { data, scanned, raw })
}

/// The end of the last whole record in `b`.
fn whole_records(b: &[u8]) -> usize {
    whole_records_from(b, &[], 0)
}

/// The end of the last whole record in `b`, whose first record starts at
/// 0. `scanned` holds each block's (start, end of its own walk), offset by
/// `shift`: where this walk reaches a block's start, a record begins there,
/// so the block's walk holds and is skipped over. Writers such as samtools
/// start a block before any record that would not fit, so in their files
/// this walk is a jump per block, not a step per record (each step is a
/// cache miss on bytes another thread wrote).
fn whole_records_from(b: &[u8], scanned: &[(usize, usize)], shift: usize) -> usize {
    let mut pos = 0;
    let mut j = 0;
    loop {
        while j < scanned.len() && scanned[j].0 + shift < pos {
            j += 1;
        }
        if j < scanned.len() && scanned[j].0 + shift == pos {
            pos = scanned[j].1 + shift;
            j += 1;
            continue;
        }
        if pos + 4 > b.len() {
            return pos;
        }
        let bs = u32::from_le_bytes(b[pos..pos + 4].try_into().expect("4 bytes")) as usize;
        if pos + 4 + bs > b.len() {
            return pos;
        }
        pos += 4 + bs;
    }
}

impl<R: Read> Reader<R> {
    /// Reads the BAM header.
    pub fn new(r: R) -> Result<Self> {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(rayon::current_num_threads())
            .thread_name(|i| format!("mmst-bgzf-{i}"))
            .build()
            .map_err(|e| Error::Format(format!("thread pool: {e}")))?;
        let in_flight = IN_FLIGHT_PER_THREAD * pool.current_num_threads().max(1);
        let mut s = Self {
            r,
            pool,
            raw: Vec::new(),
            spare: Vec::new(),
            batch: BATCH,
            inflating: VecDeque::new(),
            in_flight,
            pending: Vec::new(),
            carry: Vec::new(),
            eof: false,
            raw_addr: 0,
            spans: VecDeque::new(),
            stream_end: 0,
            handed: 0,
            next_voff: 0,
            header_voff: 0,
            stop: None,
            until: 0,
            stopped: false,
            skip: 0,
            header: SamHeader::default(),
            text: Vec::new(),
        };
        s.fill(12)?;
        if s.pending.get(..4) != Some(b"BAM\x01") {
            return fmt_err("not a BAM file (no BAM magic)");
        }
        let l_text = i32::from_le_bytes(s.pending[4..8].try_into().expect("4 bytes")).max(0) as usize;
        s.fill(8 + l_text + 4)?;
        s.text = s.pending[8..8 + l_text].to_vec();
        let text = String::from_utf8_lossy(&s.text).trim_end_matches('\0').to_string();
        let mut at = 8 + l_text;
        let n_ref = i32::from_le_bytes(s.pending[at..at + 4].try_into().expect("4 bytes")).max(0) as usize;
        at += 4;
        let mut refs = Vec::with_capacity(n_ref);
        for _ in 0..n_ref {
            s.fill(at + 4)?;
            let l = i32::from_le_bytes(s.pending[at..at + 4].try_into().expect("4 bytes")).max(0) as usize;
            s.fill(at + 4 + l + 4)?;
            let name = String::from_utf8_lossy(&s.pending[at + 4..at + 4 + l]).trim_end_matches('\0').to_string();
            let len = i32::from_le_bytes(s.pending[at + 4 + l..at + 8 + l].try_into().expect("4 bytes")) as u64;
            refs.push((name, len));
            at += 8 + l;
        }
        s.pending.drain(..at);
        s.handed = at as u64;
        s.next_voff = s.voff_at(at as u64);
        s.header_voff = s.next_voff;
        s.trim_spans();
        let mut header = SamHeader::parse(&text);
        // the binary list is authoritative (the text may lack @SQ lines)
        header.refs = refs;
        s.header = header;
        Ok(s)
    }

    /// The header text exactly as the file stores it (its `l_text` bytes),
    /// which [`Reader::header`] holds without NUL padding at the end and
    /// with any bytes that are not UTF-8 replaced. samtools writes these
    /// bytes back when it does not change the header (`view -b --no-PG`).
    pub fn header_bytes(&self) -> &[u8] {
        &self.text
    }

    /// Inflates blocks one at a time until `n` bytes are pending.
    fn fill(&mut self, n: usize) -> Result<()> {
        let mut d = zflate::Decompressor::new();
        while self.pending.len() < n {
            let Some(b) = read_block(&mut self.r)? else {
                return fmt_err("BAM header truncated");
            };
            let (at, n) = (self.pending.len(), inflated_len(&b)?);
            self.spans.push_back(Span { start: self.stream_end, len: n as u32, addr: self.raw_addr, clen: b.len() as u32 });
            self.stream_end += n as u64;
            self.raw_addr += b.len() as u64;
            self.pending.reserve(n);
            inflate_into(&mut d, &b, &mut self.pending.spare_capacity_mut()[..n])?;
            // SAFETY: inflate_into wrote all `n` bytes
            unsafe { self.pending.set_len(at + n) };
        }
        Ok(())
    }

    /// The virtual offset of stream position `pos` (at least 1, at most
    /// what has been read): in the block holding byte `pos - 1`, or the
    /// next block's address when that byte ends its block.
    fn voff_at(&self, pos: u64) -> u64 {
        let b = pos.saturating_sub(1);
        match self.spans.iter().find(|s| s.len > 0 && s.start <= b && b < s.start + s.len as u64) {
            Some(s) if pos < s.start + s.len as u64 => (s.addr << 16) | (pos - s.start),
            Some(s) => (s.addr + s.clen as u64) << 16,
            None => self.next_voff,
        }
    }

    /// Drops the blocks whose bytes have all been handed out.
    fn trim_spans(&mut self) {
        while self.spans.front().is_some_and(|s| s.start + s.len as u64 <= self.handed) {
            self.spans.pop_front();
        }
    }

    /// The virtual offset just past the header (where `samtools index`
    /// starts).
    pub fn header_end(&self) -> u64 {
        self.header_voff
    }

    /// The virtual offset where the next record handed out starts.
    pub fn voffset(&self) -> u64 {
        self.next_voff
    }

    /// Records the hand-out of `len` bytes from `handed`; with `blocks`,
    /// returns the blocks holding them (for [`Placed`]).
    fn advance(&mut self, len: usize, blocks: bool) -> Vec<(i64, u32, u64, u32)> {
        let (a, b) = (self.handed, self.handed + len as u64);
        let v = if blocks {
            self.spans
                .iter()
                .take_while(|s| s.start < b)
                .filter(|s| s.len > 0 && s.start + s.len as u64 > a)
                .map(|s| (s.start as i64 - a as i64, s.len, s.addr, s.clen))
                .collect()
        } else {
            Vec::new()
        };
        if len > 0 {
            self.next_voff = self.voff_at(b);
        }
        self.handed = b;
        self.trim_spans();
        v
    }

    /// Reads about a batch of compressed bytes and returns them with the
    /// range of each whole block in them, or None at the end of the input.
    /// Bytes after the last whole block wait in `raw` for the next batch.
    fn read_batch(&mut self) -> Result<Option<Batch>> {
        if self.stop.is_some_and(|stop| self.raw_addr >= stop) {
            // what was read past the stop stays in `raw`
            self.eof = true;
            self.stopped = true;
            return Ok(None);
        }
        // reused buffers keep their length, so only new ones are zeroed
        let mut buf = self.spare.pop().unwrap_or_default();
        if buf.len() < self.batch.max(self.raw.len()) {
            buf.resize(self.batch.max(self.raw.len()), 0);
        }
        // after a seek: no further than the end of the last block wanted
        let cap = |s: &Self, len: usize| match s.stop {
            Some(stop) => len.min(((stop - s.raw_addr) as usize + MAX_BLOCK).max(s.raw.len())),
            None => len,
        };
        let mut limit = cap(self, buf.len());
        let mut filled = self.raw.len();
        buf[..filled].copy_from_slice(&self.raw);
        loop {
            while filled < limit {
                match self.r.read(&mut buf[filled..limit]) {
                    Ok(0) => {
                        self.eof = true;
                        break;
                    }
                    Ok(k) => filled += k,
                    Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                    Err(e) => return Err(e.into()),
                }
            }
            let mut blocks = Vec::new();
            let mut at = 0;
            let mut next = None;
            while filled - at >= 18 {
                if self.stop.is_some_and(|stop| self.raw_addr + at as u64 >= stop) {
                    self.stopped = true;
                    break;
                }
                let n = block_len(&buf[at..at + 18])?;
                if at + n > filled {
                    next = Some(n);
                    break;
                }
                blocks.push((at, at + n));
                at += n;
            }
            if self.stopped {
                self.eof = true;
            }
            if self.eof && !self.stopped && at < filled {
                return fmt_err("BAM file ends inside a BGZF block");
            }
            if !blocks.is_empty() || self.eof {
                for &(s, e) in &blocks {
                    let isize = u32::from_le_bytes(buf[e - 4..e].try_into().expect("4 bytes"));
                    self.spans.push_back(Span {
                        start: self.stream_end,
                        len: isize,
                        addr: self.raw_addr + s as u64,
                        clen: (e - s) as u32,
                    });
                    self.stream_end += isize as u64;
                }
                self.raw_addr += at as u64;
                self.raw.clear();
                self.raw.extend_from_slice(&buf[at..filled]);
                return Ok(if blocks.is_empty() { None } else { Some((buf, blocks)) });
            }
            // a batch smaller than one block (only in tests): make room for
            // the block, or for its header
            buf.resize(next.unwrap_or(18), 0);
            limit = cap(self, buf.len());
        }
    }

    /// The next chunk of whole records, or None at the end. While this
    /// thread reads ahead, up to [`IN_FLIGHT_PER_THREAD`] batches per thread inflate on the
    /// reader's own thread pool.
    pub fn next_chunk(&mut self) -> Result<Option<Chunk>> {
        let c = self.take_whole()?;
        if let Some(c) = &c {
            self.advance(c.0.len(), false);
        }
        Ok(c)
    }

    /// [`next_chunk`](Reader::next_chunk) with the virtual offsets of the
    /// records (for indexing and region queries).
    pub fn next_placed(&mut self) -> Result<Option<Placed>> {
        let Some(c) = self.take_whole()? else { return Ok(None) };
        let start = self.next_voff;
        let blocks = self.advance(c.0.len(), true);
        Ok(Some(Placed { chunk: c, start, end: self.next_voff, blocks }))
    }

    /// The next chunk of up to `records` records, or fewer whose bases and
    /// tag bytes reach `bases` (at least one record; counted as
    /// [`crate::write::BASES_PER_CONTAINER`] says), or None at the end: a
    /// chunk the size of a CRAM container, as samtools makes them (10,000
    /// records, or 5,000,000 bases and tag bytes), whatever the blocks.
    /// Records are copied out of the batches read.
    pub fn next_records(&mut self, records: usize, bases: usize) -> Result<Option<Chunk>> {
        let (records, bases) = (records.max(1), bases.max(1));
        let mut out = Vec::new();
        let (mut n, mut b) = (0usize, 0usize);
        loop {
            if self.carry.is_empty() {
                match self.next_whole()? {
                    Some(c) => self.carry = c.0,
                    None => break,
                }
            }
            // whole records from the front of `carry`, up to the limits
            let mut at = 0;
            while at + 4 <= self.carry.len() && n < records && b < bases {
                let len = u32::from_le_bytes(self.carry[at..at + 4].try_into().expect("4 bytes")) as usize;
                b += Self::seq_and_tags(self.carry.get(at + 4..at + 4 + len).unwrap_or(&[]));
                at += 4 + len;
                n += 1;
            }
            let at = at.min(self.carry.len());
            if out.is_empty() && at == self.carry.len() {
                out = std::mem::take(&mut self.carry);
            } else {
                out.extend_from_slice(&self.carry[..at]);
                self.carry.drain(..at);
            }
            if n >= records || b >= bases {
                break;
            }
        }
        if out.is_empty() {
            return Ok(None);
        }
        self.advance(out.len(), false);
        Ok(Some(Chunk(out)))
    }

    /// What a record counts towards a CRAM container's 5,000,000 as samtools
    /// (htslib 1.20) counts it, found from where samtools cuts containers:
    /// the bases, SEQ's length or the CIGAR's query length (M, I, S, = and
    /// X) when SEQ is `*`, plus the bytes of the tags, of a record without
    /// its length; 0 if it is short. (A CIGAR kept in a `CG` tag counts as
    /// the tag's bytes here, where htslib has moved it to the CIGAR.)
    fn seq_and_tags(r: &[u8]) -> usize {
        if r.len() < 32 {
            return 0;
        }
        let u16_at = |i: usize| u16::from_le_bytes([r[i], r[i + 1]]) as usize;
        let (l_name, n_cigar) = (r[8] as usize, u16_at(12));
        let l_seq = i32::from_le_bytes(r[16..20].try_into().expect("4 bytes")).max(0) as usize;
        let cigar = r.get(32 + l_name..32 + l_name + 4 * n_cigar).unwrap_or(&[]);
        let qlen: usize = cigar
            .as_chunks::<4>()
            .0
            .iter()
            .map(|&o| u32::from_le_bytes(o))
            .filter(|o| matches!(o & 15, 0 | 1 | 4 | 7 | 8))
            .map(|o| (o >> 4) as usize)
            .sum();
        let core = 32 + l_name + 4 * n_cigar + l_seq.div_ceil(2) + l_seq;
        l_seq.max(qlen) + r.len().saturating_sub(core)
    }

    /// Records left by [`Reader::next_records`], else the next whole chunk.
    fn take_whole(&mut self) -> Result<Option<Chunk>> {
        if !self.carry.is_empty() {
            return Ok(Some(Chunk(std::mem::take(&mut self.carry))));
        }
        self.next_whole()
    }

    fn next_whole(&mut self) -> Result<Option<Chunk>> {
        loop {
            while !self.eof && self.inflating.len() < self.in_flight {
                let Some((raw, blocks)) = self.read_batch()? else { break };
                let (tx, rx) = mpsc::sync_channel(1);
                self.pool.spawn(move || {
                    // the reader may have been dropped; then no one is waiting
                    let _ = tx.send(inflate_batch(raw, &blocks));
                });
                self.inflating.push_back(rx);
            }
            let Inflated { data: mut plain, mut scanned, raw } = match self.inflating.pop_front() {
                Some(rx) => rx.recv().map_err(|_| Error::Format("BGZF inflation stopped".into()))??,
                None if self.pending.is_empty() => return Ok(None),
                None => {
                    // all read and inflated: what is left must be whole
                    // records (unless reading stopped at a block wanted)
                    let mut rest = std::mem::take(&mut self.pending);
                    let whole = whole_records(&rest);
                    if whole != rest.len() {
                        if !self.stopped {
                            return fmt_err("BAM file ends inside a record");
                        }
                        let reached = if whole == 0 { self.next_voff } else { self.voff_at(self.handed + whole as u64) };
                        if reached < self.until {
                            // a record runs past the blocks read: read on
                            self.pending = rest;
                            self.stop = None;
                            self.stopped = false;
                            self.eof = false;
                            continue;
                        }
                        rest.truncate(whole);
                    }
                    return Ok((!rest.is_empty()).then_some(Chunk(rest)));
                }
            };
            if self.skip > 0 {
                // after a seek: the record wanted starts inside the first block
                let k = self.skip.min(plain.len());
                plain.drain(..k);
                scanned = scanned.into_iter().filter(|&(s, _)| s >= k).map(|(s, e)| (s - k, e - k)).collect();
                self.skip -= k;
            }
            if self.spare.len() < self.in_flight {
                self.spare.push(raw);
            }
            // a record may have begun in the batch before; one longer than a
            // batch grows in `pending`, so its bytes are copied about once
            // (they were copied again for every batch it spans, up to 0.3.0)
            let shift = self.pending.len();
            let mut buf = if self.pending.is_empty() {
                plain
            } else if self.pending.len() >= plain.len() {
                let mut b = std::mem::take(&mut self.pending);
                b.extend_from_slice(&plain);
                b
            } else {
                let mut b = Vec::with_capacity(self.pending.len() + plain.len());
                b.extend_from_slice(&self.pending);
                b.extend_from_slice(&plain);
                self.pending.clear();
                b
            };
            let off = whole_records_from(&buf, &scanned, shift);
            if off == 0 {
                // no record ends in this batch yet
                self.pending = buf;
                continue;
            }
            self.pending.extend_from_slice(&buf[off..]);
            buf.truncate(off);
            return Ok(Some(Chunk(buf)));
        }
    }
}

impl<R: Read + std::io::Seek> Reader<R> {
    /// How far into the file the reader has got: the compressed bytes read
    /// from its start, up to a few batches ahead of the records handed out
    /// (for progress reports).
    pub fn position(&mut self) -> Result<u64> {
        Ok(self.r.stream_position()?)
    }

    /// Moves to the record starting at virtual offset `voffset`: the next
    /// chunk starts with it. With `until`, reading stops at the block
    /// holding virtual offset `until`, once a record reaches it (records
    /// wholly in the blocks read are handed out), so a region query reads
    /// little more than its chunk of the file.
    pub fn seek_virtual(&mut self, voffset: u64, until: Option<u64>) -> Result<()> {
        self.r.seek(std::io::SeekFrom::Start(voffset >> 16))?;
        self.raw.clear();
        self.raw_addr = voffset >> 16;
        // batches still inflating are dropped with their channels
        self.inflating.clear();
        self.pending.clear();
        self.carry.clear();
        self.eof = false;
        self.stopped = false;
        self.spans.clear();
        self.stream_end = 0;
        self.skip = (voffset & 0xffff) as usize;
        self.handed = self.skip as u64;
        self.next_voff = voffset;
        self.stop = until.map(|v| ((v >> 16) + (v & 0xffff != 0) as u64).max((voffset >> 16) + 1));
        self.until = until.unwrap_or(0);
        Ok(())
    }
}

fn le_i32(b: &[u8], at: usize) -> i32 {
    i32::from_le_bytes(b[at..at + 4].try_into().expect("4 bytes"))
}

const NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

/// Parses the records of a chunk into `out`, decoding what `want` asks for.
pub fn decode_chunk(chunk: &Chunk, want: &Want, _ctx: &Context, out: &mut Records) -> Result<()> {
    let b = &chunk.0;
    let mut off = 0;
    let keep_tags = want.all_tags || !want.tags.is_empty();
    while off + 4 <= b.len() {
        let bs = u32::from_le_bytes(b[off..off + 4].try_into().expect("4 bytes")) as usize;
        let rec = b.get(off + 4..off + 4 + bs).ok_or_else(|| Error::Format("BAM record truncated".into()))?;
        off += 4 + bs;
        if rec.len() < 32 {
            return fmt_err("BAM record too short");
        }
        let r = out.push();
        let l_name = rec[8] as usize;
        let n_cigar = u16::from_le_bytes([rec[12], rec[13]]) as usize;
        let l_seq = le_i32(rec, 16).max(0) as usize;
        r.ref_id = le_i32(rec, 0);
        r.pos = le_i32(rec, 4) as i64 + 1;
        r.mapq = rec[9];
        r.flag = u16::from_le_bytes([rec[14], rec[15]]);
        r.mate_ref = le_i32(rec, 20);
        r.mate_pos = le_i32(rec, 24) as i64 + 1;
        r.tlen = le_i32(rec, 28) as i64;
        let name_at = 32;
        let cig_at = name_at + l_name;
        let seq_at = cig_at + 4 * n_cigar;
        let qual_at = seq_at + l_seq.div_ceil(2);
        let aux_at = qual_at + l_seq;
        if aux_at > rec.len() {
            return fmt_err("BAM record fields overrun the record");
        }
        if want.names {
            r.name.extend_from_slice(&rec[name_at..cig_at.saturating_sub(1).max(name_at)]);
        }
        for k in 0..n_cigar {
            r.cigar.push(u32::from_le_bytes(rec[cig_at + 4 * k..cig_at + 4 * k + 4].try_into().expect("4 bytes")));
        }
        let aux = &rec[aux_at..];
        // more than 65535 operations: the real CIGAR is in a CG:B:I tag
        let long = r.cigar.len() == 2
            && r.cigar[0] & 15 == crate::cram::cigar::S
            && r.cigar[0] >> 4 == l_seq as u32
            && r.cigar[1] & 15 == crate::cram::cigar::N;
        let mut cg: Option<(usize, usize)> = None;
        if long {
            let mut t = crate::cram::Tags::new(aux);
            let mut at = 0;
            while let Some(tag) = t.next() {
                let len = 3 + tag.value.len();
                if &tag.name == b"CG" && tag.ty == b'B' && tag.value.first() == Some(&b'I') {
                    r.cigar.clear();
                    for v in tag.value[5..].chunks_exact(4) {
                        r.cigar.push(u32::from_le_bytes(v.try_into().expect("4 bytes")));
                    }
                    cg = Some((at, len));
                }
                at += len;
            }
        }
        r.end = if r.flag & 4 == 0 && !r.cigar.is_empty() { r.pos + r.ref_len() - 1 } else { r.pos };
        if !(want.cigar || want.seq || want.tlen) {
            r.cigar.clear();
        }
        if want.seq && l_seq > 0 {
            r.seq.reserve(l_seq);
            for i in 0..l_seq {
                let byte = rec[seq_at + i / 2];
                r.seq.push(NT16[(if i % 2 == 0 { byte >> 4 } else { byte & 15 }) as usize]);
            }
        }
        if want.qual && l_seq > 0 {
            r.qual.extend_from_slice(&rec[qual_at..aux_at]);
        }
        if keep_tags {
            let mut at = 0;
            for tag in crate::cram::Tags::new(aux) {
                let len = 3 + tag.value.len();
                let skip = cg.is_some_and(|(a, _)| a == at);
                if !skip && (want.all_tags || want.tags.contains(&tag.name)) {
                    r.aux.extend_from_slice(&aux[at..at + len]);
                }
                at += len;
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Bytes that do not compress away, from a seed.
    fn noise(n: usize, seed: u64) -> Vec<u8> {
        let mut x = seed | 1;
        (0..n)
            .map(|i| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                // half noise, half runs, so blocks both deflate and store
                if i % 64 < 32 { x as u8 } else { b'A' + (i / 64 % 4) as u8 }
            })
            .collect()
    }

    /// A BAM file (BGZF at level 1) holding records of these body lengths,
    /// and the record bytes (lengths included) it should give back.
    fn bam(lens: &[usize], eof: bool) -> (Vec<u8>, Vec<u8>) {
        bam_with(lens, eof, false)
    }

    /// As [`bam`]; `aligned` starts a new block before any record that
    /// would not fit in the current one, as htslib does (records larger
    /// than a block still span blocks).
    fn bam_with(lens: &[usize], eof: bool, aligned: bool) -> (Vec<u8>, Vec<u8>) {
        let text = b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n";
        let mut plain = b"BAM\x01".to_vec();
        plain.extend_from_slice(&(text.len() as i32).to_le_bytes());
        plain.extend_from_slice(text);
        plain.extend_from_slice(&1i32.to_le_bytes());
        plain.extend_from_slice(&5i32.to_le_bytes());
        plain.extend_from_slice(b"chr1\0");
        plain.extend_from_slice(&1000i32.to_le_bytes());
        let mut recs = Vec::new();
        for (i, &n) in lens.iter().enumerate() {
            recs.extend_from_slice(&(n as u32).to_le_bytes());
            recs.extend_from_slice(&noise(n, i as u64 + 7));
        }
        let mut gz = Vec::new();
        if aligned {
            // the header in blocks of its own, then records packed whole
            crate::bgzf::compress(&plain, 1, &mut gz);
            let mut block = Vec::new();
            let mut at = 0;
            while at < recs.len() {
                let n = 4 + u32::from_le_bytes(recs[at..at + 4].try_into().unwrap()) as usize;
                if !block.is_empty() && block.len() + n > crate::bgzf::BLOCK {
                    crate::bgzf::block(&block, 1, &mut gz);
                    block.clear();
                }
                block.extend_from_slice(&recs[at..at + n]);
                while block.len() >= crate::bgzf::BLOCK {
                    crate::bgzf::block(&block[..crate::bgzf::BLOCK], 1, &mut gz);
                    block.drain(..crate::bgzf::BLOCK);
                }
                at += n;
            }
            if !block.is_empty() {
                crate::bgzf::block(&block, 1, &mut gz);
            }
        } else {
            plain.extend_from_slice(&recs);
            crate::bgzf::compress(&plain, 1, &mut gz);
        }
        if eof {
            gz.extend_from_slice(crate::bgzf::EOF);
        }
        (gz, recs)
    }

    fn read_all(gz: &[u8], batch: usize) -> Result<Vec<Vec<u8>>> {
        let mut r = Reader::new(gz)?;
        assert_eq!(r.header.refs, vec![("chr1".to_string(), 1000)]);
        r.batch = batch;
        let mut chunks = Vec::new();
        while let Some(c) = r.next_chunk()? {
            chunks.push(c.0);
        }
        Ok(chunks)
    }

    /// Small and large records (some larger than a block or a batch) come
    /// back whole and in order, whatever the batch size.
    #[test]
    fn records_across_batches() {
        let mut lens: Vec<usize> = (0..3000).map(|i| 33 + i * 37 % 900).collect();
        lens.splice(100..100, [70_000, 300_000, 40]);
        lens.push(150_000);
        let (gz, recs) = bam(&lens, true);
        for batch in [1, 100, 30_000, 200_000, BATCH] {
            let chunks = read_all(&gz, batch).expect("read");
            for c in &chunks {
                assert!(!c.is_empty());
                assert_eq!(whole_records(c), c.len(), "chunk ends inside a record (batch {batch})");
            }
            assert_eq!(chunks.concat(), recs, "batch {batch}");
        }
    }

    /// The same with blocks cut before records, as samtools writes them, so
    /// that the per-block walks are used.
    #[test]
    fn records_in_aligned_blocks() {
        let mut lens: Vec<usize> = (0..5000).map(|i| 33 + i * 53 % 700).collect();
        for (i, big) in [(300, 70_000), (301, 200), (2000, 140_000), (4000, 65_000)] {
            lens.insert(i, big);
        }
        let (gz, recs) = bam_with(&lens, true, true);
        for batch in [1, 100, 30_000, 200_000, BATCH] {
            let chunks = read_all(&gz, batch).expect("read");
            for c in &chunks {
                assert_eq!(whole_records(c), c.len(), "chunk ends inside a record (batch {batch})");
            }
            assert_eq!(chunks.concat(), recs, "batch {batch}");
        }
    }

    /// Jumping over per-block walks ends where walking record by record
    /// does, wherever the blocks start (on records or inside them), with
    /// and without bytes carried from a batch before.
    #[test]
    fn walks_agree() {
        let lens: Vec<usize> = (0..400).map(|i| 30 + i * 97 % 3000).collect();
        let mut recs = Vec::new();
        let mut starts = Vec::new();
        for (i, &n) in lens.iter().enumerate() {
            starts.push(recs.len());
            recs.extend_from_slice(&(n as u32).to_le_bytes());
            recs.extend_from_slice(&noise(n, i as u64));
        }
        let mut x = 99u64;
        let mut rand = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 11) as usize
        };
        for trial in 0..600 {
            // records from r0 to end; the first t bytes were carried over
            let r0 = starts[rand() % 40];
            let end = r0 + rand() % (recs.len() - r0 + 1);
            let t = [0, 1, 3, 4, 50, 5000][trial % 6].min(end - r0);
            let (buf, plain) = (&recs[r0..end], &recs[r0 + t..end]);
            // blocks of `plain`: some start on records, some anywhere
            let mut cuts = vec![0];
            while *cuts.last().unwrap() < plain.len() {
                let last = *cuts.last().unwrap();
                let next = if rand() % 3 == 0 {
                    starts.iter().map(|&s| s.wrapping_sub(r0 + t)).find(|&s| s > last && s < plain.len()).unwrap_or(plain.len())
                } else {
                    (last + 1 + rand() % 9000).min(plain.len())
                };
                cuts.push(next);
            }
            let scanned: Vec<(usize, usize)> = cuts
                .windows(2)
                .map(|w| (w[0], w[0] + whole_records(&plain[w[0]..w[1]])))
                .filter(|&(s, e)| e > s)
                .collect();
            assert_eq!(whole_records_from(buf, &scanned, t), whole_records(buf), "trial {trial}");
        }
    }

    /// A file without the end-of-file block still gives its records.
    #[test]
    fn no_eof_block() {
        let (gz, recs) = bam(&[50, 60, 70], false);
        assert_eq!(read_all(&gz, BATCH).expect("read").concat(), recs);
        let (gz, recs) = bam(&[], true);
        assert_eq!(read_all(&gz, BATCH).expect("read").concat(), recs);
    }

    #[test]
    fn damage_is_reported() {
        let lens: Vec<usize> = (0..2000).map(|i| 40 + i % 500).collect();
        let (gz, _) = bam(&lens, true);
        let err = |gz: &[u8]| match read_all(gz, 50_000) {
            Ok(_) => panic!("damage not noticed"),
            Err(e) => e.to_string(),
        };
        // a flipped byte inside a later block
        let mut bad = gz.clone();
        let mid = bad.len() / 2;
        bad[mid] ^= 0x55;
        let e = err(&bad);
        assert!(e.contains("inflate") || e.contains("CRC") || e.contains("BGZF"), "{e}");
        // cut inside a block
        assert!(err(&gz[..gz.len() - 1000]).contains("inside a BGZF block"));
        // cut between blocks, inside a record
        let mut at = 0;
        let mut starts = Vec::new();
        while at < gz.len() {
            starts.push(at);
            at += block_len(&gz[at..at + 18]).expect("block");
        }
        let cut = starts[starts.len() / 2];
        let mut short = gz[..cut].to_vec();
        short.extend_from_slice(crate::bgzf::EOF);
        assert!(err(&short).contains("inside a record"));
    }
}
