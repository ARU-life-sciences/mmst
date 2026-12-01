//! BAM reading. BGZF blocks are inflated on all threads and cut into
//! chunks of whole records, which [`decode_chunk`] parses (on any thread)
//! into the same [`Record`](crate::Record)s CRAM gives, decoding only what [`Want`]
//! asks for. BAM already stores tags in the layout
//! [`Record::aux`](crate::Record::aux) uses.

use crate::cram::{Context, Records, SamHeader, Want};
use crate::error::{Error, Result, fmt_err};
use rayon::prelude::*;
use std::io::Read;

/// Compressed bytes read per batch of BGZF blocks (inflated in parallel).
const BATCH: usize = 4 << 20;

/// Reads a BAM file chunk by chunk.
pub struct Reader<R: Read> {
    r: R,
    /// inflates blocks; its own pool, because the parallel walkers' workers
    /// may all be waiting on this reader (inflating on the global pool from
    /// the walker's reader thread would then never finish)
    pool: rayon::ThreadPool,
    /// decompressed bytes not yet handed out (a record may span blocks)
    pending: Vec<u8>,
    eof: bool,
    /// The SAM header (text, and the reference list BAM stores).
    pub header: SamHeader,
}

/// Whole BAM records, still in their binary form.
pub struct Chunk(pub Vec<u8>);

/// One BGZF block, still compressed, or None at the end of the input.
fn read_block<R: Read>(r: &mut R) -> Result<Option<Vec<u8>>> {
    let mut h = [0u8; 18];
    let mut got = 0;
    while got < 18 {
        match r.read(&mut h[got..])? {
            0 if got == 0 => return Ok(None),
            0 => return fmt_err("BGZF block header truncated"),
            k => got += k,
        }
    }
    if h[0] != 0x1f || h[1] != 0x8b || h[3] & 4 == 0 || &h[12..14] != b"BC" {
        return fmt_err("not BGZF (is this a BAM file?)");
    }
    let bsize = u16::from_le_bytes([h[16], h[17]]) as usize + 1;
    let mut b = vec![0u8; bsize];
    b[..18].copy_from_slice(&h);
    r.read_exact(&mut b[18..])?;
    Ok(Some(b))
}

fn inflate(block: &[u8]) -> Result<Vec<u8>> {
    let isize = u32::from_le_bytes(block[block.len() - 4..].try_into().expect("4 bytes")) as usize;
    let mut out = Vec::with_capacity(isize);
    flate2::read::GzDecoder::new(block).read_to_end(&mut out)?;
    Ok(out)
}

impl<R: Read> Reader<R> {
    /// Reads the BAM header.
    pub fn new(r: R) -> Result<Self> {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(rayon::current_num_threads())
            .thread_name(|i| format!("mmst-bgzf-{i}"))
            .build()
            .map_err(|e| Error::Format(format!("thread pool: {e}")))?;
        let mut s = Self { r, pool, pending: Vec::new(), eof: false, header: SamHeader::default() };
        s.fill(12)?;
        if s.pending.get(..4) != Some(b"BAM\x01") {
            return fmt_err("not a BAM file (no BAM magic)");
        }
        let l_text = i32::from_le_bytes(s.pending[4..8].try_into().expect("4 bytes")).max(0) as usize;
        s.fill(8 + l_text + 4)?;
        let text = String::from_utf8_lossy(&s.pending[8..8 + l_text]).trim_end_matches('\0').to_string();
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
        let mut header = SamHeader::parse(&text);
        // the binary list is authoritative (the text may lack @SQ lines)
        header.refs = refs;
        s.header = header;
        Ok(s)
    }

    /// Inflates blocks one at a time until `n` bytes are pending.
    fn fill(&mut self, n: usize) -> Result<()> {
        while self.pending.len() < n {
            match read_block(&mut self.r)? {
                Some(b) => self.pending.extend_from_slice(&inflate(&b)?),
                None => return fmt_err("BAM header truncated"),
            }
        }
        Ok(())
    }

    /// The next chunk of whole records, or None at the end. Blocks are
    /// inflated in parallel on the reader's own thread pool.
    pub fn next_chunk(&mut self) -> Result<Option<Chunk>> {
        loop {
            if !self.eof {
                let mut blocks = Vec::new();
                let mut size = 0;
                while size < BATCH {
                    match read_block(&mut self.r)? {
                        Some(b) => {
                            size += b.len();
                            blocks.push(b);
                        }
                        None => {
                            self.eof = true;
                            break;
                        }
                    }
                }
                let plain: Vec<Vec<u8>> =
                    self.pool.install(|| blocks.par_iter().map(|b| inflate(b)).collect::<Result<_>>())?;
                for p in plain {
                    self.pending.extend_from_slice(&p);
                }
            }
            // cut after the last whole record
            let mut off = 0;
            while off + 4 <= self.pending.len() {
                let bs = u32::from_le_bytes(self.pending[off..off + 4].try_into().expect("4 bytes")) as usize;
                if off + 4 + bs > self.pending.len() {
                    break;
                }
                off += 4 + bs;
            }
            if off > 0 {
                let rest = self.pending.split_off(off);
                return Ok(Some(Chunk(std::mem::replace(&mut self.pending, rest))));
            }
            if self.eof {
                if self.pending.is_empty() {
                    return Ok(None);
                }
                return fmt_err("BAM file ends inside a record");
            }
        }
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
