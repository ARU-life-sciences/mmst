//! htslib's binning index: BAI and CSI for BAM, and TBI (or CSI) for
//! BGZF-compressed text ([`crate::tabix`]), built, written, read and
//! queried as htslib 1.20 does.
//!
//! The index splits each reference into bins of a binary-octal tree:
//! level 0 is the whole reference, and each level below splits a bin into 8,
//! down to bins of `2^min_shift` bases (16 kb for BAI, which has 5 levels
//! below the top and so covers 512 Mb). A record goes into the smallest bin
//! that holds it whole. Each bin lists chunks: ranges of virtual offsets
//! (the compressed block's file offset `<< 16`, plus the offset in the
//! inflated block) where its records lie. BAI and TBI also keep a linear
//! index, the first offset of a record overlapping each 16 kb window; CSI
//! keeps that offset per bin instead, so CSI can use other `min_shift`s and
//! more levels, for longer references. A pseudo-bin past the last real bin
//! holds each reference's offsets and mapped and unmapped counts.
//!
//! [`Builder`] makes an index from records given in file order, as
//! `samtools index`, tabix and htslib's on-the-fly indexing do
//! (`hts_idx_push` and `hts_idx_finish`), so that [`Index::write`] writes
//! the same file: byte for byte for BAI, and the same content once inflated
//! for CSI and TBI (htslib's deflate differs). The bins are written in the
//! order of htslib's hash table, which this module reproduces.
//!
//! [`Index::query`] gives the chunks htslib's iterator reads for a region,
//! [`parse_region`] parses regions as samtools and tabix do, and [`locate`]
//! finds a file's index as htslib does. [`build_bam`] indexes a BAM file and
//! [`bam_region`] reads the records of a region from one.
//!
//! ```no_run
//! use mmst::hts_index::{self, Index};
//!
//! let idx = hts_index::build_bam("aln.bam", 0)?; // 0: BAI; 14: CSI with min_shift 14
//! idx.write("aln.bam.bai")?;
//! let idx = Index::read("aln.bam.bai")?;
//! let chunks = idx.query(0, 99_999, 200_000).unwrap_or_default();
//! println!("{} chunks to read", chunks.len());
//! # Ok::<(), mmst::Error>(())
//! ```

use crate::error::{Error, Result, fmt_err};
use std::collections::HashMap;
use std::path::{Path, PathBuf};

/// Which kind of index file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    /// BAM index (`.bai`): min_shift 14, 5 levels, a linear index; written uncompressed.
    Bai,
    /// Coordinate-sorted index (`.csi`): any min_shift and depth, offsets per bin; BGZF.
    Csi,
    /// Tabix index (`.tbi`): as BAI, with tabix's configuration and sequence names; BGZF.
    Tbi,
}

impl Format {
    /// The file extension htslib gives this kind of index: `bai`, `csi` or `tbi`.
    pub fn extension(self) -> &'static str {
        match self {
            Format::Bai => "bai",
            Format::Csi => "csi",
            Format::Tbi => "tbi",
        }
    }
}

/// BAI's and TBI's smallest bin: 2^14 = 16384 bases.
pub const BAI_MIN_SHIFT: u32 = 14;
/// BAI's and TBI's levels below the top bin.
pub const BAI_DEPTH: u32 = 5;

/// htslib's distance (in compressed bytes) under which a bin's chunks are
/// merged into its parent's when the index is finished.
const MIN_MARKER_DIST: u64 = 0x10000;

/// The first bin of `level` (0 is the top bin).
pub fn bin_first(level: u32) -> u32 {
    (((1u64 << (3 * level)) - 1) / 7) as u32
}

/// The bin a bin (other than 0) lies in.
pub fn bin_parent(bin: u32) -> u32 {
    bin.wrapping_sub(1) >> 3
}

/// The level of a bin (0 for the top bin).
pub fn bin_level(bin: u32) -> u32 {
    let (mut l, mut b) = (0, bin);
    while b != 0 {
        l += 1;
        b = bin_parent(b);
    }
    l
}

/// The first window of the linear index (2^min_shift bases) a bin covers.
pub fn bin_bot(bin: u32, depth: u32) -> u64 {
    let l = bin_level(bin);
    ((bin - bin_first(l)) as u64) << (3 * (depth - l.min(depth)))
}

/// The number of real bins of an index with `depth` levels below the top.
pub fn n_bins(depth: u32) -> u32 {
    (((1u64 << (3 * depth + 3)) - 1) / 7) as u32
}

/// The pseudo-bin holding each reference's offsets and counts (37450 for BAI).
pub fn meta_bin(depth: u32) -> u32 {
    n_bins(depth) + 1
}

/// The smallest bin holding `beg..end` (0-based, end exclusive), as
/// htslib's `hts_reg2bin`.
pub fn reg2bin(beg: i64, end: i64, min_shift: u32, depth: u32) -> u32 {
    let end = end - 1;
    let mut s = min_shift;
    let mut t = ((1i64 << (3 * depth)) - 1) / 7;
    let mut l = depth;
    while l > 0 {
        if beg >> s == end >> s {
            return (t + (beg >> s)) as u32;
        }
        l -= 1;
        s += 3;
        t -= 1i64 << (3 * l);
    }
    0
}

/// Every bin that may hold records overlapping `beg..end` (0-based, end
/// exclusive), top level first, as htslib's `reg2bins`.
pub fn reg2bins(beg: i64, end: i64, min_shift: u32, depth: u32) -> Vec<u32> {
    let mut v = Vec::new();
    let mut s = min_shift + 3 * depth;
    let end = end.min(1i64 << s);
    if beg >= end {
        return v;
    }
    let (beg, end) = (beg.max(0), end - 1);
    let mut t = 0i64;
    for l in 0..=depth {
        for b in t + (beg >> s)..=t + (end >> s) {
            v.push(b as u32);
        }
        t += 1i64 << (3 * l);
        s = s.wrapping_sub(3);
    }
    v
}

/// The depth htslib gives a CSI index for references up to `max_len` bases
/// (`sam_index` and `sam_idx_init`): enough levels to cover `max_len + 256`.
pub fn csi_depth(min_shift: u32, max_len: i64) -> u32 {
    let max_len = max_len + 256;
    let (mut n, mut s) = (0, 1i64 << min_shift.min(62));
    while max_len > s {
        n += 1;
        s <<= 3;
    }
    n
}

/// An error htslib reports while indexing or reading an index: the message
/// alone (as an invalid-data I/O error, so it prints without a prefix).
fn index_err(msg: String) -> Error {
    Error::Io(std::io::Error::new(std::io::ErrorKind::InvalidData, msg))
}

// ---------------------------------------------------------------------------
// khash

const EMPTY: u8 = 2;
const DELETED: u8 = 1;

/// htslib's khash for `u32` keys (its integer hash is the key itself): the
/// same buckets, probing, resizing and deletion marks, so iterating gives
/// the order htslib writes bins in.
#[derive(Clone, Debug)]
struct KHash<V> {
    n_buckets: u32,
    size: u32,
    n_occupied: u32,
    upper_bound: u32,
    /// per bucket: EMPTY, DELETED or 0 (holds a key)
    flags: Vec<u8>,
    keys: Vec<u32>,
    vals: Vec<V>,
}

impl<V: Default> KHash<V> {
    fn new() -> Self {
        KHash { n_buckets: 0, size: 0, n_occupied: 0, upper_bound: 0, flags: Vec::new(), keys: Vec::new(), vals: Vec::new() }
    }

    fn bound(n: u32) -> u32 {
        (n as f64 * 0.77 + 0.5) as u32
    }

    fn resize(&mut self, want: u32) {
        let mut new_n = want.max(1).next_power_of_two();
        if new_n < 4 {
            new_n = 4;
        }
        if self.size >= Self::bound(new_n) {
            return; // the requested size is too small
        }
        let mut new_flags = vec![EMPTY; new_n as usize];
        if self.n_buckets < new_n {
            self.keys.resize(new_n as usize, 0);
            self.vals.resize_with(new_n as usize, V::default);
        }
        let mask = new_n - 1;
        for j in 0..self.n_buckets as usize {
            if self.flags[j] != 0 {
                continue;
            }
            let mut key = self.keys[j];
            let mut val = std::mem::take(&mut self.vals[j]);
            self.flags[j] |= DELETED;
            loop {
                // kick-out: place the key, moving any key still waiting
                // for its new place out of the way
                let mut i = key & mask;
                let mut step = 0;
                while new_flags[i as usize] & EMPTY == 0 {
                    step += 1;
                    i = (i + step) & mask;
                }
                new_flags[i as usize] &= !EMPTY;
                let i = i as usize;
                if i < self.n_buckets as usize && self.flags[i] == 0 {
                    std::mem::swap(&mut self.keys[i], &mut key);
                    std::mem::swap(&mut self.vals[i], &mut val);
                    self.flags[i] |= DELETED;
                } else {
                    self.keys[i] = key;
                    self.vals[i] = val;
                    break;
                }
            }
        }
        if self.n_buckets > new_n {
            self.keys.truncate(new_n as usize);
            self.vals.truncate(new_n as usize);
        }
        self.flags = new_flags;
        self.n_buckets = new_n;
        self.n_occupied = self.size;
        self.upper_bound = Self::bound(new_n);
    }

    /// The bucket of `key`, adding it (with a default value) if absent.
    fn put(&mut self, key: u32) -> usize {
        if self.n_occupied >= self.upper_bound {
            if self.n_buckets > self.size << 1 {
                self.resize(self.n_buckets - 1); // clear deleted buckets
            } else {
                self.resize(self.n_buckets + 1); // grow
            }
        }
        let nb = self.n_buckets;
        let mask = nb - 1;
        let mut i = key & mask;
        let mut x = nb;
        let mut site = nb;
        if self.flags[i as usize] & EMPTY != 0 {
            x = i;
        } else {
            let last = i;
            let mut step = 0;
            while self.flags[i as usize] & EMPTY == 0 && (self.flags[i as usize] & DELETED != 0 || self.keys[i as usize] != key) {
                if self.flags[i as usize] & DELETED != 0 {
                    site = i;
                }
                step += 1;
                i = (i + step) & mask;
                if i == last {
                    x = site;
                    break;
                }
            }
            if x == nb {
                x = if self.flags[i as usize] & EMPTY != 0 && site != nb { site } else { i };
            }
        }
        let xi = x as usize;
        if self.flags[xi] & EMPTY != 0 {
            self.keys[xi] = key;
            self.vals[xi] = V::default();
            self.flags[xi] = 0;
            self.size += 1;
            self.n_occupied += 1;
        } else if self.flags[xi] & DELETED != 0 {
            self.keys[xi] = key;
            self.vals[xi] = V::default();
            self.flags[xi] = 0;
            self.size += 1;
        }
        xi
    }

    fn get(&self, key: u32) -> Option<usize> {
        if self.n_buckets == 0 {
            return None;
        }
        let mask = self.n_buckets - 1;
        let mut i = key & mask;
        let last = i;
        let mut step = 0;
        while self.flags[i as usize] & EMPTY == 0 && (self.flags[i as usize] & DELETED != 0 || self.keys[i as usize] != key) {
            step += 1;
            i = (i + step) & mask;
            if i == last {
                return None;
            }
        }
        (self.flags[i as usize] == 0).then_some(i as usize)
    }

    fn del(&mut self, x: usize) {
        if self.flags[x] == 0 {
            self.flags[x] |= DELETED;
            self.size -= 1;
        }
    }

    fn exists(&self, x: usize) -> bool {
        self.flags[x] == 0
    }
}

// ---------------------------------------------------------------------------
// building

/// A bin's chunks while building.
#[derive(Clone, Debug, Default)]
struct Bins {
    loff: u64,
    list: Vec<(u64, u64)>,
}

/// htslib's `hts_idx_t.z`: the state between pushes.
#[derive(Clone, Debug)]
struct State {
    last_bin: u32,
    save_bin: u32,
    last_coor: i64,
    last_tid: i32,
    save_tid: i32,
    last_off: u64,
    save_off: u64,
    off_beg: u64,
    off_end: u64,
    n_mapped: u64,
    n_unmapped: u64,
}

/// Builds an index from records pushed in file order, as htslib's
/// `hts_idx_push` and `hts_idx_finish` do, so the finished [`Index`] is
/// the one `samtools index` (or tabix) makes of the same file.
///
/// Give it, for every record in the order of the file:
/// - `tid`: the reference index (-1 for a record without a reference);
/// - `beg`, `end`: the record's span, 0-based, end exclusive (for BAM,
///   htslib's `bam_endpos`: POS plus the reference length of the CIGAR, at
///   least 1; unmapped records span 1 base);
/// - `end_offset`: the virtual offset just past the record, as a reader
///   sees it: `block_address << 16 | offset_in_block` when it ends inside a
///   block, and `next_block_address << 16` when it ends exactly at the end
///   of a block (also the last record before the end-of-file block);
/// - `mapped`: false for unmapped records (BAM flag 0x4); tabix passes true.
///
/// The first record starts at the `offset0` given to the constructor (the
/// virtual offset just past the header). Each record starts where the
/// previous one ended.
///
/// **From a writer** (`view -o x.bam --write-index`): after writing each
/// record call [`push`](Builder::push) with the writer's virtual offset
/// after it (`block_address << 16 | bytes_in_current_block`). When the
/// writer then closes a block before the next record (because the record
/// does not fit), call [`amend_last`](Builder::amend_last) with the new
/// block's virtual offset (`new_block_address << 16`) before pushing that
/// record, as htslib's `bam_write_idx1` does; the result is then what a
/// reader of the finished file sees. A block that is full after a record
/// counts as closed. Finish with [`finish`](Builder::finish) given the
/// virtual offset after the last record: the end-of-file block's address
/// `<< 16`.
///
/// ```
/// use mmst::hts_index::Builder;
///
/// // two references; the header ends at virtual offset 0x1000 << 16
/// let mut b = Builder::bai(2, 0x1000 << 16);
/// b.push(0, 100, 250, (0x1000 << 16) | 60, true)?;
/// b.push(0, 180, 330, (0x1000 << 16) | 120, true)?;
/// b.push(1, 5, 6, (0x1000 << 16) | 180, false)?;
/// let idx = b.finish(0x2000 << 16)?;
/// assert_eq!(idx.mapped_unmapped(0), Some((2, 0)));
/// assert_eq!(idx.mapped_unmapped(1), Some((0, 1)));
/// # Ok::<(), mmst::Error>(())
/// ```
#[derive(Clone, Debug)]
pub struct Builder {
    format: Format,
    min_shift: u32,
    depth: u32,
    n_bins: u32,
    bidx: Vec<Option<KHash<Bins>>>,
    lidx: Vec<Vec<u64>>,
    n_no_coor: u64,
    z: State,
    finished: bool,
    meta: Vec<u8>,
}

impl Builder {
    /// A builder for `format` (CSI: with `min_shift` and `depth`; BAI and
    /// TBI always use 14 and 5), for `n_refs` references (more are added
    /// as records name them), whose first record starts at `offset0`.
    pub fn new(format: Format, n_refs: usize, offset0: u64, min_shift: u32, depth: u32) -> Self {
        let (min_shift, depth) = match format {
            Format::Csi => (min_shift, depth),
            _ => (BAI_MIN_SHIFT, BAI_DEPTH),
        };
        Builder {
            format,
            min_shift,
            depth,
            n_bins: n_bins(depth),
            bidx: vec![None; n_refs],
            lidx: vec![Vec::new(); n_refs],
            n_no_coor: 0,
            z: State {
                last_bin: u32::MAX,
                save_bin: u32::MAX,
                last_coor: 0xffff_ffff,
                last_tid: -1,
                save_tid: -1,
                last_off: offset0,
                save_off: offset0,
                off_beg: offset0,
                off_end: offset0,
                n_mapped: 0,
                n_unmapped: 0,
            },
            finished: false,
            meta: Vec::new(),
        }
    }

    /// A BAI builder (as `samtools index`).
    pub fn bai(n_refs: usize, offset0: u64) -> Self {
        Self::new(Format::Bai, n_refs, offset0, BAI_MIN_SHIFT, BAI_DEPTH)
    }

    /// A CSI builder for references of at most `max_len` bases, with the
    /// depth htslib picks for them ([`csi_depth`]); `samtools index -c` and
    /// `--write-index` use `min_shift` 14.
    pub fn csi(n_refs: usize, offset0: u64, min_shift: u32, max_len: i64) -> Self {
        Self::new(Format::Csi, n_refs, offset0, min_shift, csi_depth(min_shift, max_len))
    }

    /// The index's meta data: tabix's configuration and sequence names (see
    /// [`crate::tabix`]); BAM indexes have none.
    pub fn set_meta(&mut self, meta: Vec<u8>) {
        self.meta = meta;
    }

    /// The format being built.
    pub fn format(&self) -> Format {
        self.format
    }

    fn check_range(&self, tid: i32, beg: i64, end: i64) -> Result<()> {
        let maxpos = 1i64 << (self.min_shift + 3 * self.depth);
        if tid < 0 || (beg <= maxpos && end <= maxpos) {
            return Ok(());
        }
        Err(index_err(match self.format {
            Format::Csi => format!(
                "Region {beg}..{end} cannot be stored in a csi index with these parameters. Please use a larger min_shift or depth"
            ),
            f => format!("Region {beg}..{end} cannot be stored in a {} index. Try using a csi index", f.extension()),
        }))
    }

    fn insert_to_b(&mut self, tid: i32, bin: u32, beg: u64, end: u64) {
        let h = self.bidx[tid as usize].get_or_insert_with(KHash::new);
        let k = h.put(bin);
        h.vals[k].list.push((beg, end));
    }

    /// Adds the next record (see [`Builder`] for the arguments). Errors, as
    /// htslib's: records out of order (`Unsorted positions on sequence
    /// #1: 2001 followed by 1001`), a reference whose records are not all
    /// together, records with a reference after records without, an end
    /// before the start, and positions beyond what the index can hold
    /// (BAI and TBI: 2^29).
    pub fn push(&mut self, tid: i32, beg: i64, end: i64, end_offset: u64, mapped: bool) -> Result<()> {
        let (mut beg, mut end) = if tid < 0 { (-1, 0) } else { (beg, end) };
        self.check_range(tid, beg, end)?;
        if tid >= 0 && tid as usize >= self.bidx.len() {
            self.bidx.resize(tid as usize + 1, None);
            self.lidx.resize(tid as usize + 1, Vec::new());
        }
        if self.finished {
            return Ok(());
        }
        let z = &mut self.z;
        if z.last_tid != tid || (z.last_tid >= 0 && tid < 0) {
            // a new reference
            if tid >= 0 && self.n_no_coor > 0 {
                return Err(index_err(format!(
                    "NO_COOR reads not in a single block at the end {tid} {}",
                    z.last_tid
                )));
            }
            if tid >= 0 && self.bidx[tid as usize].is_some() {
                return Err(index_err("Chromosome blocks not continuous".into()));
            }
            z.last_tid = tid;
            z.last_bin = u32::MAX;
        } else if tid >= 0 && z.last_coor > beg {
            return Err(index_err(format!(
                "Unsorted positions on sequence #{}: {} followed by {}",
                tid + 1,
                z.last_coor + 1,
                beg + 1
            )));
        }
        if end < beg {
            return Err(index_err(format!("Invalid record on sequence #{}: end {end} < begin {}", tid + 1, beg + 1)));
        }
        let last_off = self.z.last_off;
        if tid >= 0 {
            if self.bidx[tid as usize].is_none() {
                self.bidx[tid as usize] = Some(KHash::new());
            }
            // [-1, 0) (VCF POS 0) goes into the first bin
            beg = beg.max(0);
            if end <= 0 {
                end = 1;
            }
            let l = &mut self.lidx[tid as usize];
            let (b, e) = ((beg >> self.min_shift) as usize, ((end - 1) >> self.min_shift) as usize);
            if l.len() < e + 1 {
                l.resize(e + 1, u64::MAX);
            }
            for x in &mut l[b..=e] {
                if *x == u64::MAX {
                    *x = last_off;
                }
            }
        } else {
            self.n_no_coor += 1;
        }
        let bin = reg2bin(beg, end, self.min_shift, self.depth);
        if self.z.last_bin != bin {
            // the end of a run of records in one bin
            if self.z.save_bin != u32::MAX {
                let (t, b, s) = (self.z.save_tid, self.z.save_bin, self.z.save_off);
                self.insert_to_b(t, b, s, last_off);
            }
            if self.z.last_bin == u32::MAX && self.z.save_bin != u32::MAX {
                // a new reference: close the last one's pseudo-bin
                self.z.off_end = last_off;
                let (t, m) = (self.z.save_tid, self.n_bins + 1);
                let (ob, oe, nm, nu) = (self.z.off_beg, self.z.off_end, self.z.n_mapped, self.z.n_unmapped);
                self.insert_to_b(t, m, ob, oe);
                self.insert_to_b(t, m, nm, nu);
                self.z.n_mapped = 0;
                self.z.n_unmapped = 0;
                self.z.off_beg = self.z.off_end;
            }
            self.z.save_off = last_off;
            self.z.save_bin = bin;
            self.z.last_bin = bin;
            self.z.save_tid = tid;
        }
        if mapped {
            self.z.n_mapped += 1;
        } else {
            self.z.n_unmapped += 1;
        }
        self.z.last_off = end_offset;
        self.z.last_coor = beg;
        Ok(())
    }

    /// Changes where the next record starts (htslib's `hts_idx_amend_last`),
    /// for writers that close a block before a record: see [`Builder`].
    pub fn amend_last(&mut self, offset: u64) {
        self.z.last_off = offset;
    }

    /// Finishes the index: `final_offset` is the virtual offset after the
    /// last record (the end-of-file block's address `<< 16`).
    pub fn finish(mut self, final_offset: u64) -> Result<Index> {
        if self.z.save_tid >= 0 {
            let (t, b, s) = (self.z.save_tid, self.z.save_bin, self.z.save_off);
            self.insert_to_b(t, b, s, final_offset);
            let (m, ob, nm, nu) = (self.n_bins + 1, self.z.off_beg, self.z.n_mapped, self.z.n_unmapped);
            self.insert_to_b(t, m, ob, final_offset);
            self.insert_to_b(t, m, nm, nu);
        }
        for i in 0..self.bidx.len() {
            self.update_loff(i);
            self.compress_binning(i)?;
        }
        self.finished = true;
        let mut refs = Vec::with_capacity(self.bidx.len());
        for (h, linear) in self.bidx.into_iter().zip(self.lidx) {
            let mut r = RefIndex { present: h.is_some(), ..Default::default() };
            if let Some(mut h) = h {
                for k in 0..h.n_buckets as usize {
                    if h.exists(k) {
                        let b = std::mem::take(&mut h.vals[k]);
                        r.lookup.insert(h.keys[k], r.bins.len());
                        r.bins.push(Bin { bin: h.keys[k], loff: b.loff, chunks: b.list });
                    }
                }
            }
            // CSI keeps no linear index
            if self.format != Format::Csi {
                r.linear = linear;
            }
            refs.push(r);
        }
        Ok(Index {
            format: self.format,
            min_shift: self.min_shift,
            depth: self.depth,
            meta: self.meta,
            refs,
            n_no_coor: self.n_no_coor,
        })
    }

    /// Fills the linear index's gaps from the right, then sets each bin's
    /// smallest offset from it (htslib's `update_loff`).
    fn update_loff(&mut self, i: usize) {
        let l = &mut self.lidx[i];
        for j in (0..l.len().saturating_sub(1)).rev() {
            if l[j] == u64::MAX {
                l[j] = l[j + 1];
            }
        }
        let Some(h) = self.bidx[i].as_mut() else { return };
        for k in 0..h.n_buckets as usize {
            if !h.exists(k) {
                continue;
            }
            h.vals[k].loff = if h.keys[k] < self.n_bins {
                let bot = bin_bot(h.keys[k], self.depth);
                if (bot as usize) < l.len() { l[bot as usize] } else { 0 }
            } else {
                0
            };
        }
    }

    /// Merges bins whose chunks span less than 64 kb of compressed data
    /// into their parents, then merges chunks that start in the block
    /// another ends in (htslib's `compress_binning`).
    fn compress_binning(&mut self, i: usize) -> Result<()> {
        let n_bins = self.n_bins;
        let Some(h) = self.bidx[i].as_mut() else { return Ok(()) };
        for l in (1..=self.depth).rev() {
            let start = bin_first(l);
            for k in 0..h.n_buckets as usize {
                if !h.exists(k) || h.keys[k] >= n_bins || h.keys[k] < start {
                    continue;
                }
                let p = &mut h.vals[k];
                if l < self.depth && p.list.len() > 1 {
                    p.list.sort_unstable_by_key(|c| c.0);
                }
                let (first, last) = (p.list[0].0 >> 16, p.list[p.list.len() - 1].1 >> 16);
                if last.wrapping_sub(first) < MIN_MARKER_DIST {
                    let Some(kp) = h.get(bin_parent(h.keys[k])) else { continue };
                    let moved = std::mem::take(&mut h.vals[k].list);
                    if h.vals[kp].list.len() + moved.len() > i32::MAX as usize {
                        return Err(index_err("too many chunks in a bin for the index format".into()));
                    }
                    h.vals[kp].list.extend_from_slice(&moved);
                    h.del(k);
                }
            }
        }
        if let Some(k) = h.get(0) {
            h.vals[k].list.sort_unstable_by_key(|c| c.0);
        }
        for k in 0..h.n_buckets as usize {
            if !h.exists(k) || h.keys[k] >= n_bins {
                continue;
            }
            let p = &mut h.vals[k].list;
            let mut m = 0;
            for l in 1..p.len() {
                if p[m].1 >> 16 >= p[l].0 >> 16 {
                    if p[m].1 < p[l].1 {
                        p[m].1 = p[l].1;
                    }
                } else {
                    m += 1;
                    p[m] = p[l];
                }
            }
            p.truncate(m + 1);
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// the index

/// One bin of an index: its number, its smallest record offset (CSI; for
/// BAI and TBI read from the linear index), and its chunks: ranges of
/// virtual offsets `(begin, end)` holding its records.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Bin {
    /// Bin number (the pseudo-bin is [`meta_bin`]).
    pub bin: u32,
    /// The smallest virtual offset of a record in the bin's range.
    pub loff: u64,
    /// `(begin, end)` virtual offsets.
    pub chunks: Vec<(u64, u64)>,
}

/// The index of one reference.
#[derive(Clone, Debug, Default)]
pub struct RefIndex {
    /// False for a reference with no records in a built index (htslib then
    /// keeps no bins for it; VCF tabix indexes leave such references out).
    pub present: bool,
    /// Bins in the file's order (htslib's hash-table order).
    pub bins: Vec<Bin>,
    /// The linear index (BAI and TBI): for each 2^14-base window, the
    /// virtual offset of the first record overlapping it.
    pub linear: Vec<u64>,
    lookup: HashMap<u32, usize>,
}

impl RefIndex {
    /// The bin numbered `bin`.
    pub fn bin(&self, bin: u32) -> Option<&Bin> {
        self.lookup.get(&bin).map(|&i| &self.bins[i])
    }
}

/// A BAI, CSI or TBI index.
#[derive(Clone, Debug)]
pub struct Index {
    /// Which kind.
    pub format: Format,
    /// Bits of the smallest bin (14 for BAI and TBI).
    pub min_shift: u32,
    /// Levels below the top bin (5 for BAI and TBI).
    pub depth: u32,
    /// Meta data: for TBI, tabix's configuration and sequence names (as
    /// stored after the reference count); for CSI, the meta block (tabix's,
    /// or empty for BAM).
    pub meta: Vec<u8>,
    /// Per reference.
    pub refs: Vec<RefIndex>,
    /// Records without a reference (unplaced unmapped reads).
    pub n_no_coor: u64,
}

fn le32(b: &[u8], at: usize) -> Result<u32> {
    b.get(at..at + 4)
        .map(|x| u32::from_le_bytes(x.try_into().expect("4 bytes")))
        .ok_or_else(|| Error::Format("index file truncated".into()))
}

fn le64(b: &[u8], at: usize) -> Result<u64> {
    b.get(at..at + 8)
        .map(|x| u64::from_le_bytes(x.try_into().expect("8 bytes")))
        .ok_or_else(|| Error::Format("index file truncated".into()))
}

impl Index {
    /// The index as htslib writes it, uncompressed (CSI and TBI files are
    /// this, BGZF-compressed).
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut o = Vec::new();
        let put32 = |o: &mut Vec<u8>, x: u32| o.extend_from_slice(&x.to_le_bytes());
        let put64 = |o: &mut Vec<u8>, x: u64| o.extend_from_slice(&x.to_le_bytes());
        match self.format {
            Format::Csi => {
                o.extend_from_slice(b"CSI\x01");
                put32(&mut o, self.min_shift);
                put32(&mut o, self.depth);
                put32(&mut o, self.meta.len() as u32);
                o.extend_from_slice(&self.meta);
            }
            Format::Tbi => o.extend_from_slice(b"TBI\x01"),
            Format::Bai => o.extend_from_slice(b"BAI\x01"),
        }
        // VCF tabix indexes list only references with records
        let vcf = self.meta.len() >= 4 && u32::from_le_bytes(self.meta[..4].try_into().expect("4 bytes")) == 2;
        let nids = if vcf { self.refs.iter().filter(|r| r.present).count() } else { self.refs.len() };
        put32(&mut o, nids as u32);
        if self.format == Format::Tbi {
            o.extend_from_slice(&self.meta);
        }
        for r in &self.refs {
            if nids == self.refs.len() || r.present {
                put32(&mut o, r.bins.len() as u32);
            }
            for b in &r.bins {
                put32(&mut o, b.bin);
                if self.format == Format::Csi {
                    put64(&mut o, b.loff);
                }
                put32(&mut o, b.chunks.len() as u32);
                for &(u, v) in &b.chunks {
                    put64(&mut o, u);
                    put64(&mut o, v);
                }
            }
            if self.format != Format::Csi {
                put32(&mut o, r.linear.len() as u32);
                for &x in &r.linear {
                    put64(&mut o, x);
                }
            }
        }
        put64(&mut o, self.n_no_coor);
        o
    }

    /// Writes the index: BAI uncompressed, CSI and TBI BGZF-compressed, as
    /// htslib does.
    pub fn write(&self, path: impl AsRef<Path>) -> Result<()> {
        let raw = self.to_bytes();
        let out = if self.format == Format::Bai {
            raw
        } else {
            let mut gz = Vec::with_capacity(raw.len() / 3 + 64);
            crate::bgzf::compress(&raw, 6, &mut gz);
            gz.extend_from_slice(crate::bgzf::EOF);
            gz
        };
        std::fs::write(path, out)?;
        Ok(())
    }

    /// Reads a `.bai`, `.csi` or `.tbi` file (compressed or not).
    pub fn read(path: impl AsRef<Path>) -> Result<Self> {
        let data = std::fs::read(path)?;
        if data.len() >= 2 && data[0] == 0x1f && data[1] == 0x8b {
            let mut plain = Vec::new();
            use std::io::Read;
            flate2::read::MultiGzDecoder::new(&data[..])
                .read_to_end(&mut plain)
                .map_err(|e| Error::Format(format!("index does not inflate: {e}")))?;
            Self::from_bytes(&plain)
        } else {
            Self::from_bytes(&data)
        }
    }

    /// Parses an index from its uncompressed bytes (htslib's `idx_read`).
    pub fn from_bytes(b: &[u8]) -> Result<Self> {
        let magic = b.get(..4).ok_or_else(|| Error::Format("index file truncated".into()))?;
        let mut at;
        let (format, min_shift, depth, meta, n) = match magic {
            b"CSI\x01" => {
                let (ms, d, lm) = (le32(b, 4)?, le32(b, 8)?, le32(b, 12)? as usize);
                at = 16;
                let meta = b.get(at..at + lm).ok_or_else(|| Error::Format("index file truncated".into()))?.to_vec();
                at += lm;
                let n = le32(b, at)?;
                at += 4;
                if ms > 62 || d > 10 {
                    return fmt_err(format!("CSI index with min_shift {ms} and depth {d}"));
                }
                (Format::Csi, ms, d, meta, n)
            }
            b"TBI\x01" => {
                let n = le32(b, 4)?;
                let l_nm = le32(b, 4 + 28)? as usize;
                let meta = b.get(8..8 + 28 + l_nm).ok_or_else(|| Error::Format("index file truncated".into()))?.to_vec();
                at = 8 + 28 + l_nm;
                (Format::Tbi, BAI_MIN_SHIFT, BAI_DEPTH, meta, n)
            }
            b"BAI\x01" => {
                let n = le32(b, 4)?;
                at = 8;
                (Format::Bai, BAI_MIN_SHIFT, BAI_DEPTH, Vec::new(), n)
            }
            _ => return fmt_err("not a BAI, CSI or TBI index (bad magic)"),
        };
        if n > i32::MAX as u32 {
            return fmt_err("index lists too many references");
        }
        let mut refs = Vec::with_capacity((n as usize).min(1 << 20));
        for _ in 0..n {
            let mut r = RefIndex { present: true, ..Default::default() };
            let n_bin = le32(b, at)? as i32;
            at += 4;
            if n_bin < 0 {
                return fmt_err("index has a negative bin count");
            }
            for _ in 0..n_bin {
                let bin = le32(b, at)?;
                at += 4;
                let loff = if format == Format::Csi {
                    at += 8;
                    le64(b, at - 8)?
                } else {
                    0
                };
                let n_chunk = le32(b, at)? as i32;
                at += 4;
                if n_chunk < 0 || b.len() < at + 16 * n_chunk as usize {
                    return fmt_err("index file truncated");
                }
                let chunks = (0..n_chunk as usize)
                    .map(|j| Ok((le64(b, at + 16 * j)?, le64(b, at + 16 * j + 8)?)))
                    .collect::<Result<Vec<_>>>()?;
                at += 16 * n_chunk as usize;
                if r.lookup.insert(bin, r.bins.len()).is_some() {
                    return fmt_err(format!("index lists bin {bin} twice"));
                }
                r.bins.push(Bin { bin, loff, chunks });
            }
            if format != Format::Csi {
                let n_intv = le32(b, at)? as i32;
                at += 4;
                if n_intv < 0 || b.len() < at + 8 * n_intv as usize {
                    return fmt_err("index file truncated");
                }
                r.linear = (0..n_intv as usize).map(|j| le64(b, at + 8 * j)).collect::<Result<_>>()?;
                at += 8 * n_intv as usize;
                // older samtools and tabix left 0 for windows with no records
                let l = &mut r.linear;
                let k = l.iter().position(|&x| x != 0).unwrap_or(l.len());
                for j in (k + 1..l.len()).rev() {
                    if l[j - 1] == 0 {
                        l[j - 1] = l[j];
                    }
                }
                for j in (0..l.len().saturating_sub(1)).rev() {
                    if l[j] == u64::MAX {
                        l[j] = l[j + 1];
                    }
                }
                let nb = n_bins(depth);
                for bn in &mut r.bins {
                    bn.loff = if bn.bin < nb {
                        let bot = bin_bot(bn.bin, depth) as usize;
                        if bot < l.len() { l[bot] } else { 0 }
                    } else {
                        0
                    };
                }
            }
            refs.push(r);
        }
        // absent in some old files
        let n_no_coor = le64(b, at).unwrap_or(0);
        Ok(Index { format, min_shift, depth, meta, refs, n_no_coor })
    }

    /// Mapped and unmapped record counts of reference `tid`, from its
    /// pseudo-bin (what `samtools idxstats` prints); None when it has none.
    pub fn mapped_unmapped(&self, tid: usize) -> Option<(u64, u64)> {
        let m = self.refs.get(tid)?.bin(meta_bin(self.depth))?;
        m.chunks.get(1).copied()
    }

    /// Where reading starts for `*` (records without a reference): just
    /// after the last record with one (htslib's `hts_itr_off` for
    /// `HTS_IDX_NOCOOR`). `Some(0)` means "just after the header" (no
    /// record has a reference); None means the file has no records at all,
    /// where htslib makes no iterator.
    pub fn unplaced_offset(&self) -> Option<u64> {
        let mb = meta_bin(self.depth);
        let mut off: Option<u64> = None;
        for r in &self.refs {
            if let Some(m) = r.bin(mb)
                && let Some(&(_, v)) = m.chunks.first()
                && off.is_none_or(|o| o < v)
            {
                off = Some(v);
            }
        }
        off.or((self.n_no_coor > 0).then_some(0))
    }

    /// Where reading starts for `.` (the whole file): the smallest offset
    /// of any reference (htslib's `HTS_IDX_START`), `Some(0)` for "just
    /// after the header", None when the file has no records.
    pub fn start_offset(&self) -> Option<u64> {
        let mb = meta_bin(self.depth);
        let off = self.refs.iter().filter_map(|r| r.bin(mb)?.chunks.first().map(|c| c.0)).min();
        off.or((self.n_no_coor > 0).then_some(0))
    }

    /// The chunks (virtual offset ranges, in file order) htslib's iterator
    /// reads for `beg..end` (0-based, end exclusive) on reference `tid`, as
    /// `hts_itr_query` computes them: empty when nothing can overlap, None
    /// where htslib makes no iterator (`end < beg`). Records are then read
    /// from each chunk's start until one ends at or past the chunk's end;
    /// those overlapping the region are kept, and reading stops at the
    /// first record on another reference or starting at or past `end`.
    pub fn query(&self, tid: i32, beg: i64, end: i64) -> Option<Vec<(u64, u64)>> {
        if tid < 0 {
            return Some(Vec::new());
        }
        let Some(r) = self.refs.get(tid as usize).filter(|r| r.present) else {
            return Some(Vec::new());
        };
        let beg = beg.max(0);
        if end < beg {
            return None;
        }
        let (ms, nl) = (self.min_shift, self.depth);
        let nb = n_bins(nl) as i64;
        let unmapped = r.bin(meta_bin(nl)).and_then(|m| m.chunks.get(1)).map_or(1, |c| c.1);
        if r.bins.is_empty() {
            return Some(Vec::new());
        }
        // min_off: from the bin of the first window, or the nearest bin to
        // its left (or above) that exists
        let rel_off = beg >> ms;
        let mut bin = bin_first(nl) as i64 + rel_off;
        let mut k: Option<&Bin>;
        loop {
            k = u32::try_from(bin).ok().and_then(|b| r.bin(b));
            if k.is_some() {
                break;
            }
            let first = (((bin - 1) >> 3) << 3) + 1;
            if bin > first {
                bin -= 1;
            } else {
                bin = (bin - 1) >> 3;
            }
            if bin == 0 {
                break;
            }
        }
        if bin == 0 {
            k = r.bin(0);
        }
        let mut min_off = k.map_or(0, |b| b.loff);
        if !r.linear.is_empty() && (rel_off as u64) < r.linear.len() as u64 {
            let lin = &r.linear;
            if min_off < lin[rel_off as usize] {
                min_off = lin[rel_off as usize];
            }
            if unmapped != 0 {
                // unmapped reads are not in the linear index: look left
                let mut tmp = rel_off - 1;
                while tmp >= 0 {
                    if lin[tmp as usize] < min_off {
                        min_off = lin[tmp as usize];
                        break;
                    }
                    tmp -= 1;
                }
                if let Some(b) = k
                    && (min_off < b.loff || tmp < 0)
                {
                    min_off = b.loff;
                }
            }
        } else if unmapped != 0
            && let Some(b) = k
        {
            min_off = b.loff;
        }
        // max_off: the first chunk of the first bin to the right of `end`
        let max_off = if end < 1i64 << (ms + 3 * nl) {
            let mut bin = bin_first(nl) as i64 + ((end - 1) >> ms) + 1;
            if bin >= nb {
                bin = 0;
            }
            loop {
                while bin % 8 == 1 {
                    bin = (bin - 1) >> 3;
                }
                if bin == 0 {
                    break u64::MAX;
                }
                if let Some(b) = r.bin(bin as u32)
                    && let Some(c) = b.chunks.first()
                {
                    break c.0;
                }
                bin += 1;
            }
        } else {
            u64::MAX
        };
        let mut off: Vec<(u64, u64, u64)> = Vec::new();
        for b in bins_in(r, beg, end, ms, nl) {
            let Some(p) = r.bin(b) else { continue };
            for (j, &(u, v)) in p.chunks.iter().enumerate() {
                if v > min_off && u < max_off {
                    off.push((u.max(min_off), v.min(max_off), ((tid as u64) << 32) | j as u64));
                }
            }
        }
        if off.is_empty() {
            return Some(Vec::new());
        }
        off.sort_by_key(|&(u, _, m)| (u, m));
        // drop chunks inside the one before
        let mut l = 0;
        for i in 1..off.len() {
            if off[l].1 < off[i].1 {
                l += 1;
                off[l] = off[i];
            }
        }
        off.truncate(l + 1);
        // cut overlaps (from merging while indexing)
        for i in 1..off.len() {
            if off[i - 1].1 >= off[i].0 {
                off[i - 1].1 = off[i].0;
            }
        }
        // join chunks that meet in a block
        let mut l = 0;
        for i in 1..off.len() {
            if off[l].1 >> 16 == off[i].0 >> 16 {
                off[l].1 = off[i].1;
            } else {
                l += 1;
                off[l] = off[i];
            }
        }
        off.truncate(l + 1);
        Some(off.into_iter().map(|(u, v, _)| (u, v)).collect())
    }
}

/// The bins of `r` overlapping `beg..end`: by walking the region's bins
/// level by level, or (htslib's "wide" mode, for regions with more bins
/// than the reference has) by testing each of the reference's bins.
fn bins_in(r: &RefIndex, beg: i64, end: i64, ms: u32, nl: u32) -> Vec<u32> {
    let top = ms + 3 * nl;
    let end = end.min(1i64 << top);
    if beg >= end {
        return Vec::new();
    }
    let mut count = 0i64;
    for l in 0..=nl {
        let s = top - 3 * l;
        count += ((end - 1) >> s) - (beg >> s) + 1;
    }
    if count < 2 * r.bins.len() as i64 + 64 {
        return reg2bins(beg, end, ms, nl);
    }
    let mut v: Vec<u32> = r
        .bins
        .iter()
        .map(|b| b.bin)
        .filter(|&b| {
            let level = bin_level(b);
            if level > nl {
                return false;
            }
            let (first, s) = (bin_first(level) as i64, top - 3 * level);
            (first + (beg >> s)..=first + ((end - 1) >> s)).contains(&(b as i64))
        })
        .collect();
    v.sort_unstable_by_key(|&b| (bin_level(b), b));
    v
}

// ---------------------------------------------------------------------------
// BAM

/// One record as the index sees it.
struct Pushed {
    tid: i32,
    beg: i64,
    end: i64,
    end_off: u64,
    mapped: bool,
    /// where its 4-byte length is in the chunk (to name it in errors)
    at: usize,
}

/// Indexes a BAM file as `samtools index` does: BAI when `min_shift` is 0
/// or less, CSI with that `min_shift` otherwise (`samtools index -c` uses
/// 14), with as many levels as the longest reference needs. The file is
/// inflated and its records parsed on all threads.
///
/// Errors as samtools': records out of order, records past 2^29 in a BAI
/// (use CSI), and references or mate references beyond the header's.
pub fn build_bam(path: impl AsRef<Path>, min_shift: i32) -> Result<Index> {
    let f = std::fs::File::open(path)?;
    let mut r = crate::bam::Reader::new(std::io::BufReader::with_capacity(1 << 20, f))?;
    build_bam_from(&mut r, min_shift, |_| {})
}

/// [`build_bam`] from an open reader that has read nothing but the header.
/// `seen` gets the virtual offset reached after each chunk of records (for
/// progress reports).
pub fn build_bam_from<R: std::io::Read + Send>(
    r: &mut crate::bam::Reader<R>,
    min_shift: i32,
    mut seen: impl FnMut(u64),
) -> Result<Index> {
    let header = r.header.clone();
    let n_refs = header.refs.len();
    let mut b = if min_shift > 0 {
        let max_len = header.refs.iter().map(|x| x.1 as i64).max().unwrap_or(0);
        Builder::csi(n_refs, r.header_end(), min_shift as u32, max_len)
    } else {
        Builder::bai(n_refs, r.header_end())
    };
    let mut fin = r.header_end();
    let window = 4 * rayon::current_num_threads().max(1);
    crate::par::ordered(
        window,
        || r.next_placed(),
        |p: crate::bam::Placed| -> Result<(crate::bam::Placed, Vec<Pushed>)> {
            let base = p.chunk.0.as_ptr() as usize;
            let mut v = Vec::with_capacity(p.chunk.0.len() / 200);
            for (_, end_off, rec) in p.records() {
                let at = rec.as_ptr() as usize - base - 4;
                let (tid, beg, end, flag) = crate::bam::record_span(rec)?;
                let mtid = if rec.len() >= 24 { i32::from_le_bytes(rec[20..24].try_into().expect("4 bytes")) } else { -1 };
                if tid < -1 || tid as i64 >= n_refs as i64 || mtid < -1 || mtid as i64 >= n_refs as i64 {
                    return Err(index_err(format!(
                        "read '{}' names reference {} (mate {}) but the header has {n_refs}",
                        String::from_utf8_lossy(crate::bam::record_name(rec)),
                        tid,
                        mtid
                    )));
                }
                v.push(Pushed { tid, beg, end, end_off, mapped: flag & 4 == 0, at });
            }
            Ok((p, v))
        },
        |(p, v)| {
            for x in &v {
                if let Err(e) = b.push(x.tid, x.beg, x.end, x.end_off, x.mapped) {
                    let rec = &p.chunk.0[x.at + 4..];
                    let flag = u16::from_le_bytes([rec[14], rec[15]]);
                    let (name, len) = match header.refs.get(x.tid.max(0) as usize).filter(|_| x.tid >= 0) {
                        Some((n, l)) => (n.as_str(), *l as i64),
                        None => ("(null)", 0),
                    };
                    return Err(index_err(format!(
                        "{e}\nRead '{}' with ref_name='{name}', ref_length={len}, flags={flag}, pos={} cannot be indexed",
                        String::from_utf8_lossy(crate::bam::record_name(rec)),
                        x.beg + 1
                    )));
                }
            }
            fin = p.end;
            seen(fin);
            Ok(true)
        },
    )?;
    b.finish(fin)
}

/// How reading a region went, for [`bam_region`]'s callers.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Flow {
    /// a record at or past the region's end, or on another reference
    finished: bool,
    /// a record ended at or past the chunk's end
    chunk_done: bool,
}

/// Reads the records of `beg..end` (0-based, end exclusive) on reference
/// `tid` from a BAM file, through the chunks [`Index::query`] gave, as
/// htslib's iterator does: from each chunk's start until a record ends at
/// or past its end, keeping records that overlap the region, and stopping
/// at the first record on another reference or starting at or past `end`.
/// Kept records go to `per` (on any thread) a [`crate::bam::Chunk`] at a
/// time, and its results to `sink` in file order (`false` stops).
pub fn bam_region<R, T, P, S>(
    reader: &mut crate::bam::Reader<R>,
    chunks: &[(u64, u64)],
    tid: i32,
    beg: i64,
    end: i64,
    per: P,
    mut sink: S,
) -> Result<()>
where
    R: std::io::Read + std::io::Seek + Send,
    T: Send,
    P: Fn(crate::bam::Chunk) -> Result<T> + Sync,
    S: FnMut(T) -> Result<bool>,
{
    let window = 2 * rayon::current_num_threads().max(1);
    let mut finished = false;
    for &(u, v) in chunks {
        if finished {
            break;
        }
        reader.seek_virtual(u, Some(v))?;
        let mut last = false;
        crate::par::ordered(
            window,
            || {
                if last {
                    return Ok(None);
                }
                let p = reader.next_placed()?;
                last = p.as_ref().is_none_or(|p| p.end >= v);
                Ok(p)
            },
            |p: crate::bam::Placed| -> Result<(T, Flow)> {
                let mut out = Vec::new();
                let mut flow = Flow::default();
                for (_, end_off, rec) in p.records() {
                    let (t, pos, e, _) = crate::bam::record_span(rec)?;
                    if t != tid || pos >= end {
                        flow.finished = true;
                        break;
                    }
                    if e > beg && end > pos {
                        out.extend_from_slice(&(rec.len() as u32).to_le_bytes());
                        out.extend_from_slice(rec);
                    }
                    if end_off >= v {
                        flow.chunk_done = true;
                        break;
                    }
                }
                Ok((per(crate::bam::Chunk(out))?, flow))
            },
            |(t, flow)| {
                let go = sink(t)?;
                if !go || flow.finished {
                    finished = true;
                    return Ok(false);
                }
                Ok(!flow.chunk_done)
            },
        )?;
    }
    Ok(())
}

/// Reads every record from virtual offset `offset` to the end of a BAM
/// file, as htslib's iterator does for `*` ([`Index::unplaced_offset`])
/// and `.` ([`Index::start_offset`]); offset 0 means "from where the reader
/// is" (just after the header in a fresh reader), as htslib does not seek
/// then. Records go to `per` and `sink` as in [`bam_region`].
pub fn bam_rest<R, T, P, S>(reader: &mut crate::bam::Reader<R>, offset: u64, per: P, sink: S) -> Result<()>
where
    R: std::io::Read + std::io::Seek + Send,
    T: Send,
    P: Fn(crate::bam::Chunk) -> Result<T> + Sync,
    S: FnMut(T) -> Result<bool>,
{
    if offset != 0 {
        reader.seek_virtual(offset, None)?;
    }
    let window = 2 * rayon::current_num_threads().max(1);
    crate::par::ordered(window, || reader.next_chunk(), per, sink)
}

/// htslib's `isspace_c`: space, tab, newline, vertical tab, form feed, return.
pub(crate) fn is_space(c: u8) -> bool {
    c == b' ' || (b'\t'..=b'\r').contains(&c)
}

// ---------------------------------------------------------------------------
// regions and index files

/// htslib's `hts_parse_decimal`: the number at `b[at..]` (with `commas`,
/// thousands separators are skipped) and where it ends (`at` itself when
/// there are no digits).
pub(crate) fn parse_decimal(b: &[u8], at: usize, commas: bool) -> (i64, usize) {
    let mut i = at;
    while i < b.len() && is_space(b[i]) {
        i += 1;
    }
    let mut n: i64 = 0;
    let (mut digits, mut decimals, mut e) = (0, 0i64, 0i64);
    let mut neg = false;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        neg = b[i] == b'-';
        i += 1;
    }
    while i < b.len() {
        if b[i].is_ascii_digit() {
            digits += 1;
            n = n.wrapping_mul(10).wrapping_add((b[i] - b'0') as i64);
            i += 1;
        } else if commas && b[i] == b',' {
            i += 1;
        } else {
            break;
        }
    }
    if i < b.len() && b[i] == b'.' {
        i += 1;
        while i < b.len() && b[i].is_ascii_digit() {
            decimals += 1;
            digits += 1;
            n = n.wrapping_mul(10).wrapping_add((b[i] - b'0') as i64);
            i += 1;
        }
    }
    match b.get(i) {
        Some(b'e' | b'E') => {
            i += 1;
            let mut eneg = false;
            if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
                eneg = b[i] == b'-';
                i += 1;
            }
            while i < b.len() && b[i].is_ascii_digit() {
                e = e.wrapping_mul(10).wrapping_add((b[i] - b'0') as i64);
                i += 1;
            }
            if eneg {
                e = -e;
            }
        }
        Some(b'k' | b'K') => {
            e += 3;
            i += 1;
        }
        Some(b'm' | b'M') => {
            e += 6;
            i += 1;
        }
        Some(b'g' | b'G') => {
            e += 9;
            i += 1;
        }
        _ => {}
    }
    e -= decimals;
    while e > 0 {
        n = n.wrapping_mul(10);
        e -= 1;
    }
    while e < 0 {
        n /= 10;
        e += 1;
    }
    (if neg { n.wrapping_neg() } else { n }, if digits > 0 { i } else { at })
}

/// A region as samtools and tabix parse it (htslib's `hts_parse_region`,
/// samtools' convention): `chr`, `chr:FROM`, `chr:FROM-TO` (1-based,
/// inclusive; commas and k/M/G suffixes allowed), `chr:-TO`, and
/// `{chr:name}:FROM-TO` for names holding `:`. A name that is itself a
/// sequence name is taken whole. Returns the reference index and
/// `beg..end` 0-based, end exclusive (`end` is `i64::MAX` for "to the
/// end"), or Err with htslib's message (empty when htslib prints none)
/// where htslib makes no iterator. `name2id` looks names up. `.` and `*`
/// are not handled here (see [`Index::start_offset`] and
/// [`Index::unplaced_offset`]).
pub fn parse_region(s: &str, name2id: &dyn Fn(&str) -> Option<usize>) -> std::result::Result<(i32, i64, i64), String> {
    let b = s.as_bytes();
    let id = |x: &[u8]| -> Option<i32> { name2id(std::str::from_utf8(x).ok()?).map(|i| i as i32) };
    let (start, mut s_len, colon, quoted) = if b.first() == Some(&b'{') {
        let Some(close) = b.iter().position(|&c| c == b'}') else {
            return Err(format!("Mismatching braces in \"{s}\""));
        };
        let colon = (b.get(close + 1) == Some(&b':')).then_some(close + 1);
        (1usize, b.len() - 1, colon, 1usize)
    } else {
        (0, b.len(), b.iter().rposition(|&c| c == b':'), 0)
    };
    let Some(colon) = colon else {
        s_len = s_len.saturating_sub(quoted);
        return id(&b[start..start + s_len]).map(|t| (t, 0, i64::MAX)).ok_or_default();
    };
    if quoted == 0
        && let Some(t) = id(&b[start..start + s_len])
    {
        // the whole string is a name; is the part before the colon one too?
        if id(&b[start..colon]).is_some() {
            let (a, c) = (&s[..colon], &s[colon..]);
            return Err(format!("Range is ambiguous. Use {{{s}}} or {{{a}}}{c} instead"));
        }
        return Ok((t, 0, i64::MAX));
    }
    let tid = id(&b[start..colon - quoted]).ok_or_default()?;
    let (b1, hy) = parse_decimal(b, colon + 1, true);
    let beg = b1.wrapping_sub(1);
    let h = b.get(hy).copied();
    if beg < 0 {
        if beg != -1 && h == Some(b'-') && colon + 1 < b.len() {
            return Err("Coordinates must be > 0".into());
        }
        if h.is_none_or(|c| c.is_ascii_digit() || c == b',') {
            // chr:-100 is chr:1-100
            let end = if beg == -1 { i64::MAX } else { -(beg + 1) };
            return Ok((tid, 0, end));
        } else if beg < -1 {
            return Err(format!("Unexpected string \"{}\" after region", &s[hy..]));
        }
    }
    let mut end = match h {
        None => i64::MAX,
        Some(b'-') => {
            let (e, after) = parse_decimal(b, hy + 1, true);
            if after < b.len() && b[after] != b',' {
                return Err(format!("Unexpected string \"{}\" after region", &s[after..]));
            }
            e
        }
        Some(_) => return Err(format!("Unexpected string \"{}\" after region", &s[hy..])),
    };
    if end == 0 {
        end = i64::MAX;
    }
    if beg >= end {
        return Err(String::new());
    }
    Ok((tid, beg, end))
}

/// `Option` to htslib's silent failure.
trait OkOrDefault<T> {
    fn ok_or_default(self) -> std::result::Result<T, String>;
}

impl<T> OkOrDefault<T> for Option<T> {
    fn ok_or_default(self) -> std::result::Result<T, String> {
        self.ok_or_else(String::new)
    }
}

/// The index htslib uses for `path` when none is named
/// (`hts_idx_check_local`): `FILE.csi`, then the name with its last
/// extension replaced by `.csi`, then the same with `.bai` (or `.tbi` for
/// `Format::Tbi`). A CSI index wins when both exist.
pub fn locate(path: impl AsRef<Path>, format: Format) -> Option<PathBuf> {
    let p = path.as_ref().to_string_lossy().into_owned();
    let p = p.strip_prefix("file://localhost/").map(|x| format!("/{x}")).unwrap_or(p);
    let p = p.strip_prefix("file://").filter(|x| x.starts_with('/')).map(String::from).unwrap_or(p);
    let try_ext = |ext: &str| -> Option<PathBuf> {
        let whole = PathBuf::from(format!("{p}.{ext}"));
        if whole.exists() {
            return Some(whole);
        }
        let dot = p.rfind('.').filter(|&i| i > 0)?;
        let swapped = PathBuf::from(format!("{}.{ext}", &p[..dot]));
        swapped.exists().then_some(swapped)
    };
    try_ext("csi").or_else(|| match format {
        Format::Bai => try_ext("bai"),
        Format::Tbi => try_ext("tbi"),
        Format::Csi => None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bins_as_htslib() {
        assert_eq!(n_bins(5), 37449);
        assert_eq!(meta_bin(5), 37450);
        assert_eq!(bin_first(5), 4681);
        assert_eq!(reg2bin(0, 1, 14, 5), 4681);
        assert_eq!(reg2bin(16383, 16385, 14, 5), 585);
        assert_eq!(reg2bin(0, 1 << 29, 14, 5), 0);
        assert_eq!(reg2bin(-1, 0, 14, 5), 4680);
        assert_eq!(bin_level(4681), 5);
        assert_eq!(bin_bot(585, 5), 0);
        assert_eq!(bin_bot(586, 5), 8);
        assert_eq!(csi_depth(14, 1 << 29), 6);
        assert_eq!(csi_depth(14, (1 << 29) - 256), 5);
        let bins = reg2bins(0, 1, 14, 5);
        assert_eq!(bins, vec![0, 1, 9, 73, 585, 4681]);
    }

    #[test]
    fn khash_order_survives_resizes() {
        // every key comes back once, whatever the order of puts and deletes
        let mut h: KHash<u32> = KHash::new();
        for k in [5u32, 4681, 37450, 1, 9, 73, 585, 4700, 12, 13, 14, 15, 16, 17, 18, 19, 20] {
            let i = h.put(k);
            h.vals[i] = k;
        }
        for k in [9u32, 15, 4700] {
            let i = h.get(k).expect("present");
            h.del(i);
        }
        let mut seen: Vec<u32> = (0..h.n_buckets as usize).filter(|&i| h.exists(i)).map(|i| h.keys[i]).collect();
        assert!(seen.iter().all(|&k| h.vals[h.get(k).unwrap()] == k));
        seen.sort();
        assert_eq!(seen, vec![1, 5, 12, 13, 14, 16, 17, 18, 19, 20, 73, 585, 4681, 37450]);
    }

    #[test]
    fn regions_as_htslib() {
        let names = ["chr1", "chr2", "chr1:1-5", "HLA:A*01"];
        let f = |s: &str| names.iter().position(|&n| n == s);
        assert_eq!(parse_region("chr1", &f), Ok((0, 0, i64::MAX)));
        assert_eq!(parse_region("chr2:1,000-2,000", &f), Ok((1, 999, 2000)));
        assert_eq!(parse_region("chr2:100", &f), Ok((1, 99, i64::MAX)));
        assert_eq!(parse_region("chr2:100-", &f), Ok((1, 99, i64::MAX)));
        assert_eq!(parse_region("chr2:-100", &f), Ok((1, 0, 100)));
        assert_eq!(parse_region("chr2:0-100", &f), Ok((1, -1, 100)));
        assert_eq!(parse_region("chr2:1k-2k", &f), Ok((1, 999, 2000)));
        assert!(parse_region("chr2:200-100", &f).is_err());
        assert!(parse_region("chr3", &f).is_err());
        assert!(parse_region("chr1:1-5", &f).unwrap_err().starts_with("Range is ambiguous"));
        assert_eq!(parse_region("{chr1}:1-5", &f), Ok((0, 0, 5)));
        assert_eq!(parse_region("{chr1:1-5}", &f), Ok((2, 0, i64::MAX)));
        assert_eq!(parse_region("HLA:A*01:10-20", &f), Ok((3, 9, 20)));
        assert!(parse_region("chr2:10-20x", &f).is_err());
    }
}
