//! samtools-style summaries built on selective decoding: [`Flagstat`]
//! (`samtools flagstat`), [`Idxstats`] (`samtools idxstats`), window
//! coverage ([`WindowDepth`], as `samtools bedcov -j`) and FASTQ records
//! ([`format_fastq`], as `samtools fastq`).
//!
//! Each summary has a [`Want`] that decodes only what it reads, and adds
//! up records from any number of containers, so containers can be
//! processed in parallel and the results merged.

use crate::cram::{Record, SamHeader, Want};
use std::io::{self, Write};
use std::sync::atomic::{AtomicU64, Ordering};

/// BAM flag bits.
pub mod flag {
    /// Paired in sequencing.
    pub const PAIRED: u16 = 0x1;
    /// Mapped in a proper pair.
    pub const PROPER_PAIR: u16 = 0x2;
    /// Unmapped.
    pub const UNMAP: u16 = 0x4;
    /// Mate unmapped.
    pub const MUNMAP: u16 = 0x8;
    /// Reverse strand.
    pub const REVERSE: u16 = 0x10;
    /// Mate on the reverse strand.
    pub const MREVERSE: u16 = 0x20;
    /// First in template.
    pub const READ1: u16 = 0x40;
    /// Last in template.
    pub const READ2: u16 = 0x80;
    /// Secondary alignment.
    pub const SECONDARY: u16 = 0x100;
    /// Failed quality checks.
    pub const QCFAIL: u16 = 0x200;
    /// PCR or optical duplicate.
    pub const DUP: u16 = 0x400;
    /// Supplementary alignment.
    pub const SUPPLEMENTARY: u16 = 0x800;
}

use flag::*;

/// `samtools flagstat` counts; index 0 is QC-passed reads, 1 QC-failed.
#[allow(missing_docs)]
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Flagstat {
    pub total: [u64; 2],
    pub primary: [u64; 2],
    pub secondary: [u64; 2],
    pub supplementary: [u64; 2],
    pub duplicates: [u64; 2],
    pub primary_duplicates: [u64; 2],
    pub mapped: [u64; 2],
    pub primary_mapped: [u64; 2],
    pub paired: [u64; 2],
    pub read1: [u64; 2],
    pub read2: [u64; 2],
    pub proper_pair: [u64; 2],
    pub both_mapped: [u64; 2],
    pub singletons: [u64; 2],
    pub mate_other_chr: [u64; 2],
    pub mate_other_chr_q5: [u64; 2],
}

impl Flagstat {
    /// The fields flagstat reads: flags, MAPQ and the mate's reference.
    pub fn want() -> Want {
        Want { mapq: true, mate: true, ..Default::default() }
    }

    /// Counts one record (samtools' `flagstat_loop`).
    pub fn add(&mut self, r: &Record) {
        let f = r.flag;
        let w = usize::from(f & QCFAIL != 0);
        self.total[w] += 1;
        if f & SECONDARY != 0 {
            self.secondary[w] += 1;
        } else if f & SUPPLEMENTARY != 0 {
            self.supplementary[w] += 1;
        } else {
            self.primary[w] += 1;
            if f & PAIRED != 0 {
                self.paired[w] += 1;
                if f & PROPER_PAIR != 0 && f & UNMAP == 0 {
                    self.proper_pair[w] += 1;
                }
                if f & READ1 != 0 {
                    self.read1[w] += 1;
                }
                if f & READ2 != 0 {
                    self.read2[w] += 1;
                }
                if f & MUNMAP != 0 && f & UNMAP == 0 {
                    self.singletons[w] += 1;
                }
                if f & UNMAP == 0 && f & MUNMAP == 0 {
                    self.both_mapped[w] += 1;
                    if r.mate_ref != r.ref_id {
                        self.mate_other_chr[w] += 1;
                        if r.mapq >= 5 {
                            self.mate_other_chr_q5[w] += 1;
                        }
                    }
                }
            }
            if f & UNMAP == 0 {
                self.primary_mapped[w] += 1;
            }
            if f & DUP != 0 {
                self.primary_duplicates[w] += 1;
            }
        }
        if f & UNMAP == 0 {
            self.mapped[w] += 1;
        }
        if f & DUP != 0 {
            self.duplicates[w] += 1;
        }
    }

    fn fields(&mut self) -> [&mut [u64; 2]; 16] {
        [
            &mut self.total,
            &mut self.primary,
            &mut self.secondary,
            &mut self.supplementary,
            &mut self.duplicates,
            &mut self.primary_duplicates,
            &mut self.mapped,
            &mut self.primary_mapped,
            &mut self.paired,
            &mut self.read1,
            &mut self.read2,
            &mut self.proper_pair,
            &mut self.both_mapped,
            &mut self.singletons,
            &mut self.mate_other_chr,
            &mut self.mate_other_chr_q5,
        ]
    }

    /// Adds another set of counts.
    pub fn merge(&mut self, o: &Flagstat) {
        let mut o = o.clone();
        for (a, b) in self.fields().into_iter().zip(o.fields()) {
            a[0] += b[0];
            a[1] += b[1];
        }
    }

    /// Writes the counts as `samtools flagstat` prints them.
    pub fn write(&self, w: &mut impl Write) -> io::Result<()> {
        let pc = |n: u64, t: u64| {
            if t == 0 { "N/A".to_string() } else { format!("{:.2}%", (n as f32 / t as f32) as f64 * 100.0) }
        };
        let line = |w: &mut dyn Write, v: [u64; 2], what: &str| writeln!(w, "{} + {} {what}", v[0], v[1]);
        let s = self;
        line(w, s.total, "in total (QC-passed reads + QC-failed reads)")?;
        line(w, s.primary, "primary")?;
        line(w, s.secondary, "secondary")?;
        line(w, s.supplementary, "supplementary")?;
        line(w, s.duplicates, "duplicates")?;
        line(w, s.primary_duplicates, "primary duplicates")?;
        let m = format!("mapped ({} : {})", pc(s.mapped[0], s.total[0]), pc(s.mapped[1], s.total[1]));
        line(w, s.mapped, &m)?;
        let pm = format!(
            "primary mapped ({} : {})",
            pc(s.primary_mapped[0], s.primary[0]),
            pc(s.primary_mapped[1], s.primary[1])
        );
        line(w, s.primary_mapped, &pm)?;
        line(w, s.paired, "paired in sequencing")?;
        line(w, s.read1, "read1")?;
        line(w, s.read2, "read2")?;
        let pp = format!(
            "properly paired ({} : {})",
            pc(s.proper_pair[0], s.paired[0]),
            pc(s.proper_pair[1], s.paired[1])
        );
        line(w, s.proper_pair, &pp)?;
        line(w, s.both_mapped, "with itself and mate mapped")?;
        let sg =
            format!("singletons ({} : {})", pc(s.singletons[0], s.paired[0]), pc(s.singletons[1], s.paired[1]));
        line(w, s.singletons, &sg)?;
        line(w, s.mate_other_chr, "with mate mapped to a different chr")?;
        line(w, s.mate_other_chr_q5, "with mate mapped to a different chr (mapQ>=5)")
    }
}

/// `samtools idxstats` counts: mapped and unmapped records per reference
/// sequence, and those with no reference.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Idxstats {
    /// (mapped, unmapped) per reference, in header order.
    pub per_ref: Vec<[u64; 2]>,
    /// (mapped, unmapped) without a reference.
    pub unplaced: [u64; 2],
}

impl Idxstats {
    /// Empty counts for `n` reference sequences.
    pub fn new(n: usize) -> Self {
        Self { per_ref: vec![[0; 2]; n], unplaced: [0; 2] }
    }

    /// The fields idxstats reads: flags and reference only.
    pub fn want() -> Want {
        Want::default()
    }

    /// Counts one record.
    pub fn add(&mut self, r: &Record) {
        let u = usize::from(r.flag & UNMAP != 0);
        match usize::try_from(r.ref_id).ok().and_then(|i| self.per_ref.get_mut(i)) {
            Some(c) => c[u] += 1,
            None => self.unplaced[u] += 1,
        }
    }

    /// Adds another set of counts.
    pub fn merge(&mut self, o: &Idxstats) {
        for (a, b) in self.per_ref.iter_mut().zip(&o.per_ref) {
            a[0] += b[0];
            a[1] += b[1];
        }
        self.unplaced[0] += o.unplaced[0];
        self.unplaced[1] += o.unplaced[1];
    }

    /// Writes the counts as `samtools idxstats` prints them.
    pub fn write(&self, w: &mut impl Write, h: &SamHeader) -> io::Result<()> {
        for ((name, len), c) in h.refs.iter().zip(&self.per_ref) {
            writeln!(w, "{name}\t{len}\t{}\t{}", c[0], c[1])?;
        }
        writeln!(w, "*\t0\t{}\t{}", self.unplaced[0], self.unplaced[1])
    }
}

/// Read depth summed over fixed windows of every reference sequence:
/// aligned bases (CIGAR M, = and X; not deletions or skips) of the records
/// added, as `samtools bedcov -j` counts them. Safe to fill from many
/// threads at once.
pub struct WindowDepth {
    window: u64,
    lens: Vec<u64>,
    first: Vec<usize>,
    sums: Vec<AtomicU64>,
}

impl WindowDepth {
    /// Windows of `window` bases over the header's reference sequences.
    pub fn new(h: &SamHeader, window: u64) -> Self {
        let window = window.max(1);
        let lens: Vec<u64> = h.refs.iter().map(|r| r.1).collect();
        let mut first = Vec::with_capacity(lens.len() + 1);
        let mut n = 0usize;
        for &l in &lens {
            first.push(n);
            n += l.div_ceil(window) as usize;
        }
        first.push(n);
        Self { window, lens, first, sums: (0..n).map(|_| AtomicU64::new(0)).collect() }
    }

    /// The fields depth reads: CIGAR, flags and MAPQ.
    pub fn want() -> Want {
        Want { mapq: true, cigar: true, ..Default::default() }
    }

    /// Adds the aligned bases of `r` (filtering is the caller's).
    pub fn add(&self, r: &Record) {
        let Some(&w0) = usize::try_from(r.ref_id).ok().and_then(|i| self.first.get(i)) else { return };
        let len = self.lens[r.ref_id as usize];
        let mut p = (r.pos - 1).max(0) as u64; // 0-based
        for &c in &r.cigar {
            let n = (c >> 4) as u64;
            match c & 15 {
                0 | 7 | 8 => {
                    let (mut a, b) = (p, (p + n).min(len));
                    while a < b {
                        let wi = a / self.window;
                        let e = ((wi + 1) * self.window).min(b);
                        self.sums[w0 + wi as usize].fetch_add(e - a, Ordering::Relaxed);
                        a = e;
                    }
                    p += n;
                }
                2 | 3 => p += n,
                _ => {}
            }
        }
    }

    /// Writes `name start end bases mean_depth` per window (BED, 0-based).
    pub fn write_bed(&self, w: &mut impl Write, h: &SamHeader) -> io::Result<()> {
        for (i, (name, len)) in h.refs.iter().enumerate() {
            for k in self.first[i]..self.first[i + 1] {
                let s = (k - self.first[i]) as u64 * self.window;
                let e = (s + self.window).min(*len);
                let sum = self.sums[k].load(Ordering::Relaxed);
                writeln!(w, "{name}\t{s}\t{e}\t{sum}\t{:.2}", sum as f64 / (e - s).max(1) as f64)?;
            }
        }
        Ok(())
    }
}

/// The fields FASTQ output reads.
pub fn fastq_want() -> Want {
    Want { names: true, seq: true, qual: true, ..Default::default() }
}

/// Appends `r` as a FASTQ record, as `samtools fastq` writes it: reads on
/// the reverse strand are reverse-complemented, `/1` and `/2` are added to
/// paired reads when `suffix`, and missing qualities become `B`.
pub fn format_fastq(out: &mut Vec<u8>, r: &Record, suffix: bool) {
    out.push(b'@');
    out.extend_from_slice(&r.name);
    if suffix && r.flag & PAIRED != 0 {
        match r.flag & (READ1 | READ2) {
            READ1 => out.extend_from_slice(b"/1"),
            READ2 => out.extend_from_slice(b"/2"),
            _ => {}
        }
    }
    out.push(b'\n');
    let rev = r.flag & REVERSE != 0;
    let code = |b: u8| crate::sam::nt16_code(b) as usize;
    if rev {
        out.extend(r.seq.iter().rev().map(|&b| b"!TGKCYSBAWRDMHVN"[code(b)]));
    } else {
        out.extend(r.seq.iter().map(|&b| b"=ACMGRSVTWYHKDBN"[code(b)]));
    }
    out.extend_from_slice(b"\n+\n");
    if r.qual.first().is_none_or(|&q| q == 255) {
        out.extend(std::iter::repeat_n(b'B', r.seq.len()));
    } else if rev {
        out.extend(r.qual.iter().rev().map(|&q| q.saturating_add(33)));
    } else {
        out.extend(r.qual.iter().map(|&q| q.saturating_add(33)));
    }
    out.push(b'\n');
}
