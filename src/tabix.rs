//! tabix: indexes of BGZF-compressed text sorted by position (VCF, BED,
//! GFF, SAM, or any tab-separated table with a sequence name and a start
//! column), built and queried as htslib 1.20's `tabix` does.
//!
//! [`build`] reads the file a line at a time with each line's virtual
//! offset, parses the line's sequence, start and end as tabix's
//! configuration ([`Conf`]) says, and feeds them to the index
//! [`Builder`]: the `.tbi` (or `.csi`) it gives
//! has the content tabix writes. [`Tabix`] loads an index with its
//! configuration and sequence names, and [`Tabix::query`] reads the lines of
//! a region as tabix prints them.
//!
//! ```no_run
//! use mmst::tabix::{self, Conf, Lines, Tabix};
//!
//! let idx = tabix::build("calls.vcf.gz", Conf::VCF, 0, |_| {})?;
//! idx.write("calls.vcf.gz.tbi")?;
//! let t = Tabix::load("calls.vcf.gz")?;
//! let mut lines = Lines::open("calls.vcf.gz")?;
//! if let Some(q) = t.query("chr1:10000-20000") {
//!     t.read(&mut lines, &q, |line, _tid, _beg, _end| {
//!         println!("{}", String::from_utf8_lossy(line));
//!         Ok(true)
//!     })?;
//! }
//! # Ok::<(), mmst::Error>(())
//! ```

use crate::error::{Error, Result, fmt_err};
use crate::hts_index::{self, Builder, Format, Index, is_space};
use std::collections::{HashMap, VecDeque};
use std::io::{Read, Seek, SeekFrom};
use std::path::Path;

/// Generic preset: the end is in its own column (or the start + 1).
pub const TBX_GENERIC: i32 = 0;
/// SAM: the end is computed from the CIGAR (M, D and N).
pub const TBX_SAM: i32 = 1;
/// VCF: the end is the start + the length of REF, or INFO's END.
pub const TBX_VCF: i32 = 2;
/// GAF: node ids of a path.
pub const TBX_GAF: i32 = 3;
/// Flag: coordinates are 0-based, half open (BED).
pub const TBX_UCSC: i32 = 0x10000;

/// tabix's configuration: how to find a line's sequence, start and end
/// (columns counted from 1), which lines are headers, and the preset.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Conf {
    /// [`TBX_GENERIC`], [`TBX_SAM`], [`TBX_VCF`] or [`TBX_GAF`], with [`TBX_UCSC`] for 0-based starts.
    pub preset: i32,
    /// Sequence name column.
    pub sc: i32,
    /// Start column.
    pub bc: i32,
    /// End column (0: none).
    pub ec: i32,
    /// Lines starting with this character are headers.
    pub meta_char: i32,
    /// Lines to skip at the start of the file.
    pub line_skip: i32,
}

impl Conf {
    /// GFF and GTF: sequence 1, start 4, end 5, '#' headers.
    pub const GFF: Conf = Conf { preset: TBX_GENERIC, sc: 1, bc: 4, ec: 5, meta_char: b'#' as i32, line_skip: 0 };
    /// BED: 0-based starts, sequence 1, start 2, end 3.
    pub const BED: Conf = Conf { preset: TBX_UCSC, sc: 1, bc: 2, ec: 3, meta_char: b'#' as i32, line_skip: 0 };
    /// SAM: sequence 3, start 4, '@' headers.
    pub const SAM: Conf = Conf { preset: TBX_SAM, sc: 3, bc: 4, ec: 0, meta_char: b'@' as i32, line_skip: 0 };
    /// VCF: sequence 1, start 2.
    pub const VCF: Conf = Conf { preset: TBX_VCF, sc: 1, bc: 2, ec: 0, meta_char: b'#' as i32, line_skip: 0 };
    /// GAF: path nodes in column 6.
    pub const GAF: Conf = Conf { preset: TBX_GAF, sc: 1, bc: 6, ec: 0, meta_char: b'#' as i32, line_skip: 0 };

    /// A preset by name (`gff`, `bed`, `sam`, `vcf`, `gaf`), as `tabix -p`.
    pub fn preset(name: &str) -> Option<Conf> {
        Some(match name {
            "gff" => Conf::GFF,
            "bed" => Conf::BED,
            "sam" => Conf::SAM,
            "vcf" => Conf::VCF,
            "gaf" => Conf::GAF,
            _ => return None,
        })
    }

    /// The preset tabix picks for a file when none is given: by its name
    /// (`.gff.gz`, `.bed.gz`, `.sam.gz`, `.vcf.gz`, `.gaf.gz`, any case),
    /// else VCF if it starts with `##fileformat=VCF`, else GFF.
    pub fn detect(path: impl AsRef<Path>) -> Conf {
        let name = path.as_ref().to_string_lossy().to_ascii_lowercase();
        for (ext, c) in [(".gff.gz", Conf::GFF), (".bed.gz", Conf::BED), (".sam.gz", Conf::SAM), (".vcf.gz", Conf::VCF), (".gaf.gz", Conf::GAF)] {
            if name.ends_with(ext) {
                return c;
            }
        }
        let file = std::fs::File::open(path.as_ref()).ok();
        let vcf = file.map(|f| Lines::new(f, false)).and_then(|mut l| {
            let mut first = Vec::new();
            l.next_line(&mut first).ok()?;
            Some(first.starts_with(b"##fileformat=VCF"))
        });
        if vcf == Some(true) { Conf::VCF } else { Conf::GFF }
    }

    /// The 24 bytes tabix stores the configuration in.
    fn to_bytes(self) -> [u8; 24] {
        let mut b = [0u8; 24];
        for (i, x) in [self.preset, self.sc, self.bc, self.ec, self.meta_char, self.line_skip].into_iter().enumerate() {
            b[4 * i..4 * i + 4].copy_from_slice(&x.to_le_bytes());
        }
        b
    }
}

/// C's `strtoll(s, &end, 0)`: the number at the start of `b` (after
/// whitespace; `0x` for hex, a leading `0` for octal) and how many bytes it
/// took (0 when there is no number). Out-of-range values saturate.
fn strtoll0(b: &[u8]) -> (i64, usize) {
    let mut i = 0;
    while i < b.len() && is_space(b[i]) {
        i += 1;
    }
    let mut neg = false;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        neg = b[i] == b'-';
        i += 1;
    }
    let digit = |c: u8, base: u32| (c as char).to_digit(base);
    let (base, mut j) = if b.get(i) == Some(&b'0') && matches!(b.get(i + 1), Some(b'x' | b'X')) && b.get(i + 2).and_then(|&c| digit(c, 16)).is_some() {
        (16, i + 2)
    } else if b.get(i) == Some(&b'0') {
        (8, i)
    } else {
        (10, i)
    };
    let start = j;
    let mut v: i128 = 0;
    while j < b.len()
        && let Some(d) = digit(b[j], base)
    {
        v = (v * base as i128 + d as i128).min(1 << 70);
        j += 1;
    }
    if j == start {
        return (0, 0);
    }
    let v = if neg { -v } else { v };
    (v.clamp(i64::MIN as i128, i64::MAX as i128) as i64, j)
}

/// C's `strtol(s, &end, 10)`: the number and where it ends (0 taken: no number).
fn strtol10(b: &[u8]) -> (i64, usize) {
    let mut i = 0;
    while i < b.len() && is_space(b[i]) {
        i += 1;
    }
    let mut neg = false;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        neg = b[i] == b'-';
        i += 1;
    }
    let start = i;
    let mut v: i128 = 0;
    while i < b.len() && b[i].is_ascii_digit() {
        v = (v * 10 + (b[i] - b'0') as i128).min(1 << 70);
        i += 1;
    }
    if i == start {
        return (0, 0);
    }
    let v = if neg { -v } else { v };
    (v.clamp(i64::MIN as i128, i64::MAX as i128) as i64, i)
}

/// A line's place, as tabix parses it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Interval {
    /// Where the sequence name is in the line.
    pub name: std::ops::Range<usize>,
    /// Start, 0-based.
    pub beg: i64,
    /// End, 0-based, exclusive.
    pub end: i64,
    /// The start was 0 or less and was taken as 1 (tabix warns:
    /// "Coordinate <= 0 detected. Did you forget to use the -0 option?").
    pub clamped: bool,
    /// A VCF INFO/END at or before POS, ignored (tabix warns once).
    pub ignored_end: Option<i64>,
}

/// Parses a line's sequence, start and end as htslib's `tbx_parse1`; None
/// when it has no sequence or start (tabix then reports the line and skips
/// it).
pub fn parse_line(conf: &Conf, line: &[u8]) -> Option<Interval> {
    let len = line.len();
    let kind = conf.preset & 0xffff;
    let mut iv = Interval { name: 0..0, beg: -1, end: -1, clamped: false, ignored_end: None };
    let mut have_name = false;
    let (mut b, mut id) = (0usize, 1i32);
    for i in 0..=len {
        let c = if i < len { line[i] } else { 0 };
        if c != b'\t' && c != 0 {
            continue;
        }
        if id == conf.sc {
            iv.name = b..i;
            have_name = true;
        } else if id == conf.bc {
            if kind == TBX_GAF {
                // the smallest and largest node ids of the path
                let mut s = b + 1;
                while s < i {
                    let (node, took) = strtoll0(&line[s..]);
                    if iv.beg == -1 {
                        iv.beg = node;
                        iv.end = node;
                    } else {
                        iv.beg = iv.beg.min(node);
                        iv.end = iv.end.max(node);
                    }
                    s += took + 1;
                }
            } else {
                let (v, took) = strtoll0(&line[b..]);
                iv.beg = v;
                if conf.bc <= conf.ec {
                    iv.end = iv.beg;
                }
                if took == 0 {
                    return None;
                }
                if conf.preset & TBX_UCSC == 0 {
                    iv.beg = iv.beg.wrapping_sub(1);
                } else if conf.bc <= conf.ec {
                    iv.end = iv.end.wrapping_add(1);
                }
                if iv.beg < 0 {
                    iv.clamped = true;
                    iv.beg = 0;
                }
                if iv.end < 1 {
                    iv.end = 1;
                }
            }
        } else if kind == TBX_GENERIC {
            if id == conf.ec {
                let (v, took) = strtoll0(&line[b..]);
                if took == 0 {
                    return None;
                }
                iv.end = v;
            }
        } else if kind == TBX_SAM {
            if id == 6 {
                // the CIGAR's M, D and N
                let mut l: i32 = 0;
                let mut s = b;
                while s < i {
                    let (x, took) = strtol10(&line[s..]);
                    let t = s + took;
                    let op = line.get(t).copied().unwrap_or(0).to_ascii_uppercase();
                    if matches!(op, b'M' | b'D' | b'N') {
                        l = l.wrapping_add(x as i32);
                    }
                    s = t + 1;
                }
                if l == 0 {
                    l = 1;
                }
                iv.end = iv.beg + l as i64;
            }
        } else if kind == TBX_VCF {
            if id == 4 {
                if b < i {
                    iv.end = iv.beg + (i - b) as i64;
                }
            } else if id == 8 {
                // INFO's END=
                let field = &line[b..i];
                let find = |pat: &[u8]| field.windows(pat.len()).position(|w| w == pat);
                let at = match find(b"END=") {
                    Some(0) => Some(4),
                    Some(_) => find(b";END=").map(|p| p + 5),
                    None => None,
                };
                if let Some(at) = at
                    && field.get(at) != Some(&b'.')
                {
                    // strtoll stops at the field's end (tabix puts a NUL there)
                    let (end, _) = strtoll0(&field[at..]);
                    if end <= iv.beg {
                        iv.ignored_end = Some(end);
                    } else {
                        iv.end = end;
                    }
                }
            }
        }
        b = i + 1;
        id += 1;
    }
    if !have_name || iv.beg < 0 || iv.end < 0 {
        return None;
    }
    Some(iv)
}

// ---------------------------------------------------------------------------
// reading BGZF text

/// BGZF blocks, in file order: inflated a batch at a time on all threads
/// (reading a whole file), or one at a time (queries).
struct Blocks<R> {
    r: R,
    /// file offset of the next block to read
    addr: u64,
    batch: usize,
    ready: VecDeque<(u64, u32, Vec<u8>)>,
    eof: bool,
    d: zflate::Decompressor,
}

impl<R: Read> Blocks<R> {
    fn next(&mut self) -> Result<Option<(u64, u32, Vec<u8>)>> {
        if self.ready.is_empty() && !self.eof {
            let mut raw = Vec::with_capacity(self.batch);
            while raw.len() < self.batch {
                let at = self.addr;
                match crate::bam::read_block(&mut self.r).map_err(|e| match e {
                    Error::Format(m) if m.starts_with("not BGZF") => Error::Format("not BGZF-compressed".into()),
                    e => e,
                })? {
                    Some(b) => {
                        self.addr += b.len() as u64;
                        raw.push((at, b));
                    }
                    None => {
                        self.eof = true;
                        break;
                    }
                }
            }
            if raw.len() == 1 {
                let (at, b) = raw.pop().expect("one block");
                let data = crate::bam::inflate_block(&mut self.d, &b)?;
                self.ready.push_back((at, b.len() as u32, data));
            } else {
                use rayon::prelude::*;
                let done = raw
                    .into_par_iter()
                    .map_init(zflate::Decompressor::new, |d, (at, b)| {
                        Ok((at, b.len() as u32, crate::bam::inflate_block(d, &b)?))
                    })
                    .collect::<Result<Vec<_>>>()?;
                self.ready.extend(done);
            }
        }
        Ok(self.ready.pop_front())
    }
}

/// The lines of a BGZF-compressed text file with their virtual offsets, as
/// htslib's `bgzf_getline` reads them: without the newline (and a `\r`
/// before it), and the offset just after each.
pub struct Lines<R> {
    blocks: Blocks<R>,
    /// the current block: address, compressed length, bytes
    cur: (u64, u32, Vec<u8>),
    pos: usize,
    /// bytes to skip in the next block (after a seek)
    skip: usize,
}

impl Lines<std::io::BufReader<std::fs::File>> {
    /// Opens a file for reading lines from its start (inflating ahead on
    /// all threads).
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        Ok(Lines::new(std::io::BufReader::with_capacity(1 << 20, std::fs::File::open(path)?), true))
    }
}

impl<R: Read> Lines<R> {
    /// Lines of `r`; with `ahead`, blocks are inflated in batches on all
    /// threads (for reading a whole file), else one at a time.
    pub fn new(r: R, ahead: bool) -> Self {
        Lines {
            blocks: Blocks { r, addr: 0, batch: if ahead { 64 } else { 1 }, ready: VecDeque::new(), eof: false, d: zflate::Decompressor::new() },
            cur: (0, 0, Vec::new()),
            pos: 0,
            skip: 0,
        }
    }

    /// The virtual offset where the next line starts (htslib's `bgzf_tell`).
    pub fn tell(&self) -> u64 {
        let (addr, clen, data) = &self.cur;
        if self.pos < data.len() {
            (addr << 16) | self.pos as u64
        } else if data.is_empty() && self.skip > 0 {
            (self.blocks.addr << 16) | self.skip as u64
        } else if data.is_empty() {
            self.blocks.addr << 16
        } else {
            (addr + *clen as u64) << 16
        }
    }

    /// The next line into `buf` (cleared first) and the virtual offset just
    /// after it, or None at the end of the file.
    pub fn next_line(&mut self, buf: &mut Vec<u8>) -> Result<Option<u64>> {
        buf.clear();
        let mut any = false;
        loop {
            if self.pos >= self.cur.2.len() {
                match self.blocks.next()? {
                    Some(b) => {
                        if b.2.is_empty() {
                            continue;
                        }
                        self.cur = b;
                        self.pos = std::mem::take(&mut self.skip).min(self.cur.2.len());
                        continue;
                    }
                    None => {
                        if !any {
                            return Ok(None);
                        }
                        break;
                    }
                }
            }
            let data = &self.cur.2[self.pos..];
            any = true;
            match memchr(b'\n', data) {
                Some(j) => {
                    buf.extend_from_slice(&data[..j]);
                    self.pos += j + 1;
                    break;
                }
                None => {
                    buf.extend_from_slice(data);
                    self.pos = self.cur.2.len();
                }
            }
        }
        if buf.last() == Some(&b'\r') {
            buf.pop();
        }
        Ok(Some(self.tell()))
    }
}

impl<R: Read + Seek> Lines<R> {
    /// Moves to virtual offset `voffset`: the next line starts there.
    pub fn seek(&mut self, voffset: u64) -> Result<()> {
        self.blocks.r.seek(SeekFrom::Start(voffset >> 16))?;
        self.blocks.addr = voffset >> 16;
        self.blocks.ready.clear();
        self.blocks.eof = false;
        self.cur = (0, 0, Vec::new());
        self.pos = 0;
        self.skip = (voffset & 0xffff) as usize;
        Ok(())
    }
}

fn memchr(c: u8, b: &[u8]) -> Option<usize> {
    b.iter().position(|&x| x == c)
}

/// Whether the file is BGZF-compressed (tabix refuses others: "the
/// compression of FILE is not BGZF").
pub fn is_bgzf(path: impl AsRef<Path>) -> Result<bool> {
    let mut h = [0u8; 18];
    let mut f = std::fs::File::open(path)?;
    let mut got = 0;
    while got < 18 {
        match f.read(&mut h[got..])? {
            0 => return Ok(false),
            k => got += k,
        }
    }
    Ok(h[0] == 0x1f && h[1] == 0x8b && h[3] & 4 != 0 && &h[12..16] == b"BC\x02\x00")
}

// ---------------------------------------------------------------------------
// indexing

/// What [`build`] reports as it goes, for the caller to log (tabix prints
/// them as warnings and errors and goes on).
#[derive(Clone, Debug)]
pub enum Note {
    /// A line that does not parse (skipped): the line.
    Unparsed(Vec<u8>),
    /// A start of 0 or less (taken as 1): first such line only.
    Clamped,
    /// A VCF INFO/END at or before POS (ignored): first such line only;
    /// the END, the sequence and the 0-based start.
    IgnoredEnd(i64, Vec<u8>, i64),
}

/// The CSI depth tabix gives an index: enough levels below `min_shift`
/// for positions up to 2^31, then more for references up to `max_len`
/// (from `##contig` or `@SQ` headers; 100 Gb when there are none).
fn tabix_depth(min_shift: u32, max_len: i64) -> u32 {
    let mut n = (31 - min_shift as i64 + 2).max(0) as u32 / 3;
    let mut s = 1i64.checked_shl(min_shift + 3 * n).unwrap_or(i64::MAX);
    let max_len = max_len + 256;
    while max_len > s {
        n += 1;
        s = s.checked_shl(3).unwrap_or(i64::MAX);
    }
    n
}

/// A `##contig=<...length=N>` (VCF) or `@SQ ... LN:N` (SAM) header's length.
fn header_len(conf: &Conf, line: &[u8]) -> Option<i64> {
    let find = |hay: &[u8], pat: &[u8]| hay.windows(pat.len()).position(|w| w == pat);
    if conf.preset == TBX_VCF && line.starts_with(b"##contig") {
        let at = 8 + find(&line[8..], b"length")? + 6;
        let mut i = at;
        while i < line.len() && (line[i] == b' ' || line[i] == b'=') {
            i += 1;
        }
        Some(strtol10(&line[i..]).0)
    } else if conf.preset == TBX_SAM && line.starts_with(b"@SQ") {
        let at = 3 + find(&line[3..], b"\tLN:")? + 4;
        Some(strtol10(&line[at..]).0)
    } else {
        None
    }
}

/// Indexes a BGZF-compressed text file as `tabix` does: a TBI index when
/// `min_shift` is 0 (or less), else CSI with that `min_shift`. `note` gets
/// lines tabix would warn about. Errors as tabix's: lines out of order,
/// a sequence whose lines are not together, positions past 2^29 in a TBI
/// (use CSI).
pub fn build(path: impl AsRef<Path>, conf: Conf, min_shift: i32, note: impl FnMut(Note)) -> Result<Index> {
    build_from(Lines::open(path)?, conf, min_shift, note)
}

/// [`build`] from a line reader at the start of the file.
pub fn build_from<R: Read>(mut lines: Lines<R>, conf: Conf, min_shift: i32, mut note: impl FnMut(Note)) -> Result<Index> {
    let csi = min_shift > 0;
    let mut names: Vec<Vec<u8>> = Vec::new();
    let mut ids: HashMap<Vec<u8>, i32> = HashMap::new();
    let mut b: Option<Builder> = None;
    let (mut lineno, mut last_off, mut max_len) = (0i64, 0u64, 0i64);
    let (mut clamped, mut ignored) = (false, false);
    let mut line = Vec::new();
    let new_builder = |last_off: u64, max_len: i64| {
        if csi {
            let ms = min_shift as u32;
            let depth = tabix_depth(ms, if max_len == 0 { 100 << 30 } else { max_len });
            Builder::new(Format::Csi, 0, last_off, ms, depth)
        } else {
            Builder::new(Format::Tbi, 0, last_off, hts_index::BAI_MIN_SHIFT, hts_index::BAI_DEPTH)
        }
    };
    while let Some(off) = lines.next_line(&mut line)? {
        lineno += 1;
        let meta = line.first().map(|&c| c as i32) == Some(conf.meta_char);
        if meta
            && csi
            && let Some(l) = header_len(&conf, &line)
        {
            max_len = max_len.max(l);
        }
        if lineno <= conf.line_skip as i64 || meta {
            last_off = off;
            continue;
        }
        let bld = b.get_or_insert_with(|| new_builder(last_off, max_len));
        let Some(iv) = parse_line(&conf, &line) else {
            note(Note::Unparsed(line.clone()));
            continue;
        };
        if iv.clamped && !clamped {
            clamped = true;
            note(Note::Clamped);
        }
        let name = &line[iv.name.clone()];
        if let Some(e) = iv.ignored_end
            && !ignored
        {
            ignored = true;
            note(Note::IgnoredEnd(e, name.to_vec(), iv.beg));
        }
        // C strings: a name ends at a NUL
        let name = &name[..memchr(0, name).unwrap_or(name.len())];
        let tid = if conf.preset & 0xffff == TBX_GAF {
            0
        } else {
            match ids.get(name) {
                Some(&t) => t,
                None => {
                    let t = names.len() as i32;
                    ids.insert(name.to_vec(), t);
                    names.push(name.to_vec());
                    t
                }
            }
        };
        bld.push(tid, iv.beg, iv.end, off, true)?;
    }
    let mut bld = b.unwrap_or_else(|| new_builder(last_off, 0));
    let mut meta = conf.to_bytes().to_vec();
    let l_nm: usize = names.iter().map(|n| n.len() + 1).sum();
    meta.extend_from_slice(&(l_nm as u32).to_le_bytes());
    for n in &names {
        meta.extend_from_slice(n);
        meta.push(0);
    }
    bld.set_meta(meta);
    bld.finish(lines.tell())
}

// ---------------------------------------------------------------------------
// querying

/// A tabix index with its configuration and sequence names.
#[derive(Clone, Debug)]
pub struct Tabix {
    /// The index.
    pub index: Index,
    /// How lines were parsed.
    pub conf: Conf,
    /// Sequence names, by index.
    pub names: Vec<String>,
    ids: HashMap<String, usize>,
}

/// What to read for a region, from [`Tabix::query`].
#[derive(Clone, Debug)]
pub enum Query {
    /// Lines on sequence `tid` overlapping `beg..end`, from these chunks.
    Region {
        /// Sequence index.
        tid: i32,
        /// Start, 0-based.
        beg: i64,
        /// End, exclusive.
        end: i64,
        /// Virtual offset ranges to read.
        chunks: Vec<(u64, u64)>,
    },
    /// Every line from this virtual offset to the end (`.`; 0 means "from
    /// where the reader is", as htslib does not seek then).
    Rest(u64),
}

impl Tabix {
    /// Loads the index of `path` (FILE.csi, then FILE.tbi, as tabix looks).
    pub fn load(path: impl AsRef<Path>) -> Result<Self> {
        let Some(p) = hts_index::locate(path.as_ref(), Format::Tbi) else {
            return Err(Error::Io(std::io::Error::new(
                std::io::ErrorKind::NotFound,
                format!("no index for {} (.tbi or .csi)", path.as_ref().display()),
            )));
        };
        Self::from_index(Index::read(p)?)
    }

    /// The configuration and names from an index's meta data.
    pub fn from_index(index: Index) -> Result<Self> {
        let m = &index.meta;
        if m.len() < 28 {
            return fmt_err("index has no tabix configuration (is it a BAM index?)");
        }
        let i32_at = |k: usize| i32::from_le_bytes(m[4 * k..4 * k + 4].try_into().expect("4 bytes"));
        let conf = Conf { preset: i32_at(0), sc: i32_at(1), bc: i32_at(2), ec: i32_at(3), meta_char: i32_at(4), line_skip: i32_at(5) };
        let l_nm = i32_at(6) as usize;
        let nm = m.get(28..28 + l_nm).ok_or_else(|| Error::Format("index's sequence names truncated".into()))?;
        // each name ends in a NUL: the split leaves an empty piece after the last
        let mut names: Vec<String> = nm.split(|&c| c == 0).map(|n| String::from_utf8_lossy(n).into_owned()).collect();
        names.pop();
        let mut ids = HashMap::new();
        for (i, n) in names.iter().enumerate() {
            ids.entry(n.clone()).or_insert(i);
        }
        Ok(Tabix { index, conf, names, ids })
    }

    /// The index of sequence `name`.
    pub fn name2id(&self, name: &str) -> Option<usize> {
        self.ids.get(name).copied()
    }

    /// What tabix reads for `region` (`chr`, `chr:FROM-TO`, ..., or `.`),
    /// or None where it makes no iterator (an invalid region or an unknown
    /// sequence: tabix skips it silently).
    pub fn query(&self, region: &str) -> Option<Query> {
        if region == "." {
            return self.index.start_offset().map(Query::Rest);
        }
        if region == "*" {
            return self.index.unplaced_offset().map(Query::Rest);
        }
        let (tid, beg, end) = hts_index::parse_region(region, &|s| self.name2id(s)).ok()?;
        let beg = beg.max(0);
        let chunks = self.index.query(tid, beg, end)?;
        Some(Query::Region { tid, beg, end, chunks })
    }

    /// Reads the lines of a query as htslib's iterator does, giving each to
    /// `each` with its sequence index, start and end (false stops). Lines
    /// that do not parse, or name a sequence the index does not know, are
    /// errors (tabix: "Reading FILE failed").
    pub fn read<R: Read + Seek>(&self, lines: &mut Lines<R>, q: &Query, mut each: impl FnMut(&[u8], i32, i64, i64) -> Result<bool>) -> Result<()> {
        let mut line = Vec::new();
        let parse = |line: &[u8]| -> Result<(i32, i64, i64)> {
            let bad = || Error::Format(format!("line does not parse: {}", String::from_utf8_lossy(line)));
            let iv = parse_line(&self.conf, line).ok_or_else(bad)?;
            let name = &line[iv.name.clone()];
            let name = &name[..memchr(0, name).unwrap_or(name.len())];
            let tid = if self.conf.preset & 0xffff == TBX_GAF {
                0
            } else {
                std::str::from_utf8(name).ok().and_then(|n| self.name2id(n)).ok_or_else(bad)? as i32
            };
            Ok((tid, iv.beg, iv.end))
        };
        match q {
            Query::Rest(off) => {
                if *off != 0 {
                    lines.seek(*off)?;
                }
                while lines.next_line(&mut line)?.is_some() {
                    let (t, b, e) = parse(&line)?;
                    if !each(&line, t, b, e)? {
                        break;
                    }
                }
            }
            Query::Region { tid, beg, end, chunks } => {
                'chunks: for &(u, v) in chunks {
                    lines.seek(u)?;
                    loop {
                        let Some(at) = lines.next_line(&mut line)? else { break 'chunks };
                        let (t, b, e) = parse(&line)?;
                        if t != *tid || b >= *end {
                            break 'chunks;
                        }
                        if e > *beg && *end > b && !each(&line, t, b, e)? {
                            break 'chunks;
                        }
                        if at >= v {
                            break;
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

/// A list of regions from a file, as htslib's `regidx` reads it for
/// `tabix -R` and `-T`: BED (0-based) when the name ends in `.bed`,
/// `.bed.gz` or `.bed.bgz`, else `chr`, `chr POS` or `chr BEG END`
/// (1-based, inclusive; for `.vcf` and `.vcf.gz` names the end is the
/// start). Reading stops at the first empty line, as htslib's does.
#[derive(Clone, Debug, Default)]
pub struct RegionList {
    /// Sequence names in order of first appearance, each with its regions
    /// (0-based, inclusive ends), sorted by start (longer first).
    pub seqs: Vec<(String, Vec<(i64, i64)>)>,
}

/// regidx's largest coordinate.
const REGIDX_MAX: i64 = 1 << 35;

impl RegionList {
    /// Reads a regions file (plain or gzip-compressed).
    pub fn read(path: &str) -> Result<Self> {
        let raw = std::fs::read(path)?;
        let text = if raw.starts_with(&[0x1f, 0x8b]) {
            let mut t = Vec::new();
            flate2::read::MultiGzDecoder::new(&raw[..]).read_to_end(&mut t)?;
            t
        } else {
            raw
        };
        let lower = path.to_ascii_lowercase();
        let bed = [".bed", ".bed.gz", ".bed.bgz"].iter().any(|e| lower.ends_with(e));
        let vcf = [".vcf", ".vcf.gz"].iter().any(|e| lower.ends_with(e));
        let mut list = RegionList::default();
        let mut index: HashMap<String, usize> = HashMap::new();
        for raw_line in text.split(|&c| c == b'\n') {
            let line = raw_line.strip_suffix(b"\r").unwrap_or(raw_line);
            if line.is_empty() {
                break;
            }
            let Some((name, beg, end)) = Self::parse(line, bed, vcf)? else { continue };
            let (beg, end) = (beg.clamp(0, REGIDX_MAX), end.clamp(0, REGIDX_MAX));
            let i = *index.entry(name.clone()).or_insert_with(|| {
                list.seqs.push((name, Vec::new()));
                list.seqs.len() - 1
            });
            list.seqs[i].1.push((beg, end));
        }
        for (_, r) in &mut list.seqs {
            // by start, longer first (stable: file order among equals)
            r.sort_by(|a, b| a.0.cmp(&b.0).then(b.1.cmp(&a.1)));
        }
        Ok(list)
    }

    fn parse(line: &[u8], bed: bool, vcf: bool) -> Result<Option<(String, i64, i64)>> {
        let mut s = 0;
        while s < line.len() && is_space(line[s]) {
            s += 1;
        }
        if s == line.len() || line[s] == b'#' {
            return Ok(None);
        }
        let mut e = s;
        while e < line.len() && !is_space(line[e]) {
            e += 1;
        }
        let name = String::from_utf8_lossy(&line[s..e]).into_owned();
        if e == line.len() {
            return Ok(Some((name, 0, REGIDX_MAX)));
        }
        let bad = || Error::Format(format!("could not parse regions line: {}", String::from_utf8_lossy(line)));
        let (beg, at) = hts_index::parse_decimal(line, e + 1, false);
        if at == e + 1 {
            return Err(bad());
        }
        if bed {
            let (end, at2) = hts_index::parse_decimal(line, at + 1, false);
            if at2 == at + 1 {
                return Err(bad());
            }
            return Ok(Some((name, beg, end - 1)));
        }
        if beg == 0 {
            return Err(bad());
        }
        let beg = beg - 1;
        let end = if at >= line.len() || at + 1 >= line.len() {
            beg
        } else {
            let (end, at2) = hts_index::parse_decimal(line, at + 1, false);
            if at2 == at + 1 || (at2 < line.len() && !is_space(line[at2])) {
                beg
            } else if end == 0 {
                return Err(bad());
            } else {
                end - 1
            }
        };
        Ok(Some((name, beg, if vcf { beg } else { end })))
    }

    /// The regions as tabix queries them for `-R`: `chr:BEG-END` (1-based),
    /// sequence by sequence.
    pub fn as_regions(&self) -> Vec<String> {
        self.seqs.iter().flat_map(|(n, r)| r.iter().map(move |&(b, e)| format!("{n}:{}-{}", b + 1, e + 1))).collect()
    }

    /// Whether `beg..=end` (0-based) on `name` overlaps a region (for `-T`).
    pub fn overlaps(&self, name: &str, beg: i64, end: i64) -> bool {
        self.seqs.iter().find(|(n, _)| n == name).is_some_and(|(_, r)| r.iter().any(|&(b, e)| b <= end && beg <= e))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strtoll_as_c() {
        assert_eq!(strtoll0(b"123\tx"), (123, 3));
        assert_eq!(strtoll0(b"\t\t42"), (42, 4));
        assert_eq!(strtoll0(b"010"), (8, 3));
        assert_eq!(strtoll0(b"0x1f"), (31, 4));
        assert_eq!(strtoll0(b"0x"), (0, 1));
        assert_eq!(strtoll0(b"09"), (0, 1));
        assert_eq!(strtoll0(b"-5"), (-5, 2));
        assert_eq!(strtoll0(b"x"), (0, 0));
        assert_eq!(strtoll0(b"99999999999999999999"), (i64::MAX, 20));
    }

    #[test]
    fn lines_parse_as_tabix() {
        let p = |c: &Conf, l: &str| parse_line(c, l.as_bytes()).map(|i| (l[i.name.clone()].to_string(), i.beg, i.end));
        assert_eq!(p(&Conf::GFF, "chr1\tx\tgene\t100\t200\t.\t+\t.\tID=a"), Some(("chr1".into(), 99, 200)));
        assert_eq!(p(&Conf::BED, "chr1\t100\t200"), Some(("chr1".into(), 100, 200)));
        assert_eq!(p(&Conf::BED, "chr1\t100"), Some(("chr1".into(), 100, 101)));
        assert_eq!(p(&Conf::VCF, "1\t100\t.\tACG\tA\t.\t.\t."), Some(("1".into(), 99, 102)));
        assert_eq!(p(&Conf::VCF, "1\t100\t.\tA\t<DEL>\t.\t.\tSVTYPE=DEL;END=500"), Some(("1".into(), 99, 500)));
        assert_eq!(p(&Conf::VCF, "1\t100\t.\tA\t<DEL>\t.\t.\tEND=50"), Some(("1".into(), 99, 100)));
        assert_eq!(p(&Conf::SAM, "r\t0\tchr2\t10\t60\t5M2I3D4N1X\t*\t0\t0\tACGT\t*"), Some(("chr2".into(), 9, 21)));
        assert_eq!(p(&Conf::SAM, "r\t4\tchr2\t10\t0\t*\t*\t0\t0\tACGT\t*"), Some(("chr2".into(), 9, 10)));
        assert_eq!(p(&Conf::GFF, "chr1\tx"), None);
        assert_eq!(p(&Conf::GFF, "chr1\tx\tgene\tabc\t200"), None);
        assert_eq!(p(&Conf::GFF, "chr1\tx\tgene\t0\t200"), Some(("chr1".into(), 0, 200)));
    }

    #[test]
    fn depth_as_tabix() {
        assert_eq!(tabix_depth(14, 100 << 30), 8);
        assert_eq!(tabix_depth(14, 249_250_621), 6);
    }
}
