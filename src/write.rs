//! CRAM 3.1 and 3.0 writing.
//!
//! [`encode`] turns a batch of [`Record`]s into one container (one slice)
//! without touching shared state, so batches can be encoded on many
//! threads; [`Writer`] then writes them in order, numbering records and
//! building the `.crai` index as it goes. For whole files, [`Encoder`]
//! learns from the first container which codecs suit each block and tries
//! only those afterwards, which is several times faster.
//!
//! Mapped reads are stored as differences from the reference, which must
//! be given. Every data series has its own external block, compressed
//! with the smallest of the version's codecs: for CRAM 3.1, rANS Nx16
//! (with bit-packing, run-length coding and byte lanes) and gzip, and the
//! name tokeniser for read names; for CRAM 3.0, rANS 4x8, gzip and bzip2.
//! Mates in the same slice are attached (their mate fields left for the
//! decoder to fill in) only when it rebuilds them exactly; everything else
//! is stored as it is, so files decode to exactly the records written: MD
//! and NM are dropped only when a decoder will regenerate them
//! identically, and otherwise kept (or, when a read had none, marked with
//! htslib's `cF` tag so that none are added).
//!
//! ```no_run
//! use mmst::{Fasta, Source, Want};
//! use mmst::write::{Encoder, Options, Writer};
//!
//! let mut input = mmst::open("in.bam")?;
//! let header = input.header().clone();
//! let fasta = Fasta::open("ref.fa")?;
//! let mut w = Writer::new(std::fs::File::create("out.cram")?, &header)?;
//! // learn from the first chunk, then encode the rest on all threads
//! let mut enc = Encoder::new(Options::default());
//! let want = Want::all();
//! let mut first = mmst::Records::new();
//! if let Some(c) = input.next_chunk(&want)? {
//!     mmst::AnyReader::decode(&c, &want, &Default::default(), &mut first)?;
//!     w.write(enc.learn(&first, &header, Some(&fasta))?)?;
//! }
//! mmst::par::for_each_container_with(&mut input, 16, &want, &Default::default(),
//!     |_, recs| enc.encode(recs, &header, Some(&fasta)),
//!     |c| w.write(c).is_ok())?;
//! let index = w.finish()?;
//! index.write("out.cram.crai")?;
//! # Ok::<(), mmst::Error>(())
//! ```

use crate::cram::{Record, SamHeader, Tags, ds, tag_key};
use crate::error::{Error, Result, fmt_err};
use crate::index::{Crai, CraiEntry};
use crate::io::{put_itf8, put_ltf8};
use crate::reference::Reference;
use std::collections::HashMap;
use std::io::Write;

/// How to write: CRAM 3.1 (default, as samtools since 1.22) or 3.0, and
/// how hard to compress.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Options {
    /// Minor version: 1 (CRAM 3.1: rANS Nx16 and the name tokeniser) or 0
    /// (CRAM 3.0: rANS 4x8, gzip, bzip2; readable by older tools).
    pub minor: u8,
    /// gzip level tried alongside rANS; from 7, bzip2 is tried too (slow).
    pub level: u32,
}

impl Default for Options {
    fn default() -> Self {
        Options { minor: 1, level: 5 }
    }
}

/// Content ID of a data series' external block.
fn sid(s: usize) -> i32 {
    s as i32 + 1
}

/// A container ready to write: its blocks, and what the writer needs to
/// number records and index it.
pub struct Encoded {
    ref_id: i32,
    start: i64,
    span: i64,
    n_records: usize,
    bases: u64,
    comp_header: Vec<u8>,
    slice_blocks: Vec<u8>,
    n_slice_blocks: usize,
    content_ids: Vec<i32>,
    md5: [u8; 16],
    /// (reference, start, span) per reference, for the index
    spans: Vec<(i32, i64, i64)>,
}

/// Appends a block: header, data and CRC32.
fn block(out: &mut Vec<u8>, method: u8, ctype: u8, id: i32, raw: usize, data: &[u8]) {
    let at = out.len();
    out.push(method);
    out.push(ctype);
    put_itf8(out, id);
    put_itf8(out, data.len() as i32);
    put_itf8(out, raw as i32);
    out.extend_from_slice(data);
    let mut crc = flate2::Crc::new();
    crc.update(&out[at..]);
    out.extend_from_slice(&crc.sum().to_le_bytes());
}

/// A codec to try: CRAM method and its settings.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Codec {
    Gzip,
    Bzip2,
    Rans4x8(u8),
    /// order, bit-pack, run-length
    RansNx16(u8, bool, bool),
    /// the name tokeniser (read names, CRAM 3.1)
    Tok3,
}

impl Codec {
    fn method(self) -> u8 {
        match self {
            Codec::Gzip => 1,
            Codec::Bzip2 => 2,
            Codec::Rans4x8(_) => 4,
            Codec::RansNx16(..) => 5,
            Codec::Tok3 => 8,
        }
    }

    /// None if the codec cannot code this data (tok3: too many tokens).
    fn run(self, data: &[u8], level: u32) -> Option<Vec<u8>> {
        Some(match self {
            Codec::Gzip => {
                let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(level.min(9)));
                gz.write_all(data).expect("writing to memory");
                gz.finish().expect("writing to memory")
            }
            Codec::Bzip2 => {
                let mut bz = bzip2::write::BzEncoder::new(Vec::new(), bzip2::Compression::new(9));
                bz.write_all(data).expect("writing to memory");
                bz.finish().expect("writing to memory")
            }
            Codec::Rans4x8(o) => crate::rans::encode_4x8(data, o),
            Codec::RansNx16(o, p, r) => crate::rans_nx16::encode_nx16(data, o, p, r),
            Codec::Tok3 => crate::tok3::encode(&split_names(data))?,
        })
    }
}

/// Codecs learned from one container by [`Encoder::learn`]: those within
/// 2% of the best there, best first, per block (data series or tag) and
/// per token stream of the read names.
#[derive(Debug, Default)]
struct Learned {
    blocks: HashMap<u64, Vec<Codec>>,
    names: HashMap<u32, Vec<crate::tok3::Stream>>,
}

/// NUL-terminated names.
fn split_names(data: &[u8]) -> Vec<&[u8]> {
    data.strip_suffix(&[0]).unwrap_or(data).split(|&b| b == 0).collect()
}

/// Read names with the name tokeniser, each token stream coded as learned
/// (or learning, or trying the codings that suit it).
fn tok3_names(data: &[u8], mode: &mut Mode) -> Option<Vec<u8>> {
    use crate::tok3::{candidates, smallest};
    let names = split_names(data);
    match mode {
        Mode::Learn(l) => crate::tok3::encode_with(&names, &mut |id, s, words| {
            let (out, mut sizes) = smallest(s, &candidates(s, words));
            sizes.sort_by_key(|x| x.1);
            let best = sizes[0].1;
            l.names.insert(id, sizes.iter().take_while(|x| x.1 * 100 <= best * 102).take(2).map(|x| x.0).collect());
            out
        }),
        Mode::Use(l) => crate::tok3::encode_with(&names, &mut |id, s, words| match l.names.get(&id) {
            Some(cs) => smallest(s, cs).0,
            None => smallest(s, &candidates(s, words)).0,
        }),
        Mode::Sample => crate::tok3::encode(&names),
    }
}

/// How [`compress`] chooses: rank the codecs on a sample, try them all in
/// full and remember the best, or use what was remembered.
enum Mode<'a> {
    Sample,
    Learn(&'a mut Learned),
    Use(&'a Learned),
}

/// The codecs worth trying on `data` (or a sample of it): bit-packing
/// only for at most 16 distinct bytes, run-length coding only when runs
/// cover a fair share of it, order 1 only when there is enough data to
/// pay for its tables.
fn candidates(data: &[u8], o: &Options) -> Vec<Codec> {
    let mut v = Vec::with_capacity(9);
    if o.minor >= 1 {
        let h = crate::rans_nx16::histogram(data);
        let distinct = h.iter().filter(|&&c| c > 0).count();
        let mut runs = 1usize;
        for w in data.windows(2) {
            runs += usize::from(w[0] != w[1]);
        }
        let pack = (2..=16).contains(&distinct);
        let rle = data.len() - runs > data.len() / 8;
        let o1 = data.len() >= 1024;
        v.push(Codec::RansNx16(0, false, false));
        if o1 {
            v.push(Codec::RansNx16(1, false, false));
        }
        if pack {
            v.push(Codec::RansNx16(0, true, false));
            if o1 {
                v.push(Codec::RansNx16(1, true, false));
            }
        }
        if rle {
            v.push(Codec::RansNx16(0, false, true));
            if o1 {
                v.push(Codec::RansNx16(1, false, true));
            }
            if pack {
                v.push(Codec::RansNx16(0, true, true));
            }
        }
    } else {
        v.extend([Codec::Rans4x8(0), Codec::Rans4x8(1)]);
    }
    v.push(Codec::Gzip);
    // bzip2 is slow: CRAM 3.0 tries it from level 5 (it has no run-length
    // rANS for quantised qualities), CRAM 3.1 from level 7
    let bz_level = if o.minor >= 1 { 7 } else { 5 };
    if o.level >= bz_level && data.len() >= 4096 {
        v.push(Codec::Bzip2);
    }
    v
}

/// Compresses one block with the smallest of the codecs for this CRAM
/// version (read names also with the name tokeniser in 3.1). The winner
/// depends on the data (binned Illumina qualities favour order-1 rANS,
/// quantised PacBio qualities order-1 with run-length coding, soft clips
/// gzip). Trying every codec in full on every block costs several times
/// the encoding itself, so [`Encoder`] tries them all on its first
/// container only and later uses the codecs that came close there. Without
/// that (or for blocks the first container lacked), blocks over 128 KiB
/// rank the codecs on a sample of four pieces spread through the block,
/// and only those within 4% of the best there are run in full.
fn compress(data: &[u8], o: &Options, key: u64, names: bool, mode: &mut Mode) -> (u8, Vec<u8>) {
    if data.len() < 32 {
        return (0, data.to_vec());
    }
    let all = || {
        let mut v = candidates(data, o);
        if names && o.minor >= 1 {
            v.push(Codec::Tok3);
        }
        v
    };
    let full: Vec<Codec> = match mode {
        Mode::Use(l) if l.blocks.contains_key(&key) => l.blocks[&key].clone(),
        Mode::Learn(_) => all(),
        _ => {
            const PIECE: usize = 32 << 10;
            if data.len() > 8 * PIECE {
                let mut sample = Vec::with_capacity(4 * PIECE);
                for k in 0..4 {
                    let at = k * (data.len() - PIECE) / 3;
                    sample.extend_from_slice(&data[at..at + PIECE]);
                }
                let sized: Vec<(Codec, usize)> = candidates(&sample, o)
                    .into_iter()
                    .filter_map(|c| c.run(&sample, o.level).map(|x| (c, x.len())))
                    .collect();
                let min = sized.iter().map(|x| x.1).min().expect("a codec");
                let mut v: Vec<Codec> = sized.into_iter().filter(|x| x.1 * 100 <= min * 104).map(|x| x.0).collect();
                // names cannot be sampled (tokens refer to earlier names)
                if names && o.minor >= 1 {
                    v.push(Codec::Tok3);
                }
                v
            } else {
                all()
            }
        }
    };
    let mut sized: Vec<(Codec, Vec<u8>)> = Vec::with_capacity(full.len());
    for c in full {
        let out = if c == Codec::Tok3 { tok3_names(data, mode) } else { c.run(data, o.level) };
        if let Some(x) = out {
            sized.push((c, x));
        }
    }
    sized.sort_by_key(|x| x.1.len());
    if let Mode::Learn(l) = mode
        && let Some(best) = sized.first().map(|x| x.1.len())
    {
        let keep = sized.iter().take_while(|x| x.1.len() * 100 <= best * 102).take(2).map(|x| x.0).collect();
        l.blocks.insert(key, keep);
    }
    match sized.into_iter().next() {
        Some((c, out)) if out.len() < data.len() => (c.method(), out),
        _ => (0, data.to_vec()),
    }
}

/// Byte streams of the external blocks, by content ID.
#[derive(Default)]
struct Streams {
    blocks: HashMap<i32, Vec<u8>>,
}

impl Streams {
    fn int(&mut self, s: usize, v: i32) {
        put_itf8(self.blocks.entry(sid(s)).or_default(), v);
    }
    fn byte(&mut self, s: usize, v: u8) {
        self.blocks.entry(sid(s)).or_default().push(v);
    }
    fn bytes(&mut self, s: usize, v: &[u8]) {
        self.blocks.entry(sid(s)).or_default().extend_from_slice(v);
    }
    /// Bytes ended by a tab (ByteArrayStop).
    fn stop(&mut self, s: usize, v: &[u8]) {
        let b = self.blocks.entry(sid(s)).or_default();
        b.extend_from_slice(v);
        b.push(b'\t');
    }
}

/// Default substitution matrix codes: `SUB[ref][read]` (A, C, G, T, N).
fn sub_code(r: u8, b: u8) -> Option<u8> {
    const ORDER: &[u8; 5] = b"ACGTN";
    let ri = ORDER.iter().position(|&x| x == r)?;
    let alts: Vec<u8> = ORDER.iter().copied().filter(|&x| x != r).collect();
    alts.iter().position(|&x| x == b).map(|i| i as u8).filter(|_| ri < 5)
}

/// What a decoder regenerates for MD and NM from the features of a read
/// (htslib's rules), to see whether the stored tags can be dropped.
#[derive(Default)]
struct MdNm {
    md: Vec<u8>,
    dist: i64,
    nm: i64,
}

impl MdNm {
    fn mismatch(&mut self, refc: u8) {
        crate::sam::num(&mut self.md, self.dist);
        self.md.push(refc);
        self.dist = 0;
        self.nm += 1;
    }
    fn matches(&mut self, refs: &[u8]) {
        for &b in refs {
            if b == b'N' {
                self.mismatch(b'N');
            } else {
                self.dist += 1;
            }
        }
    }
    fn deletion(&mut self, refs: &[u8]) {
        crate::sam::num(&mut self.md, self.dist);
        self.md.push(b'^');
        self.md.extend_from_slice(refs);
        self.dist = 0;
        self.nm += refs.len() as i64;
    }
    fn finish(mut self) -> (Vec<u8>, i64) {
        crate::sam::num(&mut self.md, self.dist);
        (self.md, self.nm)
    }
}

/// Reference bases for a slice: 1-based `start..` of one sequence.
struct Window {
    bases: std::sync::Arc<Vec<u8>>,
    start: i64,
}

impl Window {
    fn at(&self, p: i64) -> Option<u8> {
        usize::try_from(p - self.start).ok().and_then(|i| self.bases.get(i)).copied()
    }
    fn range(&self, p: i64, n: i64) -> Option<&[u8]> {
        let i = usize::try_from(p - self.start).ok()?;
        self.bases.get(i..i + n as usize)
    }
}

/// One read feature: (1-based read position, code, payload).
enum Feat<'a> {
    Sub(u8),
    Base(u8, u8),
    /// bases (empty for reads stored without bases) and length
    Ins(&'a [u8], usize),
    Soft(&'a [u8], usize),
    Del(i32),
    Skip(i32),
    Hard(i32),
    Pad(i32),
}

/// Pairs of primary mates in the slice whose mate fields a decoder can
/// rebuild exactly (htslib's `cram_decode_slice_xref`): for each record the
/// number of records to its downstream mate (-1: none), and whether it is
/// itself such a mate. Only those mates are stored without their mate
/// fields, which take much space in coordinate-sorted Hi-C.
fn mate_links(recs: &[Record]) -> (Vec<i32>, Vec<bool>) {
    let n = recs.len();
    let (mut nf, mut down) = (vec![-1i32; n], vec![false; n]);
    let mut open: HashMap<&[u8], usize> = HashMap::new();
    for (k, r) in recs.iter().enumerate() {
        if r.flag & 0x1 == 0 || r.flag & 0x900 != 0 || r.name.is_empty() {
            continue;
        }
        match open.remove(r.name.as_slice()) {
            Some(i) if rebuilds(&recs[i], r) && rebuilds(r, &recs[i]) => {
                nf[i] = (k - i - 1) as i32;
                down[k] = true;
            }
            Some(_) => {}
            None => {
                open.insert(&r.name, k);
            }
        }
    }
    (nf, down)
}

/// Would a decoder rebuild `r`'s flag, mate fields and template length
/// from `r` and its attached mate `m`?
fn rebuilds(r: &Record, m: &Record) -> bool {
    let end = |x: &Record| if x.flag & 4 == 0 { (x.pos + x.ref_len() - 1).max(x.pos) } else { x.pos };
    let aleft = r.pos.min(m.pos);
    let left_cnt = usize::from(r.pos == aleft) + usize::from(m.pos == aleft);
    let tlen = end(r).max(end(m)) - aleft + 1;
    let same_ref = r.ref_id != -1 && r.ref_id == m.ref_id;
    let mut t = if !same_ref {
        0
    } else if r.pos == aleft && (left_cnt == 1 || r.flag & 0x40 != 0) {
        tlen
    } else {
        -tlen
    };
    let mut flag = r.flag | 0x1;
    if m.flag & 0x4 != 0 {
        flag |= 0x8;
        t = 0;
    }
    if r.flag & 0x4 != 0 {
        t = 0;
    }
    if m.flag & 0x10 != 0 {
        flag |= 0x20;
    }
    flag == r.flag && r.mate_pos == m.pos && r.mate_ref == m.ref_id && r.tlen == t
}

/// Encodes records into one container. Mapped reads need `reference`.
/// Each block's codec is chosen on its own (see [`Encoder`] for files).
pub fn encode(recs: &[Record], header: &SamHeader, reference: Option<&dyn Reference>, o: &Options) -> Result<Encoded> {
    encode_with(recs, header, reference, o, &mut Mode::Sample)
}

/// Encodes the containers of a file: learns from the first container which
/// codecs suit each data series and tag ([`Encoder::learn`]), and tries
/// only those on later containers ([`Encoder::encode`], callable from many
/// threads). The output is the same whatever the number of threads.
///
/// ```no_run
/// # fn demo(first: &[mmst::Record], rest: &[Vec<mmst::Record>], h: &mmst::SamHeader, fa: &mmst::Fasta) -> mmst::Result<()> {
/// use mmst::write::{Encoder, Options, Writer};
/// let mut w = Writer::new(std::fs::File::create("out.cram")?, h)?;
/// let mut enc = Encoder::new(Options::default());
/// w.write(enc.learn(first, h, Some(fa))?)?;
/// for recs in rest {
///     w.write(enc.encode(recs, h, Some(fa))?)?;
/// }
/// let index = w.finish()?;
/// # Ok(()) }
/// ```
#[derive(Debug, Default)]
pub struct Encoder {
    options: Options,
    learned: Learned,
}

impl Encoder {
    /// An encoder that has learned nothing yet.
    pub fn new(options: Options) -> Self {
        Encoder { options, learned: Learned::default() }
    }

    /// The options it writes with.
    pub fn options(&self) -> &Options {
        &self.options
    }

    /// Encodes `recs`, trying every codec in full on every block, and
    /// remembers for later containers the codecs within 2% of the best.
    pub fn learn(&mut self, recs: &[Record], header: &SamHeader, reference: Option<&dyn Reference>) -> Result<Encoded> {
        let o = self.options;
        encode_with(recs, header, reference, &o, &mut Mode::Learn(&mut self.learned))
    }

    /// Encodes `recs` with the learned codecs (blocks not seen while
    /// learning choose on a sample, as [`encode`]).
    pub fn encode(&self, recs: &[Record], header: &SamHeader, reference: Option<&dyn Reference>) -> Result<Encoded> {
        encode_with(recs, header, reference, &self.options, &mut Mode::Use(&self.learned))
    }
}

fn encode_with(recs: &[Record], header: &SamHeader, reference: Option<&dyn Reference>, o: &Options, mode: &mut Mode) -> Result<Encoded> {
    let n = recs.len();
    let (next_frag, downstream) = mate_links(recs);
    let multi = recs.windows(2).any(|w| w[0].ref_id != w[1].ref_id);
    let ref_id = if multi { -2 } else { recs.first().map_or(-1, |r| r.ref_id) };
    let sorted = recs.windows(2).all(|w| w[0].ref_id != w[1].ref_id || w[0].pos <= w[1].pos);
    let (mut start, mut end) = (i64::MAX, 0i64);
    if ref_id >= 0 {
        for r in recs {
            if r.pos > 0 {
                start = start.min(r.pos);
                end = end.max(r.end.max(r.pos));
            }
        }
    }
    let (start, span) = if ref_id >= 0 && start != i64::MAX { (start, end - start + 1) } else { (0, 0) };
    // reference bases
    let mut window: Option<Window> = None;
    let mut win_ref = i32::MIN;
    // a slice over several sequences: each whole sequence asked for once (UC-01)
    let mut wholes: HashMap<i32, std::sync::Arc<Vec<u8>>> = HashMap::new();
    let any_mapped_seq = recs.iter().any(|r| r.flag & 4 == 0 && r.ref_id >= 0 && !r.seq.is_empty());
    if any_mapped_seq && reference.is_none() {
        return Err(Error::Reference("mapped reads need a reference to write CRAM".into()));
    }
    let mut md5 = [0u8; 16];
    if ref_id >= 0 && any_mapped_seq {
        let (name, len) = header.refs.get(ref_id as usize).ok_or_else(|| Error::Reference(format!("reference ID {ref_id} not in the header")))?;
        let to = (start + span - 1).min(*len as i64);
        let mut b = Vec::with_capacity(span.max(0) as usize);
        reference.expect("checked").fetch(name, (start - 1).max(0) as u64, to.max(0) as u64, &mut b)?;
        use md5::Digest;
        md5 = md5::Md5::digest(&b).into();
        window = Some(Window { bases: std::sync::Arc::new(b), start });
        win_ref = ref_id;
    }
    let mut st = Streams::default();
    // tag dictionary and encodings, in order of first use
    let mut lines: Vec<Vec<u32>> = Vec::new();
    let mut line_of: HashMap<Vec<u32>, i32> = HashMap::new();
    let mut tag_ids: HashMap<u32, i32> = HashMap::new();
    let mut last = start;
    let mut bases = 0u64;
    let mut keys: Vec<u32> = Vec::new();
    for (k, r) in recs.iter().enumerate() {
        let mut feats: Vec<(i64, Feat)> = Vec::new();
        // decoders tell mapped reads by the flag alone
        let mapped = r.flag & 4 == 0;
        if multi && mapped && r.ref_id != win_ref && !r.seq.is_empty() {
            let (name, len) = header.refs.get(r.ref_id as usize).ok_or_else(|| Error::Reference(format!("reference ID {} not in the header", r.ref_id)))?;
            let bases = match wholes.get(&r.ref_id) {
                Some(b) => std::sync::Arc::clone(b),
                None => {
                    let b = reference.ok_or_else(|| Error::Reference("mapped reads need a reference".into()))?.sequence(name, *len)?;
                    wholes.insert(r.ref_id, std::sync::Arc::clone(&b));
                    b
                }
            };
            window = Some(Window { bases, start: 1 });
            win_ref = r.ref_id;
        }
        let has_seq = !r.seq.is_empty();
        let qlen: i64 = r.cigar.iter().filter(|&&c| matches!(c & 15, 0 | 1 | 4 | 7 | 8)).map(|&c| (c >> 4) as i64).sum();
        let rl = if has_seq { r.seq.len() } else if mapped { qlen.max(0) as usize } else { 0 };
        bases += rl as u64;
        let has_qual = !r.qual.is_empty() && r.qual[0] != 255 && has_seq;
        // detached: mate fields stored as they are; or the mate is further
        // on in the slice (0x4), or this is that mate (neither)
        let mut cf = if next_frag[k] >= 0 {
            0x4
        } else if downstream[k] {
            0
        } else {
            0x2i32
        };
        if has_qual {
            cf |= 0x1;
        }
        if !has_seq {
            cf |= 0x8;
        }
        // read features, and MD/NM as a decoder would regenerate them
        if mapped && r.ref_id < 0 {
            return fmt_err(format!("read {} is mapped but has no reference", String::from_utf8_lossy(&r.name)));
        }
        let mut regen = MdNm::default();
        let mut regen_ok = mapped && has_seq && window.is_some();
        if mapped {
            let (mut rp, mut fp) = (r.pos, 1i64); // reference, read (1-based)
            for &c in &r.cigar {
                let len = (c >> 4) as i64;
                match c & 15 {
                    0 | 7 | 8 => {
                        if has_seq {
                            let w = window.as_ref().expect("reference loaded");
                            let refs = w.range(rp, len);
                            if refs.is_none() {
                                regen_ok = false;
                            }
                            let mut run_from = 0i64;
                            for k in 0..len {
                                let b = r.seq[(fp - 1 + k) as usize];
                                let rb = w.at(rp + k).unwrap_or(b'N');
                                if b == rb || b == b'=' {
                                    continue;
                                }
                                if let Some(refs) = refs {
                                    regen.matches(&refs[run_from as usize..k as usize]);
                                    regen.mismatch(rb);
                                }
                                run_from = k + 1;
                                match sub_code(rb, b) {
                                    Some(code) => feats.push((fp + k, Feat::Sub(code))),
                                    None => {
                                        let q = if has_qual { r.qual[(fp - 1 + k) as usize] } else { 0xFF };
                                        feats.push((fp + k, Feat::Base(b, q)));
                                    }
                                }
                            }
                            if let Some(refs) = refs {
                                regen.matches(&refs[run_from as usize..]);
                            }
                        }
                        rp += len;
                        fp += len;
                    }
                    1 => {
                        let s: &[u8] = if has_seq { &r.seq[(fp - 1) as usize..(fp - 1 + len) as usize] } else { &[] };
                        feats.push((fp, Feat::Ins(s, len as usize)));
                        regen.nm += len;
                        fp += len;
                    }
                    4 => {
                        let s: &[u8] = if has_seq { &r.seq[(fp - 1) as usize..(fp - 1 + len) as usize] } else { &[] };
                        feats.push((fp, Feat::Soft(s, len as usize)));
                        fp += len;
                    }
                    2 => {
                        feats.push((fp, Feat::Del(len as i32)));
                        match window.as_ref().and_then(|w| w.range(rp, len)) {
                            Some(refs) => regen.deletion(refs),
                            None => regen_ok = false,
                        }
                        rp += len;
                    }
                    3 => {
                        feats.push((fp, Feat::Skip(len as i32)));
                        rp += len;
                    }
                    5 => feats.push((fp, Feat::Hard(len as i32))),
                    6 => feats.push((fp, Feat::Pad(len as i32))),
                    op => return fmt_err(format!("unknown CIGAR operation {op}")),
                }
            }
            if has_seq && fp - 1 != rl as i64 {
                return fmt_err(format!(
                    "read {}: CIGAR length {} does not match sequence length {rl}",
                    String::from_utf8_lossy(&r.name),
                    fp - 1
                ));
            }
        }
        // A base stored whole (a 'B' feature: one not ACGTN, or over a reference base that
        // is not) carries a quality. A decoder meeting one on a read without stored qualities
        // fills the others with '?' (htslib's cram_decode.c, htsjdk), so such a read stores its
        // missing qualities (0xFF) as well, as htslib's encoder does (MA-01).
        let fill_qual = !has_qual && feats.iter().any(|(_, f)| matches!(f, Feat::Base(..)));
        if fill_qual {
            cf |= 0x1;
        }
        let (md, nm) = regen.finish();
        // Decoders write stored tags in order, then regenerated MD, then
        // regenerated NM, then RG from the read-group series. Tags are
        // moved out of the stored list only where that rebuilds the
        // original order: RG when it is last, then MD/NM when they end
        // what remains and a decoder regenerates them identically.
        let tags: Vec<crate::cram::Tag> = Tags::new(&r.aux).collect();
        let mut keep = tags.len();
        let mut rg = r.read_group;
        if let Some(t) = tags.last()
            && &t.name == b"RG"
            && t.ty == b'Z'
            && let Some(i) = header.read_groups.iter().position(|g| g.as_bytes() == t.value.strip_suffix(&[0]).unwrap_or(t.value))
        {
            rg = i as i32;
            keep -= 1;
        }
        let md_ok = |t: &crate::cram::Tag| &t.name == b"MD" && t.ty == b'Z' && t.value.strip_suffix(&[0]).unwrap_or(t.value) == md.as_slice();
        let nm_ok = |t: &crate::cram::Tag| &t.name == b"NM" && t.int() == Some(nm);
        let (mut drop_md, mut drop_nm) = (false, false);
        if regen_ok {
            if keep >= 1 && nm_ok(&tags[keep - 1]) {
                drop_nm = true;
                keep -= 1;
            }
            if keep >= 1 && md_ok(&tags[keep - 1]) {
                drop_md = true;
                keep -= 1;
            }
            if drop_md && !drop_nm && tags[..keep].iter().all(|t| &t.name != b"NM") && tags.iter().any(|t| &t.name == b"NM") {
                // NM after MD but not regenerable: keep both as they are
                keep += 1;
                drop_md = false;
            }
        }
        let has_md = tags.iter().any(|t| &t.name == b"MD");
        let has_nm = tags.iter().any(|t| &t.name == b"NM");
        // a decoder adds MD/NM a read lacks unless told not to (cF)
        let cf_tag = if mapped && has_seq {
            u8::from(!has_md || (has_md && !drop_md && !tags[..keep].iter().any(|t| &t.name == b"MD")))
                | (u8::from(!has_nm || (has_nm && !drop_nm && !tags[..keep].iter().any(|t| &t.name == b"NM"))) << 1)
        } else {
            0
        };
        let stored = &tags[..keep];
        keys.clear();
        keys.extend(stored.iter().map(|t| tag_key(t.name, t.ty)));
        if cf_tag != 0 {
            keys.push(tag_key(*b"cF", b'C'));
        }
        let tl = match line_of.get(&keys) {
            Some(&i) => i,
            None => {
                let i = lines.len() as i32;
                lines.push(keys.clone());
                line_of.insert(keys.clone(), i);
                i
            }
        };
        // the record, in the order decoders read it
        st.int(ds::BF, r.flag as i32);
        st.int(ds::CF, cf);
        if multi {
            st.int(ds::RI, r.ref_id);
        }
        st.int(ds::RL, rl as i32);
        if sorted {
            st.int(ds::AP, (r.pos - last) as i32);
            last = r.pos;
        } else {
            st.int(ds::AP, r.pos as i32);
        }
        st.int(ds::RG, rg);
        {
            let b = st.blocks.entry(sid(ds::RN)).or_default();
            b.extend_from_slice(&r.name);
            b.push(0);
        }
        if cf & 0x2 != 0 {
            st.int(ds::MF, i32::from(r.flag & 0x20 != 0) | (i32::from(r.flag & 0x8 != 0) << 1));
            st.int(ds::NS, r.mate_ref);
            st.int(ds::NP, r.mate_pos as i32);
            st.int(ds::TS, r.tlen as i32);
        } else if cf & 0x4 != 0 {
            st.int(ds::NF, next_frag[k]);
        }
        st.int(ds::TL, tl);
        for t in stored {
            let k = tag_key(t.name, t.ty);
            let next = 1000 + tag_ids.len() as i32;
            let id = *tag_ids.entry(k).or_insert(next);
            let b = st.blocks.entry(id).or_default();
            match t.ty {
                b'Z' | b'H' => {
                    b.extend_from_slice(t.value);
                    b.push(b'\t');
                }
                b'B' => {
                    put_itf8(b, t.value.len() as i32);
                    b.extend_from_slice(t.value);
                }
                _ => b.extend_from_slice(t.value),
            }
        }
        if cf_tag != 0 {
            let k = tag_key(*b"cF", b'C');
            let next = 1000 + tag_ids.len() as i32;
            let id = *tag_ids.entry(k).or_insert(next);
            st.blocks.entry(id).or_default().push(cf_tag);
        }
        if mapped {
            st.int(ds::FN, feats.len() as i32);
            let mut prev = 0i64;
            for (pos, f) in &feats {
                st.int(ds::FP, (pos - prev) as i32);
                prev = *pos;
                match f {
                    Feat::Sub(code) => {
                        st.byte(ds::FC, b'X');
                        st.byte(ds::BS, *code);
                    }
                    Feat::Base(b, q) => {
                        st.byte(ds::FC, b'B');
                        st.byte(ds::BA, *b);
                        st.byte(ds::QS, *q);
                    }
                    // reads without bases still need the lengths: N placeholders
                    Feat::Ins(s, len) => {
                        st.byte(ds::FC, b'I');
                        if s.is_empty() { st.stop(ds::IN, &vec![b'N'; *len]) } else { st.stop(ds::IN, s) }
                    }
                    Feat::Soft(s, len) => {
                        st.byte(ds::FC, b'S');
                        if s.is_empty() { st.stop(ds::SC, &vec![b'N'; *len]) } else { st.stop(ds::SC, s) }
                    }
                    Feat::Del(l) => {
                        st.byte(ds::FC, b'D');
                        st.int(ds::DL, *l);
                    }
                    Feat::Skip(l) => {
                        st.byte(ds::FC, b'N');
                        st.int(ds::RS, *l);
                    }
                    Feat::Hard(l) => {
                        st.byte(ds::FC, b'H');
                        st.int(ds::HC, *l);
                    }
                    Feat::Pad(l) => {
                        st.byte(ds::FC, b'P');
                        st.int(ds::PD, *l);
                    }
                }
            }
            st.int(ds::MQ, r.mapq as i32);
            if has_qual {
                st.bytes(ds::QS, &r.qual);
            } else if fill_qual {
                st.bytes(ds::QS, &vec![0xFF; rl]);
            }
        } else {
            if rl > 0 {
                st.bytes(ds::BA, &r.seq);
            }
            if has_qual {
                st.bytes(ds::QS, &r.qual);
            }
        }
    }
    // compression header
    let mut ch = Vec::new();
    {
        // preservation map
        let mut td = Vec::new();
        for l in &lines {
            for &k in l {
                td.extend_from_slice(&[(k >> 16) as u8, (k >> 8) as u8, k as u8]);
            }
            td.push(0);
        }
        let mut pm = Vec::new();
        pm.extend_from_slice(b"RN");
        pm.push(1);
        pm.extend_from_slice(b"AP");
        pm.push(u8::from(sorted));
        pm.extend_from_slice(b"RR");
        pm.push(1);
        pm.extend_from_slice(b"SM");
        pm.extend_from_slice(&[0x1b; 5]);
        pm.extend_from_slice(b"TD");
        put_itf8(&mut pm, td.len() as i32);
        pm.extend_from_slice(&td);
        let mut m = Vec::new();
        put_itf8(&mut m, 5);
        m.extend_from_slice(&pm);
        put_itf8(&mut ch, m.len() as i32);
        ch.extend_from_slice(&m);
        // data series encodings
        let ext = |id: i32| {
            let mut e = vec![1u8];
            let mut p = Vec::new();
            put_itf8(&mut p, id);
            put_itf8(&mut e, p.len() as i32);
            e.extend_from_slice(&p);
            e
        };
        let stop = |id: i32| {
            let mut e = vec![5u8];
            let mut p = vec![b'\t'];
            put_itf8(&mut p, id);
            put_itf8(&mut e, p.len() as i32);
            e.extend_from_slice(&p);
            e
        };
        let constant = |v: i32| {
            let mut e = vec![3u8];
            let mut p = Vec::new();
            put_itf8(&mut p, 1);
            put_itf8(&mut p, v);
            put_itf8(&mut p, 1);
            put_itf8(&mut p, 0);
            put_itf8(&mut e, p.len() as i32);
            e.extend_from_slice(&p);
            e
        };
        let mut series: Vec<(usize, Vec<u8>)> = Vec::new();
        for s in [ds::BF, ds::CF, ds::RI, ds::RL, ds::AP, ds::MF, ds::NS, ds::NP, ds::TS, ds::TL, ds::FN, ds::FC, ds::FP, ds::DL, ds::BS, ds::RS, ds::PD, ds::HC, ds::MQ, ds::BA, ds::QS] {
            series.push((s, ext(sid(s))));
        }
        series.push((ds::RG, ext(sid(ds::RG))));
        series.push((ds::NF, ext(sid(ds::NF))));
        for s in [ds::IN, ds::SC] {
            series.push((s, stop(sid(s))));
        }
        // names end in NUL, as the name tokeniser writes them
        series.push((ds::RN, {
            let mut e = vec![5u8];
            let mut p = vec![0u8];
            put_itf8(&mut p, sid(ds::RN));
            put_itf8(&mut e, p.len() as i32);
            e.extend_from_slice(&p);
            e
        }));
        let mut m = Vec::new();
        put_itf8(&mut m, series.len() as i32);
        for (s, e) in &series {
            m.extend_from_slice(crate::cram::SERIES[*s]);
            m.extend_from_slice(e);
        }
        put_itf8(&mut ch, m.len() as i32);
        ch.extend_from_slice(&m);
        // tag encodings
        let mut m = Vec::new();
        put_itf8(&mut m, tag_ids.len() as i32);
        let mut tags: Vec<(&u32, &i32)> = tag_ids.iter().collect();
        tags.sort();
        for (&k, &id) in tags {
            put_itf8(&mut m, k as i32);
            let e = match k as u8 {
                b'Z' | b'H' => stop(id),
                b'B' => {
                    // length then bytes, both in the tag's block
                    let mut e = vec![4u8];
                    let mut p = ext(id);
                    p.extend_from_slice(&ext(id));
                    put_itf8(&mut e, p.len() as i32);
                    e.extend_from_slice(&p);
                    e
                }
                ty => {
                    let size = match ty {
                        b'A' | b'c' | b'C' => 1,
                        b's' | b'S' => 2,
                        b'd' => 8,
                        _ => 4,
                    };
                    let mut e = vec![4u8];
                    let mut p = constant(size);
                    p.extend_from_slice(&ext(id));
                    put_itf8(&mut e, p.len() as i32);
                    e.extend_from_slice(&p);
                    e
                }
            };
            m.extend_from_slice(&e);
        }
        put_itf8(&mut ch, m.len() as i32);
        ch.extend_from_slice(&m);
    }
    let mut comp_header = Vec::new();
    block(&mut comp_header, 0, crate::block::COMPRESSION_HEADER, 0, ch.len(), &ch);
    // slice blocks: an empty core block, then one block per stream
    let mut slice_blocks = Vec::new();
    block(&mut slice_blocks, 0, crate::block::CORE, 0, 0, &[]);
    let mut ids: Vec<i32> = st.blocks.keys().copied().collect();
    ids.sort_unstable();
    // tags are keyed by name and type: their content IDs depend on the
    // order tags first appear in the container
    let tag_of: HashMap<i32, u32> = tag_ids.iter().map(|(&k, &id)| (id, k)).collect();
    for &id in &ids {
        let raw = &st.blocks[&id];
        let key = tag_of.get(&id).map_or(id as u64, |&k| (1 << 32) | k as u64);
        let (method, data) = compress(raw, o, key, id == sid(ds::RN), mode);
        block(&mut slice_blocks, method, crate::block::EXTERNAL, id, raw.len(), &data);
    }
    // spans per reference, for the index
    let mut spans: Vec<(i32, i64, i64)> = Vec::new();
    if multi {
        let mut cur: Option<(i32, i64, i64)> = None;
        for r in recs {
            match cur.as_mut() {
                Some((id, _, e)) if *id == r.ref_id => *e = (*e).max(r.end),
                _ => {
                    if let Some((id, s0, e)) = cur {
                        spans.push((id, s0, e - s0 + 1));
                    }
                    cur = Some((r.ref_id, r.pos, r.end));
                }
            }
        }
        if let Some((id, s0, e)) = cur {
            spans.push((id, s0, e - s0 + 1));
        }
    } else {
        spans.push((ref_id, start, span));
    }
    Ok(Encoded {
        ref_id,
        start,
        span,
        n_records: n,
        bases,
        comp_header,
        n_slice_blocks: 1 + ids.len(),
        slice_blocks,
        content_ids: ids,
        md5,
        spans,
    })
}

/// The empty container that ends a CRAM 3 file.
const EOF: &[u8; 38] = b"\x0f\x00\x00\x00\xff\xff\xff\xff\x0f\xe0\x45\x4f\x46\x00\x00\x00\x00\x01\x00\x05\xbd\xd9\x4f\x00\x01\x00\x06\x06\x01\x00\x01\x00\x01\x00\xee\x63\x01\x4b";

/// Writes containers in order, numbering records and indexing them.
pub struct Writer<W: Write> {
    w: W,
    offset: u64,
    counter: i64,
    index: Vec<CraiEntry>,
}

fn container_header(length: usize, ref_id: i32, start: i64, span: i64, n: usize, counter: i64, bases: u64, n_blocks: usize, landmarks: &[i32]) -> Vec<u8> {
    let mut h = Vec::new();
    h.extend_from_slice(&(length as i32).to_le_bytes());
    put_itf8(&mut h, ref_id);
    put_itf8(&mut h, start as i32);
    put_itf8(&mut h, span as i32);
    put_itf8(&mut h, n as i32);
    put_ltf8(&mut h, counter);
    put_ltf8(&mut h, bases as i64);
    put_itf8(&mut h, n_blocks as i32);
    put_itf8(&mut h, landmarks.len() as i32);
    for &l in landmarks {
        put_itf8(&mut h, l);
    }
    let mut crc = flate2::Crc::new();
    crc.update(&h);
    h.extend_from_slice(&crc.sum().to_le_bytes());
    h
}

impl<W: Write> Writer<W> {
    /// Writes the file definition (CRAM 3.1) and the SAM header.
    pub fn new(w: W, header: &SamHeader) -> Result<Self> {
        Self::with_options(w, header, &Options::default())
    }

    /// As [`Writer::new`], for the version in `o` (containers must be
    /// encoded with the same options).
    pub fn with_options(mut w: W, header: &SamHeader, o: &Options) -> Result<Self> {
        let mut def = Vec::with_capacity(26);
        def.extend_from_slice(&[b'C', b'R', b'A', b'M', 3, o.minor]);
        let mut id = [0u8; 20];
        id[..4].copy_from_slice(b"mmst");
        def.extend_from_slice(&id);
        w.write_all(&def)?;
        let mut text = Vec::new();
        text.extend_from_slice(&(header.text.len() as i32).to_le_bytes());
        text.extend_from_slice(header.text.as_bytes());
        let mut b = Vec::new();
        block(&mut b, 0, crate::block::FILE_HEADER, 0, text.len(), &text);
        let h = container_header(b.len(), 0, 0, 0, 0, 0, 0, 1, &[0]);
        w.write_all(&h)?;
        w.write_all(&b)?;
        Ok(Self { w, offset: (def.len() + h.len() + b.len()) as u64, counter: 0, index: Vec::new() })
    }

    /// Writes one encoded container.
    pub fn write(&mut self, c: Encoded) -> Result<()> {
        if c.n_records == 0 {
            return Ok(());
        }
        let mut sh = Vec::new();
        put_itf8(&mut sh, c.ref_id);
        put_itf8(&mut sh, c.start as i32);
        put_itf8(&mut sh, c.span as i32);
        put_itf8(&mut sh, c.n_records as i32);
        put_ltf8(&mut sh, self.counter);
        put_itf8(&mut sh, c.n_slice_blocks as i32);
        // the external blocks' IDs (not the core block's), as htslib
        put_itf8(&mut sh, c.content_ids.len() as i32);
        for &id in &c.content_ids {
            put_itf8(&mut sh, id);
        }
        put_itf8(&mut sh, -1);
        sh.extend_from_slice(&c.md5);
        let mut shb = Vec::new();
        block(&mut shb, 0, crate::block::SLICE_HEADER, 0, sh.len(), &sh);
        let landmark = c.comp_header.len() as i32;
        let length = c.comp_header.len() + shb.len() + c.slice_blocks.len();
        let h = container_header(length, c.ref_id, c.start, c.span, c.n_records, self.counter, c.bases, 2 + c.n_slice_blocks, &[landmark]);
        self.w.write_all(&h)?;
        self.w.write_all(&c.comp_header)?;
        self.w.write_all(&shb)?;
        self.w.write_all(&c.slice_blocks)?;
        let size = (shb.len() + c.slice_blocks.len()) as u64;
        for &(ref_id, start, span) in &c.spans {
            self.index.push(CraiEntry { ref_id, start, span, container: self.offset, slice: landmark as u64, size });
        }
        self.offset += (h.len() + length) as u64;
        self.counter += c.n_records as i64;
        Ok(())
    }

    /// Ends the file and returns its index.
    pub fn finish(mut self) -> Result<Crai> {
        self.w.write_all(EOF)?;
        self.w.flush()?;
        Ok(Crai(self.index))
    }
}

/// Records per container when [`stream`] cuts records into containers, unless
/// [`BASES_PER_CONTAINER`] comes first: samtools' defaults (htslib's `SEQS_PER_SLICE` and
/// `BASES_PER_SLICE`, one slice per container).
pub const RECORDS_PER_CONTAINER: usize = 10_000;

/// Bases and tag bytes per container when [`stream`] cuts records into containers, unless
/// [`RECORDS_PER_CONTAINER`] comes first. As samtools 1.20 counts them (found from where it
/// cuts containers: 28 of 28 PacBio containers, and reads with 10 kB tags): a record's bases
/// are SEQ's length, or the CIGAR's query length (M, I, S, = and X) when SEQ is `*`, and its
/// tags are their bytes in BAM's layout, an `RG:Z` tag included; records with large tags, or
/// secondary alignments without SEQ, make containers of fewer records.
pub const BASES_PER_CONTAINER: usize = 5_000_000;

/// Takes records, in the order they are to be written, for [`stream`], and cuts them into
/// containers of up to [`RECORDS_PER_CONTAINER`] records or [`BASES_PER_CONTAINER`] bases and
/// tag bytes.
pub struct Feed {
    group: Vec<Record>,
    bases: usize,
    /// the bytes of each read group's `RG:Z` tag, which a record from CRAM holds as
    /// `read_group` (htslib counts it among the tags)
    rg: Vec<usize>,
    groups: Vec<Vec<Record>>,
    /// containers sent to the encoder at once (one per thread)
    per_message: usize,
    tx: Option<std::sync::mpsc::SyncSender<Vec<Vec<Record>>>>,
    n: u64,
}

impl Feed {
    /// Adds a record. False once writing has stopped, on an error [`stream`] returns: then give
    /// no more.
    pub fn push(&mut self, rec: Record) -> bool {
        self.n += 1;
        let rg = usize::try_from(rec.read_group).ok().and_then(|g| self.rg.get(g)).copied().unwrap_or(0);
        let rg = if rg > 0 && Tags::new(&rec.aux).any(|t| &t.name == b"RG") { 0 } else { rg };
        let qlen: usize = rec.cigar.iter().filter(|&&o| matches!(o & 15, 0 | 1 | 4 | 7 | 8)).map(|&o| (o >> 4) as usize).sum();
        self.bases += rec.seq.len().max(qlen) + rec.aux.len() + rg;
        self.group.push(rec);
        if self.group.len() >= RECORDS_PER_CONTAINER || self.bases >= BASES_PER_CONTAINER {
            self.groups.push(std::mem::take(&mut self.group));
            self.bases = 0;
            if self.groups.len() >= self.per_message {
                return self.send();
            }
        }
        true
    }

    /// Adds records in order (see [`push`](Feed::push)).
    pub fn extend(&mut self, recs: impl IntoIterator<Item = Record>) -> bool {
        recs.into_iter().all(|r| self.push(r))
    }

    /// The records taken so far.
    pub fn records(&self) -> u64 {
        self.n
    }

    /// Adds the records of `input` that `keep` passes, in file order, until `limit` are taken
    /// in all: chunks are decoded on rayon's pool, a few per thread ahead of the writing.
    pub fn take_from<S, K>(&mut self, input: &mut S, ctx: &crate::Context, keep: K, limit: u64) -> Result<()>
    where
        S: crate::Source,
        K: Fn(&Record) -> bool + Sync,
    {
        if self.n >= limit {
            return Ok(());
        }
        let want = crate::Want::all();
        crate::par::ordered(
            4 * rayon::current_num_threads().max(1),
            || input.next_chunk(&want),
            |c| -> Result<Vec<Record>> {
                let mut recs = crate::Records::new();
                S::decode(&c, &want, ctx, &mut recs)?;
                let mut v = recs.into_vec();
                v.retain(|r| keep(r));
                Ok(v)
            },
            |v| {
                let room = (limit - self.n).min(v.len() as u64) as usize;
                Ok(self.extend(v.into_iter().take(room)) && self.n < limit)
            },
        )
    }

    fn send(&mut self) -> bool {
        let groups = std::mem::take(&mut self.groups);
        self.tx.as_ref().is_some_and(|t| t.send(groups).is_ok())
    }

    /// Sends what is left.
    fn finish(mut self) {
        if !self.group.is_empty() {
            let g = std::mem::take(&mut self.group);
            self.groups.push(g);
        }
        if !self.groups.is_empty() {
            self.send();
        }
    }
}

/// Writes CRAM from records given in order: `fill` runs on a thread of its own and hands them
/// to the [`Feed`], which cuts them into containers of up to [`RECORDS_PER_CONTAINER`] records
/// or [`BASES_PER_CONTAINER`] bases. The encoder learns its codecs from the first container
/// ([`Encoder`]); the rest are encoded on a pool of their own, as many threads as rayon's, and
/// written in order to `out` on this thread. The file is the same for any number of threads.
/// Returns how many records were written and the index ([`crate::index::Crai::write`] saves
/// it). An error from writing stops `fill` (the feed refuses records) and is returned first.
///
/// The encoding has a pool of its own so that `fill` may read with rayon's (as
/// [`Feed::take_from`] and the walkers in [`crate::par`] do): their workers can all be waiting
/// on a reader that waits on `fill`, and encoding on that pool would then never start.
///
/// ```no_run
/// let fasta = mmst::Fasta::open("ref.fa")?;
/// let mut input = mmst::open("aln.bam")?;
/// let header = mmst::Source::header(&input).clone();
/// let ctx = mmst::Context { header: Some(&header), reference: Some(&fasta), ..Default::default() };
/// let out = std::fs::File::create("mapq30.cram")?;
/// let (n, index) = mmst::write::stream(out, &header, Some(&fasta), &Default::default(), |feed| {
///     feed.take_from(&mut input, &ctx, |r| r.mapq >= 30, u64::MAX)
/// })?;
/// index.write("mapq30.cram.crai")?;
/// println!("{n} records");
/// # Ok::<(), mmst::Error>(())
/// ```
pub fn stream<W, F>(out: W, header: &SamHeader, reference: Option<&dyn Reference>, o: &Options, fill: F) -> Result<(u64, Crai)>
where
    W: Write,
    F: FnOnce(&mut Feed) -> Result<()> + Send,
{
    use rayon::prelude::*;
    let threads = rayon::current_num_threads().max(1);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .thread_name(|i| format!("mmst-cram-{i}"))
        .build()
        .map_err(|e| Error::Format(format!("thread pool: {e}")))?;
    // a message is a container per thread; one waits while the last is encoded
    let (tx, rx) = std::sync::mpsc::sync_channel::<Vec<Vec<Record>>>(1);
    std::thread::scope(|sc| {
        let filler = sc.spawn(move || -> Result<u64> {
            let rg = header.read_groups.iter().map(|g| g.len() + 4).collect();
            let mut feed = Feed { group: Vec::new(), bases: 0, rg, groups: Vec::new(), per_message: threads, tx: Some(tx), n: 0 };
            fill(&mut feed)?;
            let n = feed.n;
            feed.finish();
            Ok(n)
        });
        let written = (|| -> Result<Crai> {
            let mut w = Writer::with_options(out, header, o)?;
            let mut enc = Encoder::new(*o);
            let mut learned = false;
            for groups in &rx {
                let mut rest = &groups[..];
                if !learned && let Some((first, more)) = groups.split_first() {
                    w.write(enc.learn(first, header, reference)?)?;
                    learned = true;
                    rest = more;
                }
                let enc = &enc;
                let encoded = pool.install(|| rest.par_iter().map(|g| enc.encode(g, header, reference)).collect::<Result<Vec<_>>>())?;
                for e in encoded {
                    w.write(e)?;
                }
            }
            w.finish()
        })();
        // on an error the feed's next send fails, and `fill` stops
        drop(rx);
        let filled = filler.join().unwrap_or_else(|p| std::panic::resume_unwind(p));
        let index = written?;
        Ok((filled?, index))
    })
}

/// A source read in chunks the size of a container where its format allows
/// ([`crate::Source::next_chunk_of`]).
struct Containers<'a, S>(&'a mut S);

impl<S: crate::Source> crate::Source for Containers<'_, S> {
    type Chunk = S::Chunk;
    fn header(&self) -> &SamHeader {
        self.0.header()
    }
    fn next_chunk(&mut self, want: &crate::Want) -> Result<Option<S::Chunk>> {
        self.0.next_chunk_of(want, RECORDS_PER_CONTAINER, BASES_PER_CONTAINER)
    }
    fn decode(c: &S::Chunk, want: &crate::Want, ctx: &crate::Context, out: &mut crate::Records) -> Result<()> {
        S::decode(c, want, ctx, out)
    }
}

/// Converts any input (CRAM, BAM or SAM: a [`crate::Source`]) to CRAM, a container per
/// chunk of the input: a CRAM file's containers, a BAM file's records cut at
/// [`RECORDS_PER_CONTAINER`] records or [`BASES_PER_CONTAINER`] bases (up to 0.3.0, a few MB of
/// the file), a SAM file's chunks of lines ([`crate::Source::next_chunk_of`]). Each chunk is
/// decoded and encoded on rayon's pool, holding the records `keep` passes (fewer, where it
/// drops some), the encoder learns its codecs from the first ([`Encoder`]), and containers are
/// written in order. `ctx` gives the header, the reference (needed for mapped reads) and the
/// name prefix. Returns how many records were written and the index
/// ([`crate::index::Crai::write`] saves it as `OUT.cram.crai`). The output is the same for any
/// number of threads.
pub fn convert_with<S, W, K>(input: &mut S, ctx: &crate::Context, out: W, o: &Options, keep: K) -> Result<(u64, crate::index::Crai)>
where
    S: crate::Source,
    W: Write,
    K: Fn(&Record) -> bool + Sync,
{
    use crate::Source;
    let mut input = Containers(input);
    let header = input.header().clone();
    let reference = ctx.reference;
    let want = crate::Want::all();
    let mut w = Writer::with_options(out, &header, o)?;
    let kept = |recs: &[Record]| -> Option<Vec<Record>> {
        if recs.iter().all(&keep) { None } else { Some(recs.iter().filter(|r| keep(r)).cloned().collect()) }
    };
    // the first records teach the encoder which codecs suit each block
    let mut enc = Encoder::new(*o);
    let mut n = 0u64;
    let mut first = crate::Records::new();
    while let Some(chunk) = input.next_chunk(&want)? {
        first.clear();
        Containers::<S>::decode(&chunk, &want, ctx, &mut first)?;
        let sub = kept(&first);
        let recs: &[Record] = sub.as_deref().unwrap_or(&first);
        if !recs.is_empty() {
            w.write(enc.learn(recs, &header, reference)?)?;
            n += recs.len() as u64;
            break;
        }
    }
    let enc = enc;
    let mut err = None;
    crate::par::for_each_container_with(
        &mut input,
        4 * rayon::current_num_threads(),
        &want,
        ctx,
        |_, recs| {
            let sub = kept(recs);
            let recs: &[Record] = sub.as_deref().unwrap_or(recs);
            enc.encode(recs, &header, reference).map(|e| (e, recs.len()))
        },
        |(e, k)| match w.write(e) {
            Ok(()) => {
                n += k as u64;
                true
            }
            Err(e) => {
                err = Some(e);
                false
            }
        },
    )?;
    if let Some(e) = err {
        return Err(e);
    }
    Ok((n, w.finish()?))
}

/// [`convert_with`] for the first `n` records `keep` passes, in file order. With a limit
/// (`n` below `u64::MAX`) the records go through [`stream`], into containers of up to
/// [`RECORDS_PER_CONTAINER`] records or [`BASES_PER_CONTAINER`] bases.
pub fn convert_first<S, W, K>(input: &mut S, ctx: &crate::Context, out: W, o: &Options, keep: K, n: u64) -> Result<(u64, crate::index::Crai)>
where
    S: crate::Source,
    W: Write,
    K: Fn(&Record) -> bool + Sync,
{
    if n == u64::MAX {
        return convert_with(input, ctx, out, o, keep);
    }
    let header = input.header().clone();
    let keep = &keep;
    stream(out, &header, ctx.reference, o, |feed| feed.take_from(input, ctx, keep, n))
}

/// Converts a file of any format to a CRAM file (CRAM 3.1 by default; see
/// [`Options`]), keeping every record. Mapped reads need the reference.
///
/// ```no_run
/// let fasta = mmst::Fasta::open("ref.fa.gz")?;
/// let (n, index) = mmst::write::convert("aln.bam", "aln.cram", Some(&fasta), &Default::default())?;
/// index.write("aln.cram.crai")?;
/// println!("{n} records");
/// # Ok::<(), mmst::Error>(())
/// ```
pub fn convert(
    input: impl AsRef<std::path::Path>,
    output: impl AsRef<std::path::Path>,
    reference: Option<&dyn Reference>,
    o: &Options,
) -> Result<(u64, crate::index::Crai)> {
    use crate::Source;
    let mut r = crate::open(input.as_ref())?;
    let header = r.header().clone();
    let prefix = input.as_ref().file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_default();
    let ctx = crate::Context { header: Some(&header), reference, name_prefix: &prefix, ..Default::default() };
    let out = std::io::BufWriter::with_capacity(4 << 20, std::fs::File::create(output)?);
    convert_with(&mut r, &ctx, out, o, |_| true)
}
