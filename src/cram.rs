//! CRAM 3.0 and 3.1 reading: file definition, containers, compression and
//! slice headers, and record decoding restricted to the fields asked for.
//!
//! CRAM is columnar: each data series (flags, positions, mapping
//! qualities, names, qualities, ...) has an encoding, usually into its own
//! external block. A record walk only decodes the series it was asked for,
//! plus any series it cannot skip: those in the shared core bit stream, and
//! those sharing an external block with a wanted series (the logic of
//! htslib's `cram_dependent_data_series`). Blocks nobody reads are never
//! decompressed.

use crate::block::{self, RawBlock, read_block};
use crate::encoding::{Encoding, Src, Streams};
use crate::error::{Error, Result, fmt_err};
use crate::io::Cursor;
use std::collections::HashMap;
use std::io::{ErrorKind, Read};

/// Data series, in [`SERIES`] order.
pub mod ds {
    /// BAM flags.
    pub const BF: usize = 0;
    /// CRAM flags (quality stored, detached mate, mate downstream, no sequence).
    pub const CF: usize = 1;
    /// Reference ID (multi-reference slices only).
    pub const RI: usize = 2;
    /// Read length.
    pub const RL: usize = 3;
    /// Alignment position (delta-coded when the compression header says so).
    pub const AP: usize = 4;
    /// Read group.
    pub const RG: usize = 5;
    /// Read name.
    pub const RN: usize = 6;
    /// Mate flags (detached mates).
    pub const MF: usize = 7;
    /// Mate reference ID (detached mates).
    pub const NS: usize = 8;
    /// Mate position (detached mates).
    pub const NP: usize = 9;
    /// Template size (detached mates).
    pub const TS: usize = 10;
    /// Records to the mate in the same slice (attached mates).
    pub const NF: usize = 11;
    /// Tag line: index into the tag dictionary.
    pub const TL: usize = 12;
    /// Number of read features.
    pub const FN: usize = 13;
    /// Read feature code.
    pub const FC: usize = 14;
    /// Read feature position.
    pub const FP: usize = 15;
    /// Deletion length.
    pub const DL: usize = 16;
    /// Bases (read feature `b`).
    pub const BB: usize = 17;
    /// Quality scores (read feature `q`).
    pub const QQ: usize = 18;
    /// Base substitution code.
    pub const BS: usize = 19;
    /// Inserted bases.
    pub const IN: usize = 20;
    /// Reference skip length.
    pub const RS: usize = 21;
    /// Padding length.
    pub const PD: usize = 22;
    /// Hard clip length.
    pub const HC: usize = 23;
    /// Soft-clipped bases.
    pub const SC: usize = 24;
    /// Mapping quality.
    pub const MQ: usize = 25;
    /// Base (read feature `B`/`i`, or the bases of an unmapped read).
    pub const BA: usize = 26;
    /// Quality score.
    pub const QS: usize = 27;
    /// Number of data series.
    pub const N: usize = 28;
}

/// Two-letter keys of the data series, indexed by the constants in [`ds`].
pub const SERIES: [&[u8; 2]; ds::N] = [
    b"BF", b"CF", b"RI", b"RL", b"AP", b"RG", b"RN", b"MF", b"NS", b"NP", b"TS", b"NF", b"TL", b"FN", b"FC",
    b"FP", b"DL", b"BB", b"QQ", b"BS", b"IN", b"RS", b"PD", b"HC", b"SC", b"MQ", b"BA", b"QS",
];

/// Series read while walking read features.
const FEATURE_SERIES: [usize; 11] =
    [ds::FC, ds::FP, ds::DL, ds::BB, ds::QQ, ds::BS, ds::IN, ds::RS, ds::PD, ds::HC, ds::SC];

/// htslib's substitution matrix before any `SM` key.
const DEFAULT_SM: &[[u8; 4]; 5] = &[*b"CGTN", *b"AGTN", *b"ACTN", *b"ACGN", *b"ACGT"];

/// Tag key as CRAM stores it: (c1 << 16) | (c2 << 8) | type.
pub fn tag_key(name: [u8; 2], ty: u8) -> u32 {
    (name[0] as u32) << 16 | (name[1] as u32) << 8 | ty as u32
}

/// @SQ lines of the SAM header.
#[derive(Clone, Debug, Default)]
pub struct SamHeader {
    /// The header text.
    pub text: String,
    /// Reference sequences in @SQ order: (SN, LN); record `ref_id`s index this.
    pub refs: Vec<(String, u64)>,
    /// Read group IDs in @RG order; record `read_group`s index this.
    pub read_groups: Vec<String>,
}

impl SamHeader {
    /// Parses SAM header text (only @SQ lines are interpreted).
    pub fn parse(text: &str) -> Self {
        let refs = text
            .lines()
            .filter(|l| l.starts_with("@SQ"))
            .map(|l| {
                let (mut sn, mut ln) = (String::new(), 0u64);
                for f in l.split('\t') {
                    if let Some(v) = f.strip_prefix("SN:") {
                        sn = v.to_string();
                    } else if let Some(v) = f.strip_prefix("LN:") {
                        ln = v.parse().unwrap_or(0);
                    }
                }
                (sn, ln)
            })
            .collect();
        let read_groups = text
            .lines()
            .filter(|l| l.starts_with("@RG"))
            .map(|l| l.split('\t').find_map(|f| f.strip_prefix("ID:")).unwrap_or("").to_string())
            .collect();
        Self { text: text.to_string(), refs, read_groups }
    }

    /// Index of the reference sequence called `name`.
    pub fn ref_id(&self, name: &str) -> Option<usize> {
        self.refs.iter().position(|(n, _)| n == name)
    }
}

/// A container: its header fields and its blocks, still compressed.
/// Containers are independent, so they can be parsed and decoded in parallel.
#[derive(Clone, Debug)]
pub struct Container {
    /// Reference ID of the records (-1 unmapped, -2 several).
    pub ref_id: i32,
    /// First alignment position (1-based).
    pub start: i32,
    /// Alignment span.
    pub span: i32,
    /// Number of records.
    pub n_records: i32,
    /// Index of the first record in the file.
    pub record_counter: i64,
    /// Number of blocks.
    pub n_blocks: i32,
    /// Offsets of the slices within `data`.
    pub landmarks: Vec<i32>,
    /// The container's blocks.
    pub data: Vec<u8>,
    /// CRAM major version (blocks carry a CRC32 from 3)
    pub major: u8,
}

fn read_u8<R: Read>(r: &mut R) -> Result<u8> {
    let mut b = [0u8; 1];
    r.read_exact(&mut b)?;
    Ok(b[0])
}

fn read_itf8<R: Read>(r: &mut R) -> Result<i32> {
    let b0 = read_u8(r)?;
    let n = match b0 {
        0x00..=0x7F => 0,
        0x80..=0xBF => 1,
        0xC0..=0xDF => 2,
        0xE0..=0xEF => 3,
        _ => 4,
    };
    let mut buf = [b0, 0, 0, 0, 0];
    r.read_exact(&mut buf[1..=n])?;
    Cursor::new(&buf[..=n]).itf8()
}

fn read_ltf8<R: Read>(r: &mut R) -> Result<i64> {
    let b0 = read_u8(r)?;
    let n = b0.leading_ones() as usize;
    let mut buf = [0u8; 9];
    buf[0] = b0;
    r.read_exact(&mut buf[1..=n.min(8)])?;
    Cursor::new(&buf[..=n.min(8)]).ltf8()
}

/// Default for [`Reader::min_skip`]: 1 MiB. On Lustre with nothing
/// cached, skipping every unneeded block with a seek read Hi-C CRAMs at a
/// fifth of the speed of reading straight through; skipping only gaps of
/// 1 MiB or more was as fast as reading everything.
pub const DEFAULT_MIN_SKIP: usize = 1 << 20;

/// Reads containers one after another.
pub struct Reader<R: Read> {
    r: R,
    /// moves forward over unneeded blocks when the source can seek
    skip: Option<fn(&mut R, i64) -> std::io::Result<()>>,
    /// unneeded blocks smaller than this are read through, not skipped
    min_skip: usize,
    scratch: Vec<u8>,
    /// CRAM major version.
    pub major: u8,
    /// CRAM minor version.
    pub minor: u8,
    /// The SAM header.
    pub header: SamHeader,
}

impl<R: Read> Reader<R> {
    /// Reads the file definition and the SAM header container.
    pub fn new(mut r: R) -> Result<Self> {
        let mut fd = [0u8; 26];
        r.read_exact(&mut fd)?;
        if &fd[..4] != b"CRAM" {
            return fmt_err("not a CRAM file (no CRAM magic)");
        }
        let (major, minor) = (fd[4], fd[5]);
        if major != 3 {
            return Err(Error::Unsupported(format!("CRAM {major}.{minor} (3.x only)")));
        }
        let hc = read_container(&mut r, major)?.ok_or_else(|| Error::Format("no header container".into()))?;
        let mut c = Cursor::new(&hc.data);
        let b = read_block(&mut c, true)?;
        if b.content_type != block::FILE_HEADER {
            return fmt_err("first container does not hold the SAM header");
        }
        let d = b.decode()?;
        let mut dc = Cursor::new(&d);
        let len = dc.i32_le()?;
        let text = dc.bytes(len.max(0) as usize)?;
        let header = SamHeader::parse(&String::from_utf8_lossy(text));
        Ok(Self { r, skip: None, min_skip: DEFAULT_MIN_SKIP, scratch: Vec::new(), major, minor, header })
    }

    /// The next container, or `None` at the end of the file.
    pub fn next_container(&mut self) -> Result<Option<Container>> {
        read_container(&mut self.r, self.major)
    }

    pub(crate) fn inner_mut(&mut self) -> &mut R {
        &mut self.r
    }

    /// The next container, holding only the blocks that decoding `want`
    /// reads when the source can seek ([`Reader::seekable`]): the others
    /// are skipped on disk and left empty, so the container must then be
    /// decoded with `want` (or a subset of it). Reads everything otherwise.
    pub fn next_container_for(&mut self, want: &Want) -> Result<Option<Container>> {
        let Some(skip) = self.skip else { return self.next_container() };
        let Some(h) = read_container_header(&mut self.r)? else { return Ok(None) };
        if h.n_records <= 0 || h.landmarks.is_empty() {
            let mut data = vec![0u8; h.length];
            self.r.read_exact(&mut data)?;
            return Ok(Some(h.into_container(data, self.major)));
        }
        let mut data = Vec::with_capacity(h.length.min(1 << 20));
        let mut landmarks = Vec::with_capacity(h.landmarks.len());
        let mut orig = 0usize; // offset in the container as stored
        let mut needed: Option<Vec<i32>> = None;
        let mut embedded = -1;
        for _ in 0..h.n_blocks.max(0) {
            if h.landmarks.get(landmarks.len()).is_some_and(|&l| l as usize == orig) {
                landmarks.push(data.len() as i32);
            }
            let method = read_u8(&mut self.r)?;
            let ctype = read_u8(&mut self.r)?;
            let cid = read_itf8(&mut self.r)?;
            let size = read_itf8(&mut self.r)?;
            let raw = read_itf8(&mut self.r)?;
            if size < 0 || raw < 0 {
                return fmt_err("negative block size");
            }
            orig += 2 + itf8_len(cid) + itf8_len(size) + itf8_len(raw) + size as usize + 4;
            let keep = ctype != block::EXTERNAL
                || cid == embedded
                || needed.as_ref().is_none_or(|ids| ids.contains(&cid));
            data.extend_from_slice(&[method, ctype]);
            crate::io::put_itf8(&mut data, cid);
            if keep {
                crate::io::put_itf8(&mut data, size);
                crate::io::put_itf8(&mut data, raw);
                let at = data.len();
                // into spare capacity: no zero-filling first
                let n = size as usize + 4;
                if (&mut self.r).take(n as u64).read_to_end(&mut data)? != n {
                    return fmt_err("container ends early");
                }
                if ctype == block::COMPRESSION_HEADER {
                    let b = RawBlock { method, content_type: ctype, content_id: cid, raw_size: raw as usize, data: &data[at..at + size as usize] };
                    let ch = CompressionHeader::parse(&b.decode()?)?;
                    needed = Some(plan(&ch, want).external_ids_of(&ch));
                } else if ctype == block::SLICE_HEADER {
                    let b = RawBlock { method, content_type: ctype, content_id: cid, raw_size: raw as usize, data: &data[at..at + size as usize] };
                    embedded = SliceHeader::parse(&b.decode()?)?.embedded_ref;
                    if !(want.seq || want.md_nm) {
                        embedded = -1;
                    }
                }
            } else {
                // an empty placeholder keeps the block list intact
                data.extend_from_slice(&[0, 0, 0, 0, 0, 0]);
                let n = size as usize + 4;
                if n >= self.min_skip {
                    skip(&mut self.r, n as i64)?;
                } else {
                    // short gaps: reading on keeps the file access sequential
                    self.scratch.resize(n, 0);
                    self.r.read_exact(&mut self.scratch)?;
                }
            }
        }
        if orig != h.length {
            // trailing bytes the block list did not cover
            skip(&mut self.r, h.length as i64 - orig as i64)?;
        }
        if landmarks.len() != h.landmarks.len() {
            return fmt_err("landmark not at a block start");
        }
        let mut c = h.into_container(data, self.major);
        c.landmarks = landmarks;
        Ok(Some(c))
    }
}

impl<R: Read + std::io::Seek> Reader<R> {
    /// Lets [`next_container_for`](Reader::next_container_for) skip blocks
    /// on disk ([`open_cram`](crate::open_cram) does this for files).
    pub fn seekable(mut self) -> Self {
        self.skip = Some(|r, n| r.seek_relative(n));
        self
    }

    /// Unneeded blocks shorter than `bytes` are read and dropped rather
    /// than skipped with a seek: on network file systems, reading on
    /// can be faster than many short seeks.
    pub fn min_skip(mut self, bytes: usize) -> Self {
        self.min_skip = bytes;
        self
    }

    /// How far into the file the reader has got: the bytes read or skipped
    /// from its start (for progress reports).
    pub fn position(&mut self) -> Result<u64> {
        Ok(self.r.stream_position()?)
    }
}

struct ContainerHeader {
    length: usize,
    ref_id: i32,
    start: i32,
    span: i32,
    n_records: i32,
    record_counter: i64,
    n_blocks: i32,
    landmarks: Vec<i32>,
}

impl ContainerHeader {
    fn into_container(self, data: Vec<u8>, major: u8) -> Container {
        Container {
            ref_id: self.ref_id,
            start: self.start,
            span: self.span,
            n_records: self.n_records,
            record_counter: self.record_counter,
            n_blocks: self.n_blocks,
            landmarks: self.landmarks,
            data,
            major,
        }
    }
}

fn itf8_len(v: i32) -> usize {
    match v as u32 {
        0..0x80 => 1,
        0x80..0x4000 => 2,
        0x4000..0x20_0000 => 3,
        0x20_0000..0x1000_0000 => 4,
        _ => 5,
    }
}

fn read_container_header<R: Read>(r: &mut R) -> Result<Option<ContainerHeader>> {
    let mut lb = [0u8; 4];
    match r.read_exact(&mut lb) {
        Ok(()) => {}
        Err(e) if e.kind() == ErrorKind::UnexpectedEof => return Ok(None),
        Err(e) => return Err(e.into()),
    }
    let length = i32::from_le_bytes(lb);
    if length < 0 {
        return fmt_err("negative container length");
    }
    let ref_id = read_itf8(r)?;
    let start = read_itf8(r)?;
    let span = read_itf8(r)?;
    let n_records = read_itf8(r)?;
    let record_counter = read_ltf8(r)?;
    let _bases = read_ltf8(r)?;
    let n_blocks = read_itf8(r)?;
    let nl = read_itf8(r)?;
    if !(0..=1_000_000).contains(&nl) {
        return fmt_err("bad landmark count");
    }
    let landmarks = (0..nl).map(|_| read_itf8(r)).collect::<Result<Vec<_>>>()?;
    let mut crc = [0u8; 4];
    r.read_exact(&mut crc)?;
    Ok(Some(ContainerHeader { length: length as usize, ref_id, start, span, n_records, record_counter, n_blocks, landmarks }))
}

fn read_container<R: Read>(r: &mut R, major: u8) -> Result<Option<Container>> {
    let mut lb = [0u8; 4];
    match r.read_exact(&mut lb) {
        Ok(()) => {}
        Err(e) if e.kind() == ErrorKind::UnexpectedEof => return Ok(None),
        Err(e) => return Err(e.into()),
    }
    let length = i32::from_le_bytes(lb);
    if length < 0 {
        return fmt_err("negative container length");
    }
    let ref_id = read_itf8(r)?;
    let start = read_itf8(r)?;
    let span = read_itf8(r)?;
    let n_records = read_itf8(r)?;
    let record_counter = read_ltf8(r)?;
    let _bases = read_ltf8(r)?;
    let n_blocks = read_itf8(r)?;
    let nl = read_itf8(r)?;
    if !(0..=1_000_000).contains(&nl) {
        return fmt_err("bad landmark count");
    }
    let landmarks = (0..nl).map(|_| read_itf8(r)).collect::<Result<Vec<_>>>()?;
    if major >= 3 {
        let mut crc = [0u8; 4];
        r.read_exact(&mut crc)?;
    }
    let mut data = Vec::with_capacity(length as usize);
    if r.take(length as u64).read_to_end(&mut data)? != length as usize {
        return fmt_err("container ends early");
    }
    Ok(Some(Container { ref_id, start, span, n_records, record_counter, n_blocks, landmarks, data, major }))
}

/// How a container's records are encoded.
#[derive(Clone, Debug)]
pub struct CompressionHeader {
    /// Read names are stored (preservation map `RN`).
    pub read_names: bool,
    /// Alignment positions are deltas (preservation map `AP`).
    pub ap_delta: bool,
    /// Bases of mapped reads were stored against a reference (preservation
    /// map `RR`); when false, decoding needs none.
    pub ref_required: bool,
    /// Substitution matrix (preservation map `SM`): the base that code `c`
    /// (0-3) stands for at reference base A, C, G, T or N (rows 0-4).
    pub substitution: [[u8; 4]; 5],
    /// Tag dictionary: each line lists the tag keys (see [`tag_key`]) of a record.
    pub tag_lines: Vec<Vec<u32>>,
    /// Encoding of each data series, indexed by the constants in [`ds`].
    pub series: Vec<Encoding>,
    /// Encoding of each tag, by tag key.
    pub tags: HashMap<u32, Encoding>,
}

impl CompressionHeader {
    /// Parses a decompressed compression header block.
    pub fn parse(d: &[u8]) -> Result<Self> {
        let mut c = Cursor::new(d);
        let (mut read_names, mut ap_delta, mut ref_required) = (true, true, true);
        let mut substitution = *DEFAULT_SM;
        let mut tag_lines = Vec::new();
        let _size = c.itf8()?;
        let n = c.itf8()?;
        for _ in 0..n {
            let k = c.bytes(2)?;
            match k {
                b"RN" => read_names = c.u8()? != 0,
                b"AP" => ap_delta = c.u8()? != 0,
                b"RR" => ref_required = c.u8()? != 0,
                b"SM" => {
                    let sm = c.bytes(5)?;
                    for (r, &code) in sm.iter().enumerate() {
                        let alts = b"ACGTN".iter().copied().filter(|&b| b != b"ACGTN"[r]);
                        for (i, alt) in alts.enumerate() {
                            substitution[r][((code >> (6 - 2 * i)) & 3) as usize] = alt;
                        }
                    }
                }
                b"TD" => {
                    let td = c.byte_array()?;
                    let mut i = 0;
                    let mut line = Vec::new();
                    while i < td.len() {
                        if td[i] == 0 {
                            tag_lines.push(std::mem::take(&mut line));
                            i += 1;
                        } else if i + 3 <= td.len() {
                            line.push(tag_key([td[i], td[i + 1]], td[i + 2]));
                            i += 3;
                        } else {
                            return fmt_err("truncated tag dictionary");
                        }
                    }
                    if !line.is_empty() {
                        tag_lines.push(line);
                    }
                }
                other => return fmt_err(format!("unknown preservation key {:?}", String::from_utf8_lossy(other))),
            }
        }
        let mut series = vec![Encoding::Null; ds::N];
        let _size = c.itf8()?;
        let n = c.itf8()?;
        for _ in 0..n {
            let k = c.bytes(2)?;
            let e = Encoding::parse(&mut c)?;
            if let Some(i) = SERIES.iter().position(|s| &s[..] == k) {
                series[i] = e;
            }
            // unknown series (e.g. TC, TN from CRAM 1) are ignored
        }
        let mut tags = HashMap::new();
        let _size = c.itf8()?;
        let n = c.itf8()?;
        for _ in 0..n {
            let k = c.itf8()? as u32;
            tags.insert(k, Encoding::parse(&mut c)?);
        }
        Ok(Self { read_names, ap_delta, ref_required, substitution, tag_lines, series, tags })
    }
}

/// A slice's header fields.
#[derive(Clone, Debug)]
pub struct SliceHeader {
    /// Reference ID (-1 unmapped, -2 several: records carry `RI`).
    pub ref_id: i32,
    /// First alignment position (1-based).
    pub start: i32,
    /// Alignment span.
    pub span: i32,
    /// Number of records.
    pub n_records: i32,
    /// Index of the first record in the file.
    pub record_counter: i64,
    /// Number of blocks in the slice.
    pub n_blocks: i32,
    /// Content IDs of the slice's blocks.
    pub content_ids: Vec<i32>,
    /// Content ID of an embedded reference block (-1 when none).
    pub embedded_ref: i32,
    /// MD5 of the reference span the slice covers (zeros when not given).
    pub md5: [u8; 16],
}

impl SliceHeader {
    fn parse(d: &[u8]) -> Result<Self> {
        let mut c = Cursor::new(d);
        let mut h = Self {
            ref_id: c.itf8()?,
            start: c.itf8()?,
            span: c.itf8()?,
            n_records: c.itf8()?,
            record_counter: c.ltf8()?,
            n_blocks: c.itf8()?,
            content_ids: c.itf8_array()?,
            embedded_ref: -1,
            md5: [0; 16],
        };
        if !c.is_empty() {
            h.embedded_ref = c.itf8()?;
            if c.remaining() >= 16 {
                h.md5.copy_from_slice(c.bytes(16)?);
            }
        }
        Ok(h)
    }
}

/// A slice: its header, the core bit stream (decompressed) and its external
/// blocks (still compressed; [`decode_slice`] decompresses only those it reads).
pub struct Slice<'a> {
    /// Header fields.
    pub header: SliceHeader,
    /// The core bit stream.
    pub core: std::borrow::Cow<'a, [u8]>,
    /// External blocks.
    pub external: Vec<RawBlock<'a>>,
}

impl Container {
    /// The compression header and the slices (blocks still compressed).
    pub fn parse(&self) -> Result<(CompressionHeader, Vec<Slice<'_>>)> {
        let crc = self.major >= 3;
        let mut c = Cursor::new(&self.data);
        let chb = read_block(&mut c, crc)?;
        if chb.content_type != block::COMPRESSION_HEADER {
            return fmt_err("container does not start with a compression header");
        }
        let ch = CompressionHeader::parse(&chb.decode()?)?;
        let mut slices = Vec::with_capacity(self.landmarks.len());
        for &lm in &self.landmarks {
            if lm < 0 || lm as usize > self.data.len() {
                return fmt_err("landmark outside container");
            }
            let mut c = Cursor { buf: &self.data, pos: lm as usize };
            let hb = read_block(&mut c, crc)?;
            if hb.content_type != block::SLICE_HEADER {
                return fmt_err("landmark does not point at a slice header");
            }
            let header = SliceHeader::parse(&hb.decode()?)?;
            let mut core_block = None;
            let mut external = Vec::new();
            for _ in 0..header.n_blocks {
                let b = read_block(&mut c, crc)?;
                match b.content_type {
                    block::CORE => core_block = Some(b),
                    block::EXTERNAL => external.push(b),
                    _ => {}
                }
            }
            let core = match core_block {
                Some(b) if b.method == 0 => std::borrow::Cow::Borrowed(b.data),
                Some(b) => std::borrow::Cow::Owned(b.decode()?),
                None => std::borrow::Cow::Borrowed(&[][..]),
            };
            slices.push(Slice { header, core, external });
        }
        Ok((ch, slices))
    }
}

/// What a record walk should produce. Every field is off by default, and
/// each costs only the data series it needs (see the crate docs).
#[derive(Clone, Debug, Default)]
pub struct Want {
    /// Mapping quality.
    pub mapq: bool,
    /// Mate reference, position and flags.
    pub mate: bool,
    /// Template length; for attached mates it is computed from the
    /// alignment ends, as htslib does, so this also walks the CIGAR.
    pub tlen: bool,
    /// Tags to keep, by name (any type).
    pub tags: Vec<[u8; 2]>,
    /// Keep every tag.
    pub all_tags: bool,
    /// Read names (generated as htslib does when the file has none).
    pub names: bool,
    /// CIGAR and alignment end.
    pub cigar: bool,
    /// Bases. Mapped reads in CRAM need a reference in the [`Context`] (or
    /// one embedded in the file); without one, decoding is an
    /// [`Error::Reference`], or with [`Context::require_reference`] false,
    /// bases matching the reference come out as `=`.
    pub seq: bool,
    /// Base qualities.
    pub qual: bool,
    /// Read group (index into [`SamHeader::read_groups`]).
    pub read_group: bool,
    /// Regenerate MD and NM for mapped reads that do not store them, as
    /// samtools does on output (needs a reference).
    pub md_nm: bool,
}

impl Want {
    /// Everything SAM output shows.
    pub fn all() -> Self {
        Self {
            mapq: true,
            mate: true,
            tlen: true,
            tags: Vec::new(),
            all_tags: true,
            names: true,
            cigar: true,
            seq: true,
            qual: true,
            read_group: true,
            md_nm: true,
        }
    }
}

/// What decoding needs besides the slice: the SAM header (reference names
/// and lengths) and a reference for the bases of mapped reads.
///
/// By default a missing reference is an error when mapped reads' bases are
/// wanted from a CRAM file that does not embed it; set `require_reference`
/// to false to get `=` for bases matching the reference instead.
#[derive(Clone, Copy)]
pub struct Context<'a> {
    /// The file's SAM header; needed with a reference.
    pub header: Option<&'a SamHeader>,
    /// Reference sequences.
    pub reference: Option<&'a dyn crate::reference::Reference>,
    /// Prefix of names generated for records stored without one (htslib
    /// uses the file name).
    pub name_prefix: &'a str,
    /// Skip checking reference bases against each slice's MD5 (checked by
    /// default, as htslib does, so a wrong reference is an error rather
    /// than wrong bases).
    pub skip_md5: bool,
    /// Make a missing reference an error ([`Error::Reference`]) when mapped
    /// reads' bases are wanted and the file does not embed it, instead of
    /// giving `=` for bases that match the reference (default: true).
    pub require_reference: bool,
}

impl Default for Context<'_> {
    fn default() -> Self {
        Context { header: None, reference: None, name_prefix: "", skip_md5: false, require_reference: true }
    }
}

/// A decoded record, holding only what was asked for.
#[derive(Clone, Debug, Default)]
pub struct Record {
    /// BAM flags.
    pub flag: u16,
    /// CRAM flags.
    pub cram_flags: u8,
    /// Reference ID (index into [`SamHeader::refs`]; -1 unmapped).
    pub ref_id: i32,
    /// 1-based leftmost position (0 when unmapped and unplaced).
    pub pos: i64,
    /// 1-based last reference position covered; `pos` for unmapped reads
    /// and when the CIGAR was not decoded.
    pub end: i64,
    /// Mapping quality; 255 when not decoded.
    pub mapq: u8,
    /// Read name (empty unless asked for).
    pub name: Vec<u8>,
    /// CIGAR in BAM form: `length << 4 | op`, ops `MIDNSHP=X` as 0-8.
    pub cigar: Vec<u32>,
    /// Mate reference ID (-1 if none or not asked for).
    pub mate_ref: i32,
    /// Mate position (1-based; 0 if none).
    pub mate_pos: i64,
    /// Template length (0 unless asked for).
    pub tlen: i64,
    /// Records to the mate within the slice (attached mates), else -1.
    pub next_frag: i32,
    /// Read group (index into [`SamHeader::read_groups`]), -1 if none.
    pub read_group: i32,
    /// Kept tags in BAM's binary layout, one after another: name (2 bytes),
    /// type, value (strings end in NUL). Read them with [`Record::tags`].
    pub aux: Vec<u8>,
    /// Bases (empty when not decoded or not stored: SAM `*`).
    pub seq: Vec<u8>,
    /// Phred qualities (empty, or all 255, when not stored: SAM `*`).
    pub qual: Vec<u8>,
}

impl Record {
    /// Empties the record for reuse, keeping its buffers' capacity.
    pub fn reset(&mut self) {
        self.flag = 0;
        self.cram_flags = 0;
        self.ref_id = 0;
        self.pos = 0;
        self.end = 0;
        self.mapq = 255;
        self.name.clear();
        self.cigar.clear();
        self.mate_ref = -1;
        self.mate_pos = 0;
        self.tlen = 0;
        self.next_frag = -1;
        self.read_group = -1;
        self.aux.clear();
        self.seq.clear();
        self.qual.clear();
    }

    /// The kept tags, in order.
    /// Paired in sequencing (flag 0x1).
    pub fn is_paired(&self) -> bool {
        self.flag & 0x1 != 0
    }

    /// Both mates aligned properly (0x2).
    pub fn is_proper_pair(&self) -> bool {
        self.flag & 0x2 != 0
    }

    /// Unmapped (0x4).
    pub fn is_unmapped(&self) -> bool {
        self.flag & 0x4 != 0
    }

    /// Mapped (not 0x4).
    pub fn is_mapped(&self) -> bool {
        self.flag & 0x4 == 0
    }

    /// The mate is unmapped (0x8).
    pub fn is_mate_unmapped(&self) -> bool {
        self.flag & 0x8 != 0
    }

    /// On the reverse strand (0x10).
    pub fn is_reverse(&self) -> bool {
        self.flag & 0x10 != 0
    }

    /// The mate is on the reverse strand (0x20).
    pub fn is_mate_reverse(&self) -> bool {
        self.flag & 0x20 != 0
    }

    /// First read of a pair (0x40).
    pub fn is_read1(&self) -> bool {
        self.flag & 0x40 != 0
    }

    /// Second read of a pair (0x80).
    pub fn is_read2(&self) -> bool {
        self.flag & 0x80 != 0
    }

    /// Secondary alignment (0x100).
    pub fn is_secondary(&self) -> bool {
        self.flag & 0x100 != 0
    }

    /// Failed quality checks (0x200).
    pub fn is_qc_fail(&self) -> bool {
        self.flag & 0x200 != 0
    }

    /// PCR or optical duplicate (0x400).
    pub fn is_duplicate(&self) -> bool {
        self.flag & 0x400 != 0
    }

    /// Supplementary alignment (0x800).
    pub fn is_supplementary(&self) -> bool {
        self.flag & 0x800 != 0
    }

    /// Neither secondary nor supplementary: each read once.
    pub fn is_primary(&self) -> bool {
        self.flag & 0x900 == 0
    }

    /// Name of the reference sequence the record is on (None: unplaced).
    pub fn ref_name<'h>(&self, header: &'h SamHeader) -> Option<&'h str> {
        header.refs.get(usize::try_from(self.ref_id).ok()?).map(|x| x.0.as_str())
    }

    /// Name of the mate's reference sequence (None: unplaced or unknown).
    pub fn mate_ref_name<'h>(&self, header: &'h SamHeader) -> Option<&'h str> {
        header.refs.get(usize::try_from(self.mate_ref).ok()?).map(|x| x.0.as_str())
    }

    /// Iterates over the tags (needs them decoded: [`Want::tags`] or
    /// [`Want::all_tags`]).
    pub fn tags(&self) -> Tags<'_> {
        Tags(&self.aux)
    }

    /// Value of a kept tag, in BAM binary form (strings end in NUL).
    pub fn tag(&self, name: &[u8; 2]) -> Option<&[u8]> {
        self.tags().find(|t| &t.name == name).map(|t| t.value)
    }

    /// Value of an integer tag (any integer type).
    pub fn tag_int(&self, name: &[u8; 2]) -> Option<i64> {
        self.tags().find(|t| &t.name == name).and_then(|t| t.int())
    }

    /// Value of a string tag (`Z` or `H`), without its NUL.
    pub fn tag_str(&self, name: &[u8; 2]) -> Option<&[u8]> {
        self.tags().find(|t| &t.name == name && matches!(t.ty, b'Z' | b'H')).map(|t| t.value.strip_suffix(&[0]).unwrap_or(t.value))
    }

    /// Bases of the read on the reference: M, D, N, = and X operations.
    pub fn ref_len(&self) -> i64 {
        self.cigar.iter().filter(|&&c| matches!(c & 15, 0 | 2 | 3 | 7 | 8)).map(|&c| (c >> 4) as i64).sum()
    }
}

/// Decoded records in reusable storage: decoding into it again reuses the
/// records and their buffers instead of allocating new ones, which matters
/// for the hundreds of millions of records in a Hi-C file. Dereferences to
/// the records decoded since the last [`clear`](Records::clear).
#[derive(Default)]
pub struct Records {
    recs: Vec<Record>,
    n: usize,
}

impl Records {
    /// An empty buffer.
    pub fn new() -> Self {
        Self::default()
    }

    /// Forgets the records (their storage is kept).
    pub fn clear(&mut self) {
        self.n = 0;
    }

    /// The next record, reset.
    pub(crate) fn push(&mut self) -> &mut Record {
        if self.n == self.recs.len() {
            self.recs.push(Record { mapq: 255, mate_ref: -1, next_frag: -1, read_group: -1, ..Default::default() });
        } else {
            self.recs[self.n].reset();
        }
        self.n += 1;
        &mut self.recs[self.n - 1]
    }

    /// The records as an owned vector (moves them out; the buffer is emptied).
    pub fn into_vec(mut self) -> Vec<Record> {
        self.recs.truncate(self.n);
        self.recs
    }
}

impl std::ops::Deref for Records {
    type Target = [Record];
    fn deref(&self) -> &[Record] {
        &self.recs[..self.n]
    }
}

impl std::ops::DerefMut for Records {
    fn deref_mut(&mut self) -> &mut [Record] {
        &mut self.recs[..self.n]
    }
}

/// One tag of a record.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Tag<'a> {
    /// Two-letter name.
    pub name: [u8; 2],
    /// BAM type: `A c C s S i I f d Z H B`.
    pub ty: u8,
    /// Value in BAM binary form (little-endian numbers; strings end in NUL;
    /// arrays are subtype, count, values).
    pub value: &'a [u8],
}

impl Tag<'_> {
    /// The value of an integer tag.
    pub fn int(&self) -> Option<i64> {
        let v = self.value;
        Some(match self.ty {
            b'c' => *v.first()? as i8 as i64,
            b'C' => *v.first()? as i64,
            b's' => i16::from_le_bytes(v.get(..2)?.try_into().ok()?) as i64,
            b'S' => u16::from_le_bytes(v.get(..2)?.try_into().ok()?) as i64,
            b'i' => i32::from_le_bytes(v.get(..4)?.try_into().ok()?) as i64,
            b'I' => u32::from_le_bytes(v.get(..4)?.try_into().ok()?) as i64,
            _ => return None,
        })
    }
}

/// Size of a tag value at the start of `v` (BAM binary form).
pub fn aux_value_len(ty: u8, v: &[u8]) -> Option<usize> {
    Some(match ty {
        b'A' | b'c' | b'C' => 1,
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        b'd' => 8,
        b'Z' | b'H' => v.iter().position(|&b| b == 0).map_or(v.len(), |i| i + 1),
        b'B' => {
            let size = match *v.first()? {
                b'c' | b'C' | b'A' => 1,
                b's' | b'S' => 2,
                b'i' | b'I' | b'f' => 4,
                _ => return None,
            };
            5 + size * u32::from_le_bytes(v.get(1..5)?.try_into().ok()?) as usize
        }
        _ => return None,
    })
}

/// Iterator over a record's tags.
#[derive(Clone)]
pub struct Tags<'a>(&'a [u8]);

impl<'a> Tags<'a> {
    /// The tags of a BAM-layout buffer.
    pub fn new(aux: &'a [u8]) -> Self {
        Tags(aux)
    }
}

impl<'a> Iterator for Tags<'a> {
    type Item = Tag<'a>;

    fn next(&mut self) -> Option<Tag<'a>> {
        if self.0.len() < 3 {
            return None;
        }
        let (name, ty) = ([self.0[0], self.0[1]], self.0[2]);
        let rest = &self.0[3..];
        let n = aux_value_len(ty, rest)?.min(rest.len());
        self.0 = &rest[n..];
        Some(Tag { name, ty, value: &rest[..n] })
    }
}

/// CIGAR operations.
pub mod cigar {
    /// Alignment match.
    pub const M: u32 = 0;
    /// Insertion.
    pub const I: u32 = 1;
    /// Deletion.
    pub const D: u32 = 2;
    /// Reference skip.
    pub const N: u32 = 3;
    /// Soft clip.
    pub const S: u32 = 4;
    /// Hard clip.
    pub const H: u32 = 5;
    /// Padding.
    pub const P: u32 = 6;
    /// The operation letters, by code.
    pub const LETTERS: &[u8; 9] = b"MIDNSHP=X";
}

const CF_QUAL: u8 = 0x1;
const CF_DETACHED: u8 = 0x2;
const CF_DOWNSTREAM: u8 = 0x4;
const CF_NO_SEQ: u8 = 0x8;
const CF_EXPLICIT_TLEN: u8 = 0x10;

/// Which series and tags a walk must decode.
struct Plan {
    d: [bool; ds::N],
    tags: HashMap<u32, (bool, bool)>, // key -> (decode, keep)
    walk: bool,
}

const CIGAR_SERIES: [usize; 11] =
    [ds::RL, ds::FN, ds::FC, ds::FP, ds::DL, ds::RS, ds::HC, ds::PD, ds::IN, ds::SC, ds::BB];

fn plan(ch: &CompressionHeader, want: &Want) -> Plan {
    let mut d = [false; ds::N];
    let on = |s: &[usize], d: &mut [bool; ds::N]| s.iter().for_each(|&i| d[i] = true);
    on(&[ds::BF, ds::CF, ds::RI, ds::AP], &mut d);
    if want.mapq {
        on(&[ds::MQ], &mut d);
    }
    if want.names {
        on(&[ds::RN, ds::MF, ds::NF], &mut d);
    }
    if want.read_group {
        on(&[ds::RG], &mut d);
    }
    if want.mate || want.tlen {
        on(&[ds::MF, ds::NS, ds::NP, ds::NF], &mut d);
    }
    if want.tlen {
        on(&[ds::TS], &mut d);
    }
    if want.cigar || want.tlen || want.seq || want.md_nm {
        on(&CIGAR_SERIES, &mut d);
    }
    if want.seq || want.md_nm {
        on(&[ds::BA, ds::BS, ds::RL], &mut d);
    }
    if want.qual {
        on(&[ds::QS, ds::QQ, ds::RL, ds::FN, ds::FC, ds::FP], &mut d);
    }
    if want.md_nm {
        on(&[ds::TL], &mut d);
    }
    let cf_key = |k: u32| k >> 8 == (b'c' as u32) << 8 | b'F' as u32;
    let mut tags: HashMap<u32, (bool, bool)> = ch
        .tags
        .iter()
        .map(|(&k, e)| {
            let keep = want.all_tags || want.tags.iter().any(|n| tag_key(*n, 0) >> 8 == k >> 8);
            let keep = keep && !(want.md_nm && cf_key(k));
            (k, (keep || e.reads_core() || (want.md_nm && cf_key(k)), keep))
        })
        .collect();
    for (s, e) in ch.series.iter().enumerate() {
        if e.reads_core() {
            d[s] = true;
        }
    }
    let mut walk;
    loop {
        // blocks read by anything decoded
        let mut ids = Vec::new();
        for (s, e) in ch.series.iter().enumerate() {
            if d[s] {
                e.external_ids(&mut ids);
            }
        }
        for (k, e) in &ch.tags {
            if tags[k].0 {
                e.external_ids(&mut ids);
            }
        }
        let mut changed = false;
        for (s, e) in ch.series.iter().enumerate() {
            if !d[s] {
                let mut mine = Vec::new();
                e.external_ids(&mut mine);
                if mine.iter().any(|i| ids.contains(i)) {
                    d[s] = true;
                    changed = true;
                }
            }
        }
        for (k, e) in &ch.tags {
            if !tags[k].0 {
                let mut mine = Vec::new();
                e.external_ids(&mut mine);
                if mine.iter().any(|i| ids.contains(i)) {
                    tags.get_mut(k).expect("tag").0 = true;
                    changed = true;
                }
            }
        }
        // structure the decoded series depend on
        let any_tag = tags.values().any(|t| t.0);
        if any_tag && !d[ds::TL] {
            d[ds::TL] = true;
            changed = true;
        }
        walk = FEATURE_SERIES.iter().any(|&s| d[s]) || d[ds::BA] || d[ds::QS];
        if walk && !(d[ds::FN] && d[ds::FC] && d[ds::FP]) {
            on(&[ds::FN, ds::FC, ds::FP], &mut d);
            changed = true;
        }
        if (d[ds::BA] || d[ds::QS]) && !d[ds::RL] {
            d[ds::RL] = true;
            changed = true;
        }
        if !changed {
            break;
        }
    }
    Plan { d, tags, walk }
}

impl Plan {
    /// Content IDs of the external blocks this plan reads.
    fn external_ids_of(&self, ch: &CompressionHeader) -> Vec<i32> {
        let mut ids = Vec::new();
        for (s, e) in ch.series.iter().enumerate() {
            if self.d[s] {
                e.external_ids(&mut ids);
            }
        }
        for (k, e) in &ch.tags {
            if self.tags.get(k).is_some_and(|t| t.0) {
                e.external_ids(&mut ids);
            }
        }
        ids.sort_unstable();
        ids.dedup();
        ids
    }
}

/// Reference bases available to a slice: 1-based positions `start..=end`.
#[derive(Clone)]
struct RefWin {
    bases: std::sync::Arc<Vec<u8>>,
    start: i64,
    end: i64,
}

impl RefWin {
    /// Base at 0-based position `p` ('N' outside the window).
    #[inline]
    fn at(&self, p: i64) -> u8 {
        usize::try_from(p + 1 - self.start).ok().and_then(|i| self.bases.get(i)).copied().unwrap_or(b'N')
    }

    fn slice(&self, p: i64, n: i64) -> &[u8] {
        let i = (p + 1 - self.start).clamp(0, self.bases.len() as i64) as usize;
        let j = (i as i64 + n).clamp(0, self.bases.len() as i64) as usize;
        &self.bases[i..j]
    }
}

/// A tag of a tag-dictionary line: name, type, decode, keep, encoding.
type TagSlot<'a> = ([u8; 2], u8, bool, bool, Option<&'a Encoding>);

/// Buffers reused from record to record.
#[derive(Default)]
struct Scratch {
    md: Vec<u8>,
    cigar: Vec<u32>,
    tmp: Vec<u8>,
}

/// Per-record state for resolving attached mates.
#[derive(Clone, Copy)]
struct Xref {
    mate_line: i64,
    tlen_set: bool,
    explicit_tlen: Option<i64>,
    mate_flags: i32,
    has_name: bool,
}

/// Decodes the records of one slice with no reference: wanting the bases of
/// mapped reads is an error unless the file embeds the reference (see
/// [`decode_slice_with`] and [`Context`]).
pub fn decode_slice(ch: &CompressionHeader, slice: &Slice, want: &Want) -> Result<Vec<Record>> {
    decode_slice_with(ch, slice, want, &Context::default())
}

fn beyond() -> Error {
    Error::Format("CIGAR extends beyond the slice's reference span".into())
}

fn base_index(b: u8) -> usize {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// Decodes the records of one slice, with a header and reference.
pub fn decode_slice_with(ch: &CompressionHeader, slice: &Slice, want: &Want, ctx: &Context) -> Result<Vec<Record>> {
    let mut out = Records::new();
    decode_slice_into(ch, slice, want, ctx, &mut out)?;
    Ok(out.into_vec())
}

/// Decodes the records of one slice and appends them to `out`, reusing its
/// storage (see [`Records`]).
pub fn decode_slice_into(ch: &CompressionHeader, slice: &Slice, want: &Want, ctx: &Context, out: &mut Records) -> Result<()> {
    let base = out.n;
    let p = plan(ch, want);
    let e = &ch.series;
    let mut st = Streams::new(&slice.core, slice.external.clone());
    let sh = &slice.header;
    let n = sh.n_records.max(0) as usize;
    let xref = p.d[ds::NF] || p.d[ds::MF];
    let mut xs: Vec<Xref> = Vec::with_capacity(if xref { n } else { 0 });
    let mut last = sh.start as i64;
    let mut buf = Vec::new();
    let unknown_rg = ctx.header.and_then(|h| {
        (h.read_groups.last().map(String::as_str) == Some("UNKNOWN")).then(|| h.read_groups.len() as i32 - 1)
    });
    let ref_len = |id: i32| -> i64 {
        ctx.header.and_then(|h| h.refs.get(id as usize)).map(|r| r.1 as i64).unwrap_or(i64::MAX / 4)
    };
    // reference bases for mapped reads
    let need_ref = (want.seq || want.md_nm) && sh.ref_id != -1 && (ch.ref_required || sh.embedded_ref >= 0);
    let load = |id: i32, start: i64, span: i64, whole: bool| -> Result<Option<RefWin>> {
        if id < 0 {
            return Ok(None);
        }
        let len = ref_len(id);
        if sh.embedded_ref >= 0 && sh.ref_id >= 0 {
            let Some(b) = slice.external.iter().find(|b| b.content_id == sh.embedded_ref) else {
                return fmt_err("embedded reference block missing");
            };
            let bases = std::sync::Arc::new(b.decode()?);
            return Ok(Some(RefWin { bases, start, end: (start + span - 1).min(len) }));
        }
        let (Some(r), Some(h)) = (ctx.reference, ctx.header) else {
            if ctx.require_reference {
                let name = ctx.header.and_then(|h| h.refs.get(id as usize)).map_or("?", |x| x.0.as_str());
                return Err(Error::Reference(format!(
                    "the bases of reads mapped to {name} are stored against the reference, which the file does not include: give the reference (Context::reference and Context::header; -T REF.fa on the command line), or set Context::require_reference to false for '=' bases"
                )));
            }
            return Ok(None);
        };
        let Some((name, ln)) = h.refs.get(id as usize) else {
            return Err(Error::Reference(format!("reference ID {id} not in the header")));
        };
        if whole {
            // a slice over several sequences: the whole one, cached
            let bases = r.sequence(name, *ln)?;
            return Ok(Some(RefWin { bases, start: 1, end: *ln as i64 }));
        }
        let start = start.max(1);
        let end = (start + span - 1).min(*ln as i64);
        let mut bases = Vec::with_capacity((end - start + 1).max(0) as usize);
        r.fetch(name, (start - 1) as u64, end.max(0) as u64, &mut bases)?;
        if !ctx.skip_md5 && sh.ref_id >= 0 && sh.md5 != [0; 16] {
            use md5::Digest;
            let got: [u8; 16] = md5::Md5::digest(&bases).into();
            if got != sh.md5 {
                return Err(Error::Reference(format!(
                    "{name}:{start}-{end} does not match the MD5 stored in the file (wrong reference?)"
                )));
            }
        }
        Ok(Some(RefWin { bases: std::sync::Arc::new(bases), start, end }))
    };
    let mut refw = if need_ref && sh.ref_id >= 0 { load(sh.ref_id, sh.start as i64, sh.span as i64, false)? } else { None };
    // each tag line resolved once: (name, type, decode, keep, encoding)
    let lines: Vec<Vec<TagSlot>> = if p.d[ds::TL] {
        ch.tag_lines
            .iter()
            .map(|line| {
                line.iter()
                    .map(|&k| {
                        let (dec, keep) = p.tags.get(&k).copied().unwrap_or((false, false));
                        ([(k >> 16) as u8, (k >> 8) as u8], k as u8, dec, keep, ch.tags.get(&k))
                    })
                    .collect()
            })
            .collect()
    } else {
        Vec::new()
    };
    let mut scratch = Scratch::default();
    // every decoded series resolved to a direct source
    let mut src: [Src; ds::N] = [Src::Null; ds::N];
    for (i, enc) in e.iter().enumerate() {
        if p.d[i] {
            src[i] = st.resolve(enc)?;
        }
    }
    let mut refw_id = sh.ref_id;
    // a slice over several sequences: each whole sequence asked for once
    // (UC-01: reads alternating between sequences asked for one each time)
    let mut wholes: HashMap<i32, Option<RefWin>> = HashMap::new();
    for rec in 0..n {
        let r = out.push();
        let mut x = Xref { mate_line: -1, tlen_set: false, explicit_tlen: None, mate_flags: 0, has_name: false };
        r.flag = st.int_src(&src[ds::BF])? as u16;
        let cf = st.int_src(&src[ds::CF])? as u8;
        r.cram_flags = cf;
        r.ref_id = if sh.ref_id == -2 { st.int_src(&src[ds::RI])? } else { sh.ref_id };
        if need_ref && sh.ref_id == -2 && r.ref_id >= 0 && r.ref_id != refw_id {
            refw = match wholes.get(&r.ref_id) {
                Some(w) => w.clone(),
                None => {
                    let w = load(r.ref_id, 1, ref_len(r.ref_id), true)?;
                    wholes.insert(r.ref_id, w.clone());
                    w
                }
            };
            refw_id = r.ref_id;
        }
        let rl = if p.d[ds::RL] {
            let v = st.int_src(&src[ds::RL])?;
            if v < 0 {
                return fmt_err("negative read length");
            }
            v as usize
        } else {
            0
        };
        let ap = st.int_src(&src[ds::AP])? as i64;
        r.pos = if ch.ap_delta { last + ap } else { ap };
        last = r.pos;
        r.end = r.pos;
        if p.d[ds::RG] {
            let g = st.int_src(&src[ds::RG])?;
            r.read_group = if g < 0 || Some(g) == unknown_rg { -1 } else { g };
        }
        let read_name = |st: &mut Streams, r: &mut Record, x: &mut Xref, buf: &mut Vec<u8>| -> Result<()> {
            if want.names {
                st.bytes(&e[ds::RN], 0, &mut r.name)?;
                x.has_name = !r.name.is_empty();
            } else {
                buf.clear();
                st.bytes(&e[ds::RN], 0, buf)?;
            }
            Ok(())
        };
        if ch.read_names && p.d[ds::RN] {
            read_name(&mut st, r, &mut x, &mut buf)?;
        }
        if cf & CF_DETACHED != 0 {
            if p.d[ds::MF] {
                x.mate_flags = st.int_src(&src[ds::MF])?;
            }
            if !ch.read_names && p.d[ds::RN] {
                read_name(&mut st, r, &mut x, &mut buf)?;
            }
            if p.d[ds::NS] {
                r.mate_ref = st.int_src(&src[ds::NS])?;
            }
            if p.d[ds::NP] {
                r.mate_pos = st.int_src(&src[ds::NP])? as i64;
            }
            if p.d[ds::TS] {
                r.tlen = st.int_src(&src[ds::TS])? as i64;
                x.tlen_set = true;
            }
        } else if cf & CF_DOWNSTREAM != 0 {
            if p.d[ds::NF] {
                let nf = st.int_src(&src[ds::NF])?;
                r.next_frag = nf;
                x.mate_line = rec as i64 + nf as i64 + 1;
            }
            if cf & CF_EXPLICIT_TLEN != 0 && p.d[ds::TS] {
                x.explicit_tlen = Some(st.int_src(&src[ds::TS])? as i64);
            }
        } else if cf & CF_EXPLICIT_TLEN != 0 && p.d[ds::TS] {
            x.explicit_tlen = Some(st.int_src(&src[ds::TS])? as i64);
        }
        let (mut has_md, mut has_nm) = (false, false);
        if p.d[ds::TL] {
            let tl = st.int_src(&src[ds::TL])?;
            let Some(line) = lines.get(tl.max(0) as usize) else {
                return fmt_err(format!("tag line {tl} not in dictionary"));
            };
            for &(name, ty, dec, keep, enc) in line {
                match &name {
                    b"MD" => has_md = true,
                    b"NM" => has_nm = true,
                    _ => {}
                }
                if keep {
                    let Some(enc) = enc else { return fmt_err("tag without an encoding") };
                    r.aux.extend_from_slice(&[name[0], name[1], ty]);
                    st.bytes(enc, 0, &mut r.aux)?;
                } else if dec {
                    let Some(enc) = enc else { return fmt_err("tag without an encoding") };
                    buf.clear();
                    st.bytes(enc, 0, &mut buf)?;
                    if want.md_nm && &name == b"cF" && ty == b'C' && buf.len() == 1 {
                        // htslib's marker: MD (bit 1) or NM (bit 2) absent on purpose
                        has_md |= buf[0] & 1 != 0;
                        has_nm |= buf[0] & 2 != 0;
                    }
                }
            }
        }
        if r.flag & 0x4 == 0 {
            let reflen = ref_len(r.ref_id);
            mapped(&mut st, &src, ch, &p, want, r, cf, rl, refw.as_ref(), reflen, has_md, has_nm, &mut scratch)?;
        } else {
            r.mapq = 0;
            if p.d[ds::BA] && rl > 0 {
                if want.seq {
                    st.bytes(&e[ds::BA], rl, &mut r.seq)?;
                } else {
                    buf.clear();
                    st.bytes(&e[ds::BA], rl, &mut buf)?;
                }
            }
            if cf & CF_QUAL != 0 {
                if p.d[ds::QS] {
                    st.bytes(&e[ds::QS], rl, &mut r.qual)?;
                    if !want.qual {
                        r.qual.clear();
                    }
                }
            } else if want.qual {
                r.qual.resize(rl, 255);
            }
        }
        if xref {
            xs.push(x);
        }
    }
    let recs = &mut out.recs[base..base + n];
    if xref {
        resolve_mates(recs, &mut xs, want)?;
    }
    if want.names && !ch.read_names {
        for i in 0..recs.len() {
            if !recs[i].name.is_empty() {
                continue;
            }
            let ml = xs.get(i).map_or(-1, |x| x.mate_line);
            let mut name = std::mem::take(&mut recs[i].name);
            if ml >= 0 && (ml as usize) < recs.len() && xs[ml as usize].has_name {
                name.extend_from_slice(&recs[ml as usize].name);
            } else {
                name.extend_from_slice(ctx.name_prefix.as_bytes());
                name.push(b':');
                let k = if ml >= 0 && (ml as usize) < i { ml } else { i as i64 };
                crate::sam::num(&mut name, sh.record_counter + k + 1);
            }
            recs[i].name = name;
        }
    }
    Ok(())
}

/// Mates within the slice: positions, flags and template lengths, as
/// htslib's `cram_decode_slice_xref`.
fn resolve_mates(out: &mut [Record], xs: &mut [Xref], want: &Want) -> Result<()> {
    let n = out.len() as i64;
    for rec in 0..out.len() {
        let ml = xs[rec].mate_line;
        if ml >= 0 {
            if ml >= n {
                return fmt_err(format!("mate line {ml} outside the slice"));
            }
            if !xs[rec].tlen_set {
                // first segment of a template: link the chain into a cycle
                let (id1, mut id2) = (rec, rec);
                let (mut aleft, mut aright) = (out[rec].pos, out[rec].end);
                let mut same_ref = out[rec].ref_id != -1;
                let mut left_cnt = 0;
                loop {
                    let o = &out[id2];
                    if aleft > o.pos {
                        aleft = o.pos;
                        left_cnt = 1;
                    } else if aleft == o.pos {
                        left_cnt += 1;
                    }
                    aright = aright.max(o.end);
                    if xs[id2].mate_line == -1 {
                        xs[id2].mate_line = rec as i64;
                        break;
                    }
                    let next = xs[id2].mate_line;
                    if next <= id2 as i64 || next >= n {
                        return fmt_err("mate lines out of order");
                    }
                    id2 = next as usize;
                    if out[id2].ref_id != out[rec].ref_id {
                        same_ref = false;
                    }
                    if id2 == id1 {
                        break;
                    }
                }
                let tlen = aright - aleft + 1;
                let mut id = rec;
                loop {
                    let t = if !want.tlen || !same_ref {
                        0
                    } else if out[id].pos == aleft && (left_cnt == 1 || out[id].flag & 0x40 != 0) {
                        tlen
                    } else {
                        -tlen
                    };
                    out[id].tlen = t;
                    xs[id].tlen_set = true;
                    id = xs[id].mate_line as usize;
                    if id == id1 {
                        break;
                    }
                }
            }
            let m = xs[rec].mate_line as usize;
            let (m_pos, m_ref, m_flag) = (out[m].pos, out[m].ref_id, out[m].flag);
            let r = &mut out[rec];
            r.mate_pos = m_pos;
            r.mate_ref = m_ref;
            r.flag |= 0x1;
            if m_flag & 0x4 != 0 {
                r.flag |= 0x8;
                r.tlen = 0;
            }
            if r.flag & 0x4 != 0 {
                r.tlen = 0;
            }
            if m_flag & 0x10 != 0 {
                r.flag |= 0x20;
            }
        } else {
            let r = &mut out[rec];
            if xs[rec].mate_flags & 1 != 0 {
                r.flag |= 0x1 | 0x20;
            }
            if xs[rec].mate_flags & 2 != 0 {
                r.flag |= 0x8;
            }
            if r.flag & 0x1 == 0 {
                r.mate_ref = -1;
            }
        }
        if !want.tlen && !xs[rec].tlen_set {
            out[rec].tlen = 0;
        }
    }
    for (r, x) in out.iter_mut().zip(xs.iter()) {
        if let Some(t) = x.explicit_tlen {
            r.tlen = t;
        }
    }
    Ok(())
}

/// The read features of a mapped record: CIGAR, bases, qualities and MD/NM
/// (htslib's `cram_decode_seq`), then MQ and the quality array.
#[allow(clippy::too_many_arguments)]
fn mapped(
    st: &mut Streams,
    src: &[Src; ds::N],
    ch: &CompressionHeader,
    p: &Plan,
    want: &Want,
    r: &mut Record,
    cf: u8,
    rl: usize,
    refw: Option<&RefWin>,
    reflen: i64,
    has_md: bool,
    has_nm: bool,
    scratch: &mut Scratch,
) -> Result<()> {
    use cigar::*;
    let e = &ch.series;
    let refw = refw.filter(|_| r.ref_id >= 0);
    let mut decode_md = want.md_nm && refw.is_some() && !has_md;
    let mut decode_nm = want.md_nm && refw.is_some() && !has_nm;
    if cf & CF_NO_SEQ != 0 {
        decode_md = false;
        decode_nm = false;
    }
    let fill = want.seq;
    let mut seq = std::mem::take(&mut r.seq);
    if fill {
        seq.resize(rl, if refw.is_some() { b'N' } else { b'=' });
    }
    let quals = p.d[ds::QS];
    let mut qual = std::mem::take(&mut r.qual);
    if quals {
        qual.resize(rl, if cf & CF_QUAL == 0 { 255 } else { 0 });
    }
    let fill30 = |qual: &mut Vec<u8>| {
        if cf & CF_QUAL == 0 && qual.first() == Some(&255) {
            qual.iter_mut().for_each(|q| *q = 30);
        }
    };
    let md = &mut scratch.md;
    md.clear();
    let mut md_dist: i64 = 0;
    let mut nm: i64 = 0;
    let put_num = |md: &mut Vec<u8>, v: i64| crate::sam::num(md, v as u32 as i64);
    let cig = &mut scratch.cigar;
    cig.clear();
    let (mut cig_op, mut cig_len) = (M, 0u32);
    let mut ref_pos = r.pos - 1;
    let mut seq_pos: i64 = 1;
    let mut prev_pos: i64 = 0;
    let tmp = &mut scratch.tmp;
    let rli = rl as i64;
    macro_rules! flush_unless {
        ($op:expr) => {
            if cig_len > 0 && cig_op != $op {
                cig.push(cig_len << 4 | cig_op);
                cig_len = 0;
            }
        };
    }
    // copy reference bases into the read for a run of `frag` matches
    let matches = |seq: &mut Vec<u8>, md: &mut Vec<u8>, md_dist: &mut i64, nm: &mut i64, ref_pos: i64, seq_pos: i64, frag: i64, at_end: bool| -> Result<bool> {
        let Some(w) = refw else { return Ok(true) };
        if ref_pos + frag > reflen {
            let rlen = reflen - ref_pos;
            if rlen > 0 {
                if !at_end && ref_pos + rlen > w.end {
                    return Err(beyond());
                }
                if fill && (!at_end || seq_pos - 1 + rlen < rli) {
                    for i in 0..rlen {
                        if let Some(b) = seq.get_mut((seq_pos - 1 + i) as usize) {
                            *b = w.at(ref_pos + i);
                        }
                    }
                }
                if fill && frag - rlen > 0 {
                    for i in rlen..frag {
                        if let Some(b) = seq.get_mut((seq_pos - 1 + i) as usize) {
                            *b = b'N';
                        }
                    }
                }
            } else if fill {
                for b in seq.iter_mut().skip((seq_pos - 1).max(0) as usize) {
                    *b = b'N';
                }
            }
            if *md_dist >= 0 {
                *md_dist += frag;
            }
            return Ok(false);
        }
        if frag > 0 && ref_pos + frag > w.end {
            return Err(beyond());
        }
        let refs = w.slice(ref_pos, frag);
        if decode_md || decode_nm {
            if refs.contains(&b'N') {
                for &b in refs {
                    if b == b'N' {
                        if decode_md {
                            put_num(md, *md_dist);
                            md.push(b'N');
                            *md_dist = 0;
                        }
                        *nm += 1;
                    } else {
                        *md_dist += 1;
                    }
                }
            } else {
                *md_dist += frag;
            }
        }
        if fill {
            let s = (seq_pos - 1) as usize;
            let k = refs.len().min(seq.len().saturating_sub(s));
            seq[s..s + k].copy_from_slice(&refs[..k]);
        }
        Ok(true)
    };
    if p.walk {
        let nf = st.int_src(&src[ds::FN])?;
        for _ in 0..nf.max(0) {
            let op = st.byte_src(&src[ds::FC])?;
            let pos = st.int_src(&src[ds::FP])? as i64 + prev_pos;
            if pos <= 0 {
                return fmt_err(format!("feature position {pos} before the read"));
            }
            if pos > seq_pos {
                if pos > rli + 1 {
                    return fmt_err("feature position past the read end");
                }
                let frag = pos - seq_pos;
                matches(&mut seq, md, &mut md_dist, &mut nm, ref_pos, seq_pos, frag, false)?;
                flush_unless!(M);
                cig_op = M;
                cig_len += frag as u32;
                ref_pos += frag;
                seq_pos = pos;
            }
            prev_pos = pos;
            let at = (pos - 1) as usize;
            match op {
                b'S' => {
                    if cig_len > 0 {
                        cig.push(cig_len << 4 | cig_op);
                        cig_len = 0;
                    }
                    if p.d[ds::SC] {
                        tmp.clear();
                        st.bytes(&e[ds::SC], 0, tmp)?;
                        if fill && rl > 0 {
                            put(&mut seq, at, tmp);
                        }
                        cig.push((tmp.len() as u32) << 4 | S);
                        cig_op = S;
                        seq_pos += tmp.len() as i64;
                    }
                }
                b'X' => {
                    flush_unless!(M);
                    if p.d[ds::BS] {
                        let code = (st.byte_src(&src[ds::BS])? & 3) as usize;
                        match refw {
                            Some(w) if ref_pos < reflen => {
                                let call = if ref_pos < w.end { w.at(ref_pos) } else { b'N' };
                                if fill && at < rl {
                                    seq[at] = ch.substitution[base_index(call)][code];
                                }
                                if decode_md {
                                    put_num(md, md_dist);
                                    md.push(call);
                                    md_dist = 0;
                                }
                            }
                            _ => {
                                if fill && at < rl {
                                    seq[at] = ch.substitution[4][code];
                                }
                                if decode_md || decode_nm {
                                    if md_dist >= 0 && decode_md {
                                        put_num(md, md_dist);
                                    }
                                    md_dist = -1;
                                    nm -= 1;
                                }
                            }
                        }
                    }
                    cig_op = M;
                    nm += 1;
                    cig_len += 1;
                    seq_pos += 1;
                    ref_pos += 1;
                }
                b'D' => {
                    flush_unless!(D);
                    if p.d[ds::DL] {
                        let len = st.int_src(&src[ds::DL])? as i64;
                        if decode_md || decode_nm {
                            let w = refw.expect("MD needs the reference");
                            if ref_pos + len > w.end {
                                return Err(beyond());
                            }
                            if md_dist >= 0 && decode_md {
                                put_num(md, md_dist);
                            }
                            if ref_pos + len <= reflen {
                                if decode_md {
                                    md.push(b'^');
                                    md.extend_from_slice(w.slice(ref_pos, len));
                                    md_dist = 0;
                                }
                                nm += len;
                            } else {
                                if reflen >= ref_pos {
                                    if decode_md {
                                        md.push(b'^');
                                        md.extend_from_slice(w.slice(ref_pos, reflen - ref_pos));
                                        put_num(md, 0);
                                    }
                                    nm += reflen - ref_pos;
                                }
                                md_dist = -1;
                            }
                        }
                        cig_op = D;
                        cig_len += len as u32;
                        ref_pos += len;
                    }
                }
                b'I' => {
                    flush_unless!(I);
                    if p.d[ds::IN] {
                        tmp.clear();
                        st.bytes(&e[ds::IN], 0, tmp)?;
                        if fill && rl > 0 {
                            put(&mut seq, at, tmp);
                        }
                        let k = tmp.len() as i64;
                        cig_op = I;
                        cig_len += k as u32;
                        seq_pos += k;
                        nm += k;
                    }
                }
                b'i' => {
                    flush_unless!(I);
                    if p.d[ds::BA] {
                        let b = st.byte_src(&src[ds::BA])?;
                        if fill && at < rl {
                            seq[at] = b;
                        }
                    }
                    cig_op = I;
                    cig_len += 1;
                    seq_pos += 1;
                    nm += 1;
                }
                b'b' => {
                    flush_unless!(M);
                    let mut len = 1i64;
                    if p.d[ds::BB] {
                        tmp.clear();
                        st.bytes(&e[ds::BB], 0, tmp)?;
                        len = tmp.len() as i64;
                        if fill && rl > 0 {
                            put(&mut seq, at, tmp);
                        }
                        if decode_md || decode_nm {
                            if md_dist >= 0 && decode_md {
                                put_num(md, md_dist);
                            }
                            let mut xi = 0;
                            while xi < len {
                                if xi > 0 && decode_md {
                                    put_num(md, 0);
                                }
                                match refw {
                                    Some(w) if ref_pos + xi < reflen => {
                                        if decode_md {
                                            if ref_pos + xi > w.end {
                                                return Err(beyond());
                                            }
                                            md.push(w.at(ref_pos + xi));
                                        }
                                    }
                                    // past the reference end (htslib then resets md_dist below)
                                    _ => break,
                                }
                                xi += 1;
                            }
                            nm += xi;
                            md_dist = 0;
                        }
                    }
                    cig_op = M;
                    cig_len += len as u32;
                    seq_pos += len;
                    ref_pos += len;
                }
                b'q' => {
                    flush_unless!(M);
                    if p.d[ds::QQ] {
                        if quals {
                            fill30(&mut qual);
                        }
                        tmp.clear();
                        st.bytes(&e[ds::QQ], 0, tmp)?;
                        if quals {
                            put(&mut qual, at, tmp);
                        }
                    }
                    cig_op = M;
                }
                b'B' => {
                    flush_unless!(M);
                    if p.d[ds::BA] {
                        let b = st.byte_src(&src[ds::BA])?;
                        if fill && at < rl {
                            seq[at] = b;
                        }
                        if decode_md || decode_nm {
                            if md_dist >= 0 && decode_md {
                                put_num(md, md_dist);
                            }
                            match refw {
                                Some(w) if ref_pos < reflen => {
                                    if decode_md {
                                        if ref_pos > w.end {
                                            return Err(beyond());
                                        }
                                        md.push(w.at(ref_pos));
                                    }
                                    nm += 1;
                                    md_dist = 0;
                                }
                                _ => md_dist = -1,
                            }
                        }
                    }
                    if quals {
                        fill30(&mut qual);
                        let q = st.byte_src(&src[ds::QS])?;
                        if at < rl {
                            qual[at] = q;
                        }
                    }
                    cig_op = M;
                    cig_len += 1;
                    seq_pos += 1;
                    ref_pos += 1;
                }
                b'Q' => {
                    if quals {
                        fill30(&mut qual);
                        let q = st.byte_src(&src[ds::QS])?;
                        if at < rl {
                            qual[at] = q;
                        }
                    }
                }
                b'H' => {
                    flush_unless!(H);
                    if p.d[ds::HC] {
                        cig_op = H;
                        cig_len += st.int_src(&src[ds::HC])? as u32;
                    }
                }
                b'P' => {
                    flush_unless!(P);
                    if p.d[ds::PD] {
                        cig_op = P;
                        cig_len += st.int_src(&src[ds::PD])? as u32;
                    }
                }
                b'N' => {
                    flush_unless!(N);
                    if p.d[ds::RS] {
                        let k = st.int_src(&src[ds::RS])? as i64;
                        cig_op = N;
                        cig_len += k as u32;
                        ref_pos += k;
                    }
                }
                other => return fmt_err(format!("unknown read feature {:?}", other as char)),
            }
        }
        // the bases after the last feature match the reference
        if rli >= seq_pos {
            let rem = rli - seq_pos + 1;
            if refw.is_some() {
                if matches(&mut seq, md, &mut md_dist, &mut nm, ref_pos, seq_pos, rem, true)? {
                    ref_pos += rem;
                }
            } else if r.ref_id >= 0 {
                ref_pos += rem;
            }
            flush_unless!(M);
            cig_op = M;
            cig_len += rem as u32;
        }
        if decode_md && md_dist >= 0 {
            put_num(md, md_dist);
        }
    }
    if cig_len > 0 {
        cig.push(cig_len << 4 | cig_op);
    }
    r.end = ref_pos.max(r.pos);
    if p.d[ds::MQ] {
        r.mapq = st.int_src(&src[ds::MQ])? as u8;
    }
    if quals && cf & CF_QUAL != 0 {
        qual.clear();
        st.bytes(&e[ds::QS], rl, &mut qual)?;
    }
    if want.cigar || want.seq {
        r.cigar.extend_from_slice(cig);
    }
    if cf & CF_NO_SEQ != 0 || !want.seq {
        seq.clear();
    }
    if cf & CF_NO_SEQ != 0 || !want.qual {
        qual.clear();
    }
    r.seq = seq;
    r.qual = qual;
    if decode_md {
        r.aux.extend_from_slice(b"MDZ");
        r.aux.extend_from_slice(md);
        r.aux.push(0);
    }
    if decode_nm {
        if nm <= 255 {
            r.aux.extend_from_slice(&[b'N', b'M', b'C', nm as u8]);
        } else if nm <= 65535 {
            r.aux.extend_from_slice(b"NMS");
            r.aux.extend_from_slice(&(nm as u16).to_le_bytes());
        } else {
            r.aux.extend_from_slice(b"NMI");
            r.aux.extend_from_slice(&(nm as u32).to_le_bytes());
        }
    }
    Ok(())
}

/// Writes `src` into `dst` from `at`, as far as `dst` reaches.
fn put(dst: &mut [u8], at: usize, src: &[u8]) {
    if at < dst.len() {
        let k = src.len().min(dst.len() - at);
        dst[at..at + k].copy_from_slice(&src[..k]);
    }
}
