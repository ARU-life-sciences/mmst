//! CRAM 3.0 reading: file definition, containers, compression and slice
//! headers, and record decoding restricted to the fields asked for.
//!
//! CRAM is columnar: each data series (flags, positions, mapping
//! qualities, names, qualities, ...) has an encoding, usually into its own
//! external block. A record walk only decodes the series it was asked for,
//! plus any series it cannot skip: those in the shared core bit stream, and
//! those sharing an external block with a wanted series (the logic of
//! htslib's `cram_dependent_data_series`). Blocks nobody reads are never
//! decompressed.

use crate::block::{self, RawBlock, read_block};
use crate::encoding::{Encoding, Streams};
use crate::error::{Error, Result, fmt_err};
use crate::io::Cursor;
use std::collections::HashMap;
use std::io::{ErrorKind, Read};

/// Data series, in [`SERIES`] order.
pub mod ds {
    pub const BF: usize = 0;
    pub const CF: usize = 1;
    pub const RI: usize = 2;
    pub const RL: usize = 3;
    pub const AP: usize = 4;
    pub const RG: usize = 5;
    pub const RN: usize = 6;
    pub const MF: usize = 7;
    pub const NS: usize = 8;
    pub const NP: usize = 9;
    pub const TS: usize = 10;
    pub const NF: usize = 11;
    pub const TL: usize = 12;
    pub const FN: usize = 13;
    pub const FC: usize = 14;
    pub const FP: usize = 15;
    pub const DL: usize = 16;
    pub const BB: usize = 17;
    pub const QQ: usize = 18;
    pub const BS: usize = 19;
    pub const IN: usize = 20;
    pub const RS: usize = 21;
    pub const PD: usize = 22;
    pub const HC: usize = 23;
    pub const SC: usize = 24;
    pub const MQ: usize = 25;
    pub const BA: usize = 26;
    pub const QS: usize = 27;
    pub const N: usize = 28;
}

pub const SERIES: [&[u8; 2]; ds::N] = [
    b"BF", b"CF", b"RI", b"RL", b"AP", b"RG", b"RN", b"MF", b"NS", b"NP", b"TS", b"NF", b"TL", b"FN", b"FC",
    b"FP", b"DL", b"BB", b"QQ", b"BS", b"IN", b"RS", b"PD", b"HC", b"SC", b"MQ", b"BA", b"QS",
];

/// Series read while walking read features.
const FEATURE_SERIES: [usize; 11] =
    [ds::FC, ds::FP, ds::DL, ds::BB, ds::QQ, ds::BS, ds::IN, ds::RS, ds::PD, ds::HC, ds::SC];

/// Tag key as CRAM stores it: (c1 << 16) | (c2 << 8) | type.
pub fn tag_key(name: [u8; 2], ty: u8) -> u32 {
    (name[0] as u32) << 16 | (name[1] as u32) << 8 | ty as u32
}

/// @SQ lines of the SAM header.
#[derive(Clone, Debug, Default)]
pub struct SamHeader {
    pub text: String,
    pub refs: Vec<(String, u64)>,
}

impl SamHeader {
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
        Self { text: text.to_string(), refs }
    }

    pub fn ref_id(&self, name: &str) -> Option<usize> {
        self.refs.iter().position(|(n, _)| n == name)
    }
}

#[derive(Clone, Debug)]
pub struct Container {
    pub ref_id: i32,
    pub start: i32,
    pub span: i32,
    pub n_records: i32,
    pub record_counter: i64,
    pub n_blocks: i32,
    pub landmarks: Vec<i32>,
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

/// Reads containers one after another.
pub struct Reader<R: Read> {
    r: R,
    pub major: u8,
    pub minor: u8,
    pub header: SamHeader,
}

impl<R: Read> Reader<R> {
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
        Ok(Self { r, major, minor, header })
    }

    /// The next container, or `None` at the end of the file.
    pub fn next_container(&mut self) -> Result<Option<Container>> {
        read_container(&mut self.r, self.major)
    }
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
    let mut data = vec![0u8; length as usize];
    r.read_exact(&mut data)?;
    Ok(Some(Container { ref_id, start, span, n_records, record_counter, n_blocks, landmarks, data, major }))
}

#[derive(Clone, Debug)]
pub struct CompressionHeader {
    pub read_names: bool,
    pub ap_delta: bool,
    pub tag_lines: Vec<Vec<u32>>,
    pub series: Vec<Encoding>,
    pub tags: HashMap<u32, Encoding>,
}

impl CompressionHeader {
    pub fn parse(d: &[u8]) -> Result<Self> {
        let mut c = Cursor::new(d);
        let (mut read_names, mut ap_delta) = (true, true);
        let mut tag_lines = Vec::new();
        let _size = c.itf8()?;
        let n = c.itf8()?;
        for _ in 0..n {
            let k = c.bytes(2)?;
            match k {
                b"RN" => read_names = c.u8()? != 0,
                b"AP" => ap_delta = c.u8()? != 0,
                b"RR" => {
                    c.u8()?;
                }
                b"SM" => {
                    c.bytes(5)?;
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
        Ok(Self { read_names, ap_delta, tag_lines, series, tags })
    }
}

#[derive(Clone, Debug)]
pub struct SliceHeader {
    pub ref_id: i32,
    pub start: i32,
    pub span: i32,
    pub n_records: i32,
    pub record_counter: i64,
    pub n_blocks: i32,
    pub content_ids: Vec<i32>,
}

impl SliceHeader {
    fn parse(d: &[u8]) -> Result<Self> {
        let mut c = Cursor::new(d);
        Ok(Self {
            ref_id: c.itf8()?,
            start: c.itf8()?,
            span: c.itf8()?,
            n_records: c.itf8()?,
            record_counter: c.ltf8()?,
            n_blocks: c.itf8()?,
            content_ids: c.itf8_array()?,
        })
    }
}

pub struct Slice<'a> {
    pub header: SliceHeader,
    pub core: std::borrow::Cow<'a, [u8]>,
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

/// What a record walk should produce.
#[derive(Clone, Debug, Default)]
pub struct Want {
    pub mapq: bool,
    /// mate reference, position, flags and template length
    pub mate: bool,
    /// tags to keep, by name (any type)
    pub tags: Vec<[u8; 2]>,
    /// bases of unmapped reads (raw read files; mapped reads would need the
    /// reference and are left empty)
    pub seq: bool,
}

/// A decoded record, holding only what was asked for.
#[derive(Clone, Debug, Default)]
pub struct Record {
    pub flag: u16,
    pub cram_flags: u8,
    pub ref_id: i32,
    /// 1-based leftmost position (0 when unmapped and unplaced)
    pub pos: i64,
    /// 255 when not decoded
    pub mapq: u8,
    pub mate_ref: i32,
    pub mate_pos: i64,
    pub tlen: i32,
    /// records to the mate within the slice (attached mates), else -1
    pub next_frag: i32,
    /// (name, type, value as stored)
    pub tags: Vec<([u8; 2], u8, Vec<u8>)>,
    /// bases (unmapped reads, when asked for)
    pub seq: Vec<u8>,
}

impl Record {
    pub fn tag(&self, name: &[u8; 2]) -> Option<&[u8]> {
        self.tags.iter().find(|t| &t.0 == name).map(|t| t.2.as_slice())
    }
}

/// Which series and tags a walk must decode.
struct Plan {
    d: [bool; ds::N],
    tags: HashMap<u32, (bool, bool)>, // key -> (decode, keep)
    walk_features: bool,
}

fn plan(ch: &CompressionHeader, want: &Want) -> Plan {
    let mut d = [false; ds::N];
    for s in [ds::BF, ds::CF, ds::RI, ds::AP] {
        d[s] = true;
    }
    if want.mapq {
        d[ds::MQ] = true;
    }
    if want.seq {
        d[ds::BA] = true;
        d[ds::RL] = true;
    }
    if want.mate {
        for s in [ds::MF, ds::NS, ds::NP, ds::TS, ds::NF] {
            d[s] = true;
        }
    }
    let mut tags: HashMap<u32, (bool, bool)> = ch
        .tags
        .iter()
        .map(|(&k, e)| {
            let keep = want.tags.iter().any(|n| tag_key(*n, 0) >> 8 == k >> 8);
            (k, (keep || e.reads_core(), keep))
        })
        .collect();
    for (s, e) in ch.series.iter().enumerate() {
        if e.reads_core() {
            d[s] = true;
        }
    }
    let mut walk_features;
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
        walk_features = FEATURE_SERIES.iter().any(|&s| d[s]) || d[ds::BA] || d[ds::QS];
        if walk_features && !(d[ds::FN] && d[ds::FC]) {
            d[ds::FN] = true;
            d[ds::FC] = true;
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
    Plan { d, tags, walk_features }
}

/// Decodes the records of one slice.
pub fn decode_slice(ch: &CompressionHeader, slice: &Slice, want: &Want) -> Result<Vec<Record>> {
    let p = plan(ch, want);
    let e = &ch.series;
    let mut st = Streams::new(&slice.core, slice.external.clone());
    let n = slice.header.n_records.max(0) as usize;
    let mut out = Vec::with_capacity(n);
    let mut last = slice.header.start as i64;
    let mut buf = Vec::new();
    for _ in 0..n {
        let mut r = Record { mapq: 255, mate_ref: -1, next_frag: -1, ..Default::default() };
        r.flag = st.int(&e[ds::BF])? as u16;
        let cf = st.int(&e[ds::CF])? as u8;
        r.cram_flags = cf;
        r.ref_id = if slice.header.ref_id == -2 { st.int(&e[ds::RI])? } else { slice.header.ref_id };
        let rl = if p.d[ds::RL] { st.int(&e[ds::RL])?.max(0) as usize } else { 0 };
        let ap = st.int(&e[ds::AP])? as i64;
        r.pos = if ch.ap_delta { last + ap } else { ap };
        last = r.pos;
        if p.d[ds::RG] {
            st.int(&e[ds::RG])?;
        }
        if ch.read_names && p.d[ds::RN] {
            buf.clear();
            st.bytes(&e[ds::RN], 0, &mut buf)?;
        }
        if cf & 0x2 != 0 {
            let mf = if p.d[ds::MF] { st.int(&e[ds::MF])? } else { 0 };
            if !ch.read_names && p.d[ds::RN] {
                buf.clear();
                st.bytes(&e[ds::RN], 0, &mut buf)?;
            }
            if p.d[ds::NS] {
                r.mate_ref = st.int(&e[ds::NS])?;
            }
            if p.d[ds::NP] {
                r.mate_pos = st.int(&e[ds::NP])? as i64;
            }
            if p.d[ds::TS] {
                r.tlen = st.int(&e[ds::TS])?;
            }
            if mf & 1 != 0 {
                r.flag |= 0x20;
            }
            if mf & 2 != 0 {
                r.flag |= 0x8;
            }
        } else if cf & 0x4 != 0 && p.d[ds::NF] {
            r.next_frag = st.int(&e[ds::NF])?;
        }
        if p.d[ds::TL] {
            let tl = st.int(&e[ds::TL])?;
            let Some(line) = ch.tag_lines.get(tl.max(0) as usize) else {
                return fmt_err(format!("tag line {tl} not in dictionary"));
            };
            for &k in line {
                let Some(&(dec, keep)) = p.tags.get(&k) else {
                    return fmt_err("tag without an encoding");
                };
                if dec {
                    buf.clear();
                    st.bytes(&ch.tags[&k], 0, &mut buf)?;
                    if keep {
                        r.tags.push(([(k >> 16) as u8, (k >> 8) as u8], k as u8, buf.clone()));
                    }
                }
            }
        }
        if r.flag & 0x4 == 0 {
            if p.walk_features {
                let nf = st.int(&e[ds::FN])?;
                for _ in 0..nf.max(0) {
                    let fc = st.byte(&e[ds::FC])?;
                    if p.d[ds::FP] {
                        st.int(&e[ds::FP])?;
                    }
                    let skip_int = |st: &mut Streams, s: usize| -> Result<()> {
                        if p.d[s] {
                            st.int(&e[s])?;
                        }
                        Ok(())
                    };
                    let skip_byte = |st: &mut Streams, s: usize| -> Result<()> {
                        if p.d[s] {
                            st.byte(&e[s])?;
                        }
                        Ok(())
                    };
                    let mut skip_bytes = |st: &mut Streams, s: usize| -> Result<()> {
                        if p.d[s] {
                            buf.clear();
                            st.bytes(&e[s], 0, &mut buf)?;
                        }
                        Ok(())
                    };
                    match fc {
                        b'B' => {
                            skip_byte(&mut st, ds::BA)?;
                            skip_byte(&mut st, ds::QS)?;
                        }
                        b'X' => skip_byte(&mut st, ds::BS)?,
                        b'I' => skip_bytes(&mut st, ds::IN)?,
                        b'S' => skip_bytes(&mut st, ds::SC)?,
                        b'H' => skip_int(&mut st, ds::HC)?,
                        b'P' => skip_int(&mut st, ds::PD)?,
                        b'D' => skip_int(&mut st, ds::DL)?,
                        b'N' => skip_int(&mut st, ds::RS)?,
                        b'i' => skip_byte(&mut st, ds::BA)?,
                        b'b' => skip_bytes(&mut st, ds::BB)?,
                        b'q' => skip_bytes(&mut st, ds::QQ)?,
                        b'Q' => skip_byte(&mut st, ds::QS)?,
                        other => return fmt_err(format!("unknown read feature {:?}", other as char)),
                    }
                }
            }
            if p.d[ds::MQ] {
                r.mapq = st.int(&e[ds::MQ])? as u8;
            }
            if cf & 0x1 != 0 && p.d[ds::QS] {
                buf.clear();
                st.bytes(&e[ds::QS], rl, &mut buf)?;
            }
        } else {
            r.mapq = 0;
            if cf & 0x8 == 0 && p.d[ds::BA] {
                if want.seq {
                    st.bytes(&e[ds::BA], rl, &mut r.seq)?;
                } else {
                    buf.clear();
                    st.bytes(&e[ds::BA], rl, &mut buf)?;
                }
            }
            if cf & 0x1 != 0 && p.d[ds::QS] {
                buf.clear();
                st.bytes(&e[ds::QS], rl, &mut buf)?;
            }
        }
        out.push(r);
    }
    // attached mates: fill each from the other
    for i in 0..out.len() {
        let nf = out[i].next_frag;
        if nf < 0 {
            continue;
        }
        let j = i + nf as usize + 1;
        if j >= out.len() {
            continue;
        }
        let (a_ref, a_pos, a_flag) = (out[i].ref_id, out[i].pos, out[i].flag);
        let (b_ref, b_pos, b_flag) = (out[j].ref_id, out[j].pos, out[j].flag);
        out[i].mate_ref = b_ref;
        out[i].mate_pos = b_pos;
        out[j].mate_ref = a_ref;
        out[j].mate_pos = a_pos;
        if b_flag & 0x10 != 0 {
            out[i].flag |= 0x20;
        }
        if b_flag & 0x4 != 0 {
            out[i].flag |= 0x8;
        }
        if a_flag & 0x10 != 0 {
            out[j].flag |= 0x20;
        }
        if a_flag & 0x4 != 0 {
            out[j].flag |= 0x8;
        }
    }
    Ok(out)
}
