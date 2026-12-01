//! CRAM 3.0 writing.
//!
//! [`encode`] turns a batch of [`Record`]s into one container (one slice)
//! without touching shared state, so batches can be encoded on many
//! threads; [`Writer`] then writes them in order, numbering records and
//! building the `.crai` index as it goes.
//!
//! Mapped reads are stored as differences from the reference, which must
//! be given. Every data series has its own external block, compressed
//! with whichever of rANS (order 0 or 1), gzip and bzip2 is smallest. Read names,
//! mate fields and template lengths are stored as they are, so files
//! decode to exactly the records written: MD and NM are dropped only when
//! a decoder will regenerate them identically, and otherwise kept (or,
//! when a read had none, marked with htslib's `cF` tag so that none are
//! added).
//!
//! ```no_run
//! use mmst::{Fasta, Source, Want};
//! use mmst::write::{Writer, encode};
//!
//! let mut input = mmst::open("in.bam")?;
//! let header = input.header().clone();
//! let fasta = Fasta::open("ref.fa")?;
//! let mut w = Writer::new(std::fs::File::create("out.cram")?, &header)?;
//! mmst::par::for_each_container_with(&mut input, 16, &Want::all(), &Default::default(),
//!     |_, recs| encode(recs, &header, Some(&fasta), 5),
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

/// One codec's output: (CRAM method, bytes).
fn run(method: u8, order: u8, data: &[u8], level: u32) -> Vec<u8> {
    match method {
        1 => {
            let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(level.min(9)));
            gz.write_all(data).expect("writing to memory");
            gz.finish().expect("writing to memory")
        }
        2 => {
            let mut bz = bzip2::write::BzEncoder::new(Vec::new(), bzip2::Compression::new(9));
            bz.write_all(data).expect("writing to memory");
            bz.finish().expect("writing to memory")
        }
        _ => crate::rans::encode_4x8(data, order),
    }
}

/// The smallest of rANS order 0 / 1, gzip and (from `level` 5) bzip2. The
/// winner depends on the data (binned Illumina qualities favour rANS,
/// crumble-quantised PacBio qualities bzip2, soft clips gzip), so large
/// blocks try every codec on a 256 KiB sample, as htslib does, and
/// compress in full only with the best.
fn compress(data: &[u8], level: u32) -> (u8, Vec<u8>) {
    if data.len() < 32 {
        return (0, data.to_vec());
    }
    let mut candidates: Vec<(u8, u8)> = vec![(4, 0), (4, 1), (1, 0)];
    if level >= 5 && data.len() >= 4096 {
        candidates.push((2, 0));
    }
    const SAMPLE: usize = 256 << 10;
    if data.len() > 2 * SAMPLE {
        let sample = &data[..SAMPLE];
        let &(m, o) = candidates.iter().min_by_key(|&&(m, o)| run(m, o, sample, level).len()).expect("a codec");
        let out = run(m, o, data, level);
        return if out.len() < data.len() { (m, out) } else { (0, data.to_vec()) };
    }
    let mut best = (0u8, data.to_vec());
    for &(m, o) in &candidates {
        let out = run(m, o, data, level);
        if out.len() < best.1.len() {
            best = (m, out);
        }
    }
    best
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

/// Encodes records into one container. Mapped reads need `reference`.
/// `level` is the gzip level tried alongside rANS.
pub fn encode(recs: &[Record], header: &SamHeader, reference: Option<&dyn Reference>, level: u32) -> Result<Encoded> {
    let n = recs.len();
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
    for r in recs {
        let mut feats: Vec<(i64, Feat)> = Vec::new();
        // decoders tell mapped reads by the flag alone
        let mapped = r.flag & 4 == 0;
        if multi && mapped && r.ref_id != win_ref && !r.seq.is_empty() {
            let (name, len) = header.refs.get(r.ref_id as usize).ok_or_else(|| Error::Reference(format!("reference ID {} not in the header", r.ref_id)))?;
            let bases = reference.ok_or_else(|| Error::Reference("mapped reads need a reference".into()))?.sequence(name, *len)?;
            window = Some(Window { bases, start: 1 });
            win_ref = r.ref_id;
        }
        let has_seq = !r.seq.is_empty();
        let qlen: i64 = r.cigar.iter().filter(|&&c| matches!(c & 15, 0 | 1 | 4 | 7 | 8)).map(|&c| (c >> 4) as i64).sum();
        let rl = if has_seq { r.seq.len() } else if mapped { qlen.max(0) as usize } else { 0 };
        bases += rl as u64;
        let has_qual = !r.qual.is_empty() && r.qual[0] != 255 && has_seq;
        let mut cf = 0x2i32; // detached: mate fields stored as they are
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
        st.stop(ds::RN, &r.name);
        st.int(ds::MF, i32::from(r.flag & 0x20 != 0) | (i32::from(r.flag & 0x8 != 0) << 1));
        st.int(ds::NS, r.mate_ref);
        st.int(ds::NP, r.mate_pos as i32);
        st.int(ds::TS, r.tlen as i32);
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
        for s in [ds::RN, ds::IN, ds::SC] {
            series.push((s, stop(sid(s))));
        }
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
    for &id in &ids {
        let raw = &st.blocks[&id];
        let (method, data) = compress(raw, level);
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
    /// Writes the file definition and the SAM header.
    pub fn new(mut w: W, header: &SamHeader) -> Result<Self> {
        let mut def = Vec::with_capacity(26);
        def.extend_from_slice(b"CRAM\x03\x00");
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
