//! CRAM 3.1 name tokeniser (`tok3`), decoding and encoding (rANS streams):
//! the codec samtools' default "normal" profile uses for read names since
//! samtools 1.22.
//!
//! Names are split into tokens (alphabetic runs, single characters,
//! numbers with or without leading zeros), and each token is stored as a
//! difference from the same token of an earlier name: a match, a numeric
//! delta, or a new value. Every (token position, token type) pair has its
//! own stream, compressed with rANS Nx16 (or the adaptive arithmetic coder).

use crate::error::{Error, Result, fmt_err};
use crate::io::Cursor;

const MAX_TOKENS: usize = 128;

const N_ALPHA: u8 = 1;
const N_CHAR: u8 = 2;
const N_DIGITS0: u8 = 3;
const N_DZLEN: u8 = 4;
const N_DUP: u8 = 5;
const N_DIGITS: u8 = 7;
const N_DDELTA: u8 = 8;
const N_DDELTA0: u8 = 9;
const N_MATCH: u8 = 10;
const N_NOP: u8 = 11;
const N_END: u8 = 12;

#[derive(Default)]
struct Desc {
    buf: Vec<u8>,
    pos: usize,
}

impl Desc {
    fn byte(&mut self) -> Option<u8> {
        let b = *self.buf.get(self.pos)?;
        self.pos += 1;
        Some(b)
    }

    fn u32(&mut self) -> Option<u32> {
        let s = self.buf.get(self.pos..self.pos + 4)?;
        self.pos += 4;
        Some(u32::from_le_bytes(s.try_into().ok()?))
    }
}

/// A decoded token, for later names to refer to.
#[derive(Clone, Copy, Default)]
struct Tok {
    ty: u8,
    int: u32,
    /// ALPHA: offset of the text in its name; DIGITS0: width
    s: u32,
}

/// Decodes a tok3 block into names, each followed by a NUL.
pub fn decode(inp: &[u8]) -> Result<Vec<u8>> {
    if inp.len() < 9 {
        return fmt_err("tok3 block too short");
    }
    let ulen = u32::from_le_bytes(inp[0..4].try_into().expect("4 bytes")) as usize;
    let nreads = u32::from_le_bytes(inp[4..8].try_into().expect("4 bytes")) as usize;
    let use_arith = inp[8] != 0;
    let mut desc: Vec<Desc> = (0..MAX_TOKENS * 16).map(|_| Desc::default()).collect();
    let mut have = vec![false; MAX_TOKENS * 16];
    let (mut tnum, mut max_tok) = (-1i64, 0usize);
    let mut o = 9;
    let type_stream = |t: u8| {
        let mut v = vec![N_MATCH; nreads.max(1)];
        v[0] = t;
        v
    };
    while o < inp.len() {
        let ttype = inp[o];
        o += 1;
        if ttype & 128 != 0 {
            tnum += 1;
            if tnum as usize >= MAX_TOKENS {
                return fmt_err("tok3: too many tokens");
            }
            max_tok = tnum as usize + 1;
            let t = tnum as usize;
            for k in t * 16..t * 16 + 16 {
                desc[k] = Desc::default();
                have[k] = false;
            }
            if ttype & 15 != 0 {
                desc[t * 16] = Desc { buf: type_stream(ttype & 15), pos: 0 };
                have[t * 16] = true;
            }
        }
        if tnum < 0 {
            return fmt_err("tok3: stream before the first token");
        }
        let i = (tnum as usize) << 4 | (ttype & 15) as usize;
        if ttype & 64 != 0 {
            // a copy of an earlier stream
            let Some(b) = inp.get(o..o + 2) else { return fmt_err("tok3: truncated copy") };
            let j = (b[0] as usize) << 4 | b[1] as usize;
            o += 2;
            if j >= i || !have[j] {
                return fmt_err("tok3: copy of a missing stream");
            }
            desc[i] = Desc { buf: desc[j].buf.clone(), pos: 0 };
            have[i] = true;
            continue;
        }
        let mut c = Cursor { buf: inp, pos: o };
        let clen = crate::rans_nx16::uint7(&mut c)? as usize;
        let Some(data) = inp.get(c.pos..c.pos + clen) else { return fmt_err("tok3: truncated stream") };
        let buf = if use_arith { crate::arith::decode(data, 0)? } else { crate::rans_nx16::decode_nx16(data, 0)? };
        desc[i] = Desc { buf, pos: 0 };
        have[i] = true;
        o = c.pos + clen;
    }
    let mut out: Vec<u8> = Vec::with_capacity(ulen + 16);
    // per name: start in `out`, tokens
    let mut starts: Vec<usize> = Vec::with_capacity(nreads);
    let mut toks: Vec<Vec<Tok>> = Vec::with_capacity(nreads);
    let bad = || Error::Format("tok3: malformed name stream".into());
    for cnum in 0..nreads {
        let Some(t0) = desc[0].byte() else { break };
        let dist = desc[t0 as usize & 15].u32().ok_or_else(bad)? as usize;
        if dist > cnum {
            return Err(bad());
        }
        let pnum = cnum - dist;
        let start = out.len();
        starts.push(start);
        if t0 == N_DUP {
            if pnum == cnum {
                return Err(bad());
            }
            let (ps, pe) = (starts[pnum], starts.get(pnum + 1).copied().unwrap_or(start));
            out.extend_from_within(ps..pe);
            toks.push(toks[pnum].clone());
            continue;
        }
        let mut cur = vec![Tok::default(); MAX_TOKENS.min(max_tok + 1)];
        let mut ended = false;
        for ntok in 1..MAX_TOKENS.min(max_tok) {
            let ty = desc[ntok << 4].byte().unwrap_or(N_END);
            let d = |t: u8| (ntok << 4) | t as usize;
            let prev = |pnum: usize, toks: &Vec<Vec<Tok>>| -> Result<Tok> {
                if pnum == cnum {
                    return Err(bad());
                }
                toks[pnum].get(ntok).copied().filter(|t| t.ty != 0 && t.ty != N_END).ok_or_else(bad)
            };
            match ty {
                N_CHAR => {
                    let ch = desc[d(N_CHAR)].byte().ok_or_else(bad)?;
                    out.push(ch);
                    cur[ntok] = Tok { ty: N_CHAR, int: ch as u32, s: 0 };
                }
                N_ALPHA => {
                    let s = &mut desc[d(N_ALPHA)];
                    let rest = s.buf.get(s.pos..).ok_or_else(bad)?;
                    let k = rest.iter().position(|&b| b == 0).unwrap_or(rest.len());
                    let at = out.len() - start;
                    out.extend_from_slice(&rest[..k]);
                    s.pos += (k + 1).min(rest.len());
                    cur[ntok] = Tok { ty: N_ALPHA, int: k as u32, s: at as u32 };
                }
                N_DIGITS0 => {
                    let w = desc[d(N_DZLEN)].byte().ok_or_else(bad)? as u32;
                    let v = desc[d(N_DIGITS0)].u32().ok_or_else(bad)?;
                    fixed(&mut out, v, w);
                    cur[ntok] = Tok { ty: N_DIGITS0, int: v, s: w };
                }
                N_DDELTA0 => {
                    let p = prev(pnum, &toks)?;
                    let v = p.int.wrapping_add(desc[d(N_DDELTA0)].byte().ok_or_else(bad)? as u32);
                    fixed(&mut out, v, p.s);
                    cur[ntok] = Tok { ty: N_DIGITS0, int: v, s: p.s };
                }
                N_DIGITS => {
                    let v = desc[d(N_DIGITS)].u32().ok_or_else(bad)?;
                    var(&mut out, v);
                    cur[ntok] = Tok { ty: N_DIGITS, int: v, s: 0 };
                }
                N_DDELTA => {
                    let p = prev(pnum, &toks)?;
                    let v = p.int.wrapping_add(desc[d(N_DDELTA)].byte().ok_or_else(bad)? as u32);
                    var(&mut out, v);
                    cur[ntok] = Tok { ty: N_DIGITS, int: v, s: 0 };
                }
                N_NOP => cur[ntok] = Tok { ty: N_NOP, int: 0, s: 0 },
                N_MATCH => {
                    let p = prev(pnum, &toks)?;
                    match p.ty {
                        N_CHAR => out.push(p.int as u8),
                        N_ALPHA => {
                            let ps = starts[pnum] + p.s as usize;
                            let at = out.len() - start;
                            out.extend_from_within(ps..ps + p.int as usize);
                            cur[ntok] = Tok { ty: N_ALPHA, int: p.int, s: at as u32 };
                            continue;
                        }
                        N_DIGITS => var(&mut out, p.int),
                        N_DIGITS0 => fixed(&mut out, p.int, p.s),
                        _ => return Err(bad()),
                    }
                    cur[ntok] = p;
                }
                _ => {
                    // N_END, or an elided one
                    out.push(0);
                    cur[ntok] = Tok { ty: N_END, int: 0, s: 0 };
                    cur.truncate(ntok + 1);
                    ended = true;
                    break;
                }
            }
        }
        if !ended {
            return Err(bad());
        }
        toks.push(cur);
    }
    Ok(out)
}

/// `v` zero-padded to `w` digits (htslib writes at most 9).
fn fixed(out: &mut Vec<u8>, v: u32, w: u32) {
    let w = w.min(9) as usize;
    let mut buf = [b'0'; 9];
    let mut x = v;
    for i in (0..w).rev() {
        buf[i] = b'0' + (x % 10) as u8;
        x /= 10;
    }
    out.extend_from_slice(&buf[..w]);
}

/// `v` without leading zeros (zero itself writes nothing, as in htslib).
fn var(out: &mut Vec<u8>, v: u32) {
    if v > 0 {
        crate::sam::num(out, v as i64);
    }
}

// ---------------------------------------------------------------- encoding

/// A token of a name being encoded.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum ETok<'a> {
    Alpha(&'a [u8]),
    Char(u8),
    /// value without leading zeros (never 0)
    Digits(u32),
    /// zero-padded value and its width (at most 9)
    Digits0(u32, u8),
}

fn tokenise(name: &[u8]) -> Vec<ETok<'_>> {
    let mut v = Vec::with_capacity(16);
    let mut i = 0;
    while i < name.len() {
        let c = name[i];
        if c.is_ascii_digit() {
            let mut j = i;
            let mut x = 0u64;
            while j < name.len() && name[j].is_ascii_digit() {
                x = x.wrapping_mul(10) + (name[j] - b'0') as u64;
                j += 1;
            }
            let run = &name[i..j];
            if run.len() <= 9 {
                if run[0] == b'0' {
                    v.push(ETok::Digits0(x as u32, run.len() as u8));
                } else {
                    v.push(ETok::Digits(x as u32));
                }
            } else {
                v.push(ETok::Alpha(run));
            }
            i = j;
        } else if c.is_ascii_alphabetic() {
            let mut j = i;
            while j < name.len() && name[j].is_ascii_alphabetic() {
                j += 1;
            }
            v.push(ETok::Alpha(&name[i..j]));
            i = j;
        } else {
            v.push(ETok::Char(c));
            i += 1;
        }
    }
    v
}

/// A fast non-cryptographic hasher (as rustc's FxHasher) for the name maps.
#[derive(Default)]
struct Fx(u64);

impl std::hash::Hasher for Fx {
    fn finish(&self) -> u64 {
        self.0
    }

    fn write(&mut self, bytes: &[u8]) {
        let mut it = bytes.chunks_exact(8);
        for c in &mut it {
            self.add(u64::from_le_bytes(c.try_into().expect("8 bytes")));
        }
        for &b in it.remainder() {
            self.add(b as u64);
        }
    }

    fn write_u8(&mut self, i: u8) {
        self.add(i as u64);
    }

    fn write_u32(&mut self, i: u32) {
        self.add(i as u64);
    }

    fn write_u64(&mut self, i: u64) {
        self.add(i);
    }

    fn write_usize(&mut self, i: usize) {
        self.add(i as u64);
    }
}

impl Fx {
    #[inline]
    fn add(&mut self, x: u64) {
        self.0 = (self.0.rotate_left(5) ^ x).wrapping_mul(0x51_7c_c1_b7_27_22_0a_95);
    }
}

/// Number of leading tokens two names share.
fn shared(a: &[ETok], b: &[ETok]) -> usize {
    a.iter().zip(b).take_while(|(x, y)| x == y).count()
}

/// Encodes names (each without its NUL) as a tok3 block, compressing each
/// token stream with rANS Nx16. Each name is coded against an earlier one:
/// an exact repeat (a mate) as a back reference, otherwise against the
/// previous name or the last one with the same leading tokens (for
/// Illumina names, the same tile), whichever shares more. None if a name
/// has too many tokens.
pub fn encode(names: &[&[u8]]) -> Option<Vec<u8>> {
    encode_with(names, &mut |_, s, words| best_nx16(s, words))
}

/// [`encode`], with `code(stream, bytes, is_integers)` coding each token
/// stream (`stream` = token number << 4 | token type).
pub(crate) fn encode_with(names: &[&[u8]], code: &mut dyn FnMut(u32, &[u8], bool) -> Vec<u8>) -> Option<Vec<u8>> {
    type HashMap<K, V> = std::collections::HashMap<K, V, std::hash::BuildHasherDefault<Fx>>;
    const N_DIFF: u8 = 6;
    let n = names.len();
    let toks: Vec<Vec<ETok>> = names.iter().map(|nm| tokenise(nm)).collect();
    if toks.iter().any(|t| t.len() + 2 > MAX_TOKENS) {
        return None;
    }
    let max_tok = 1 + toks.iter().map(|t| t.len() + 1).max().unwrap_or(1);
    // streams[(token << 4) | type]
    let mut streams: Vec<Vec<u8>> = vec![Vec::new(); max_tok * 16];
    let mut seen: HashMap<&[u8], usize> = HashMap::with_capacity_and_hasher(n, Default::default());
    // name minus its last two tokens -> last index
    let mut group: HashMap<&[ETok], usize> = HashMap::with_capacity_and_hasher(n, Default::default());
    for (i, t) in toks.iter().enumerate() {
        if let Some(j) = seen.insert(names[i], i) {
            streams[0].push(N_DUP);
            streams[N_DUP as usize].extend_from_slice(&((i - j) as u32).to_le_bytes());
            continue;
        }
        let key = &t[..t.len().saturating_sub(2)];
        let mut pnum = i.checked_sub(1);
        if let Some(&g) = group.get(key)
            && pnum.is_none_or(|p| shared(t, &toks[g]) > shared(t, &toks[p][..]))
        {
            pnum = Some(g);
        }
        group.insert(key, i);
        streams[0].push(N_DIFF);
        streams[N_DIFF as usize].extend_from_slice(&(pnum.map_or(0, |p| i - p) as u32).to_le_bytes());
        let prev = pnum.map(|p| &toks[p]);
        for (k, &tok) in t.iter().enumerate() {
            let ntok = k + 1;
            let d = |ty: u8| (ntok << 4) | ty as usize;
            let p = prev.and_then(|p| p.get(k)).copied();
            let ty = match (tok, p) {
                (a, Some(b)) if a == b => N_MATCH,
                (ETok::Digits(x), Some(ETok::Digits(y))) if x >= y && x - y < 256 => {
                    streams[d(N_DDELTA)].push((x - y) as u8);
                    N_DDELTA
                }
                (ETok::Digits0(x, w), Some(ETok::Digits0(y, v))) if w == v && x >= y && x - y < 256 => {
                    streams[d(N_DDELTA0)].push((x - y) as u8);
                    N_DDELTA0
                }
                (ETok::Alpha(s), _) => {
                    streams[d(N_ALPHA)].extend_from_slice(s);
                    streams[d(N_ALPHA)].push(0);
                    N_ALPHA
                }
                (ETok::Char(c), _) => {
                    streams[d(N_CHAR)].push(c);
                    N_CHAR
                }
                (ETok::Digits(x), _) => {
                    streams[d(N_DIGITS)].extend_from_slice(&x.to_le_bytes());
                    N_DIGITS
                }
                (ETok::Digits0(x, w), _) => {
                    streams[d(N_DZLEN)].push(w);
                    streams[d(N_DIGITS0)].extend_from_slice(&x.to_le_bytes());
                    N_DIGITS0
                }
            };
            streams[ntok << 4].push(ty);
        }
        streams[(t.len() + 1) << 4].push(N_END);
    }
    let ulen: usize = names.iter().map(|x| x.len() + 1).sum();
    let mut out = Vec::new();
    out.extend_from_slice(&(ulen as u32).to_le_bytes());
    out.extend_from_slice(&(n as u32).to_le_bytes());
    out.push(0); // rANS, not arith
    for tnum in 0..max_tok {
        if streams[tnum << 4].is_empty() {
            break;
        }
        for ty in 0..16usize {
            let s = &streams[(tnum << 4) | ty];
            if s.is_empty() && ty != 0 {
                continue;
            }
            out.push(if ty == 0 { 0x80 } else { ty as u8 });
            let words = matches!(ty as u8, N_DIGITS | N_DIGITS0 | N_DUP | N_DIFF) || (tnum == 0 && ty != 0);
            let c = code(((tnum << 4) | ty) as u32, s, words);
            crate::rans_nx16::put_uint7(&mut out, c.len() as u32);
            out.extend_from_slice(&c);
        }
    }
    Some(out)
}

/// How one token stream is coded (rANS Nx16 variants).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Stream {
    O0,
    O1,
    O0Rle,
    O1Rle,
    Pack,
    PackRle,
    /// four byte lanes, for 32-bit integers
    Stripe,
}

impl Stream {
    pub(crate) fn run(self, s: &[u8]) -> Vec<u8> {
        use crate::rans_nx16::{encode_nx16, encode_stripe};
        match self {
            Stream::O0 => encode_nx16(s, 0, false, false),
            Stream::O1 => encode_nx16(s, 1, false, false),
            Stream::O0Rle => encode_nx16(s, 0, false, true),
            Stream::O1Rle => encode_nx16(s, 1, false, true),
            Stream::Pack => encode_nx16(s, 0, true, false),
            Stream::PackRle => encode_nx16(s, 0, true, true),
            Stream::Stripe => encode_stripe(s, 4),
        }
    }
}

/// The codings worth trying on a stream: order 1 only for streams long
/// enough to pay for its tables, run-length coding only when runs cover a
/// fair share, bit-packing only for at most 16 distinct bytes, byte lanes
/// for streams of 32-bit integers.
pub(crate) fn candidates(s: &[u8], words: bool) -> Vec<Stream> {
    let mut v = vec![Stream::O0];
    if s.len() < 16 {
        return v;
    }
    let distinct = crate::rans_nx16::histogram(s).iter().filter(|&&c| c > 0).count();
    if distinct == 1 {
        v.push(Stream::O0Rle);
        return v;
    }
    let runs = 1 + s.windows(2).filter(|w| w[0] != w[1]).count();
    let rle = s.len() - runs > s.len() / 8;
    let o1 = s.len() >= 256;
    if o1 {
        v.push(Stream::O1);
    }
    if rle {
        v.push(Stream::O0Rle);
        if o1 {
            v.push(Stream::O1Rle);
        }
    }
    if distinct <= 16 {
        v.push(if rle { Stream::PackRle } else { Stream::Pack });
    }
    if words && s.len() % 4 == 0 && s.len() >= 64 {
        v.push(Stream::Stripe);
    }
    v
}

/// The smallest coding of a stream among `cs`, with every size tried.
pub(crate) fn smallest(s: &[u8], cs: &[Stream]) -> (Vec<u8>, Vec<(Stream, usize)>) {
    let mut best: Option<Vec<u8>> = None;
    let mut sizes = Vec::with_capacity(cs.len());
    for &c in cs {
        let e = c.run(s);
        sizes.push((c, e.len()));
        if best.as_ref().is_none_or(|b| e.len() < b.len()) {
            best = Some(e);
        }
    }
    (best.unwrap_or_else(|| Stream::O0.run(s)), sizes)
}

fn best_nx16(s: &[u8], words: bool) -> Vec<u8> {
    smallest(s, &candidates(s, words)).0
}

#[cfg(test)]
mod enc_tests {
    use super::*;

    #[test]
    fn round_trip() {
        let names: Vec<Vec<u8>> = vec![
            b"A00971:237:HFKJFDSX2:1:1101:29089:1016".to_vec(),
            b"A00971:237:HFKJFDSX2:1:1102:1234:5678".to_vec(),
            b"A00971:237:HFKJFDSX2:1:1101:29089:1017".to_vec(),
            b"A00971:237:HFKJFDSX2:1:1102:1234:5678".to_vec(),
            b"A00971:237:HFKJFDSX2:1:1101:29089:1016".to_vec(),
            b"A00971:237:HFKJFDSX2:1:1101:31105:1031".to_vec(),
            b"A00971:237:HFKJFDSX2:1:1102:0012:00099".to_vec(),
            b"m84093_231215_114954_s1/246027964/ccs".to_vec(),
            b"m84093_231215_114954_s1/246090905/ccs".to_vec(),
            b"r00001".to_vec(),
            b"r00002".to_vec(),
            b"0".to_vec(),
            b"x".to_vec(),
            b"12345678901234567890".to_vec(),
            b"SRR11908418.1".to_vec(),
            b"SRR11908418.2".to_vec(),
            b"SRR11908418.10".to_vec(),
        ];
        let refs: Vec<&[u8]> = names.iter().map(|x| x.as_slice()).collect();
        let enc = encode(&refs).expect("encodable");
        let dec = decode(&enc).expect("decode");
        let want: Vec<u8> = names.iter().flat_map(|x| x.iter().copied().chain([0])).collect();
        assert_eq!(dec, want);
    }
}
