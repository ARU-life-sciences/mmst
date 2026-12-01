//! CRAM 3.1 name tokeniser (`tok3`), decoding only: the codec samtools'
//! default "normal" profile uses for read names since samtools 1.22.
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
