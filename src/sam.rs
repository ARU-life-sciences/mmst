//! SAM text output, formatted as samtools formats it.

use crate::cram::{Record, SamHeader, cigar};

/// Appends `r` as one SAM line (with its newline) to `out`. Records need
/// [`Want::all`](crate::Want::all) (or the fields shown) to be complete.
pub fn format_record(out: &mut Vec<u8>, r: &Record, h: &SamHeader) {
    let name = |id: i32| -> &[u8] {
        usize::try_from(id).ok().and_then(|i| h.refs.get(i)).map_or(b"*", |n| n.0.as_bytes())
    };
    if r.name.is_empty() {
        out.push(b'*');
    } else {
        out.extend_from_slice(&r.name);
    }
    out.push(b'\t');
    num(out, r.flag as i64);
    out.push(b'\t');
    out.extend_from_slice(name(r.ref_id));
    out.push(b'\t');
    num(out, r.pos);
    out.push(b'\t');
    num(out, r.mapq as i64);
    out.push(b'\t');
    if r.cigar.is_empty() {
        out.push(b'*');
    } else {
        for &c in &r.cigar {
            num(out, (c >> 4) as i64);
            out.push(cigar::LETTERS.get((c & 15) as usize).copied().unwrap_or(b'?'));
        }
    }
    out.push(b'\t');
    if r.mate_ref < 0 {
        out.push(b'*');
    } else if r.mate_ref == r.ref_id {
        out.push(b'=');
    } else {
        out.extend_from_slice(name(r.mate_ref));
    }
    out.push(b'\t');
    num(out, r.mate_pos);
    out.push(b'\t');
    num(out, r.tlen);
    out.push(b'\t');
    if r.seq.is_empty() {
        out.push(b'*');
    } else {
        // as BAM's 4-bit alphabet stores them
        out.extend(r.seq.iter().map(|&b| SAM_BASE[b as usize]));
    }
    out.push(b'\t');
    if r.seq.is_empty() || r.qual.is_empty() || r.qual[0] == 255 {
        out.push(b'*');
    } else {
        out.extend(r.qual.iter().map(|&q| q.saturating_add(33)));
    }
    for t in r.tags() {
        out.push(b'\t');
        format_tag(out, t.name, t.ty, t.value);
    }
    if r.read_group >= 0
        && let Some(id) = h.read_groups.get(r.read_group as usize)
    {
        out.extend_from_slice(b"\tRG:Z:");
        out.extend_from_slice(id.as_bytes());
    }
    out.push(b'\n');
}

const NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

/// htslib's `seq_nt16_table` (hts.c, 1.20): base letter to 4-bit code. `=ACMGRSVTWYHKDBN`
/// in either case, and the digits `0123` for ACGT; anything else, `U` and `.` included, is
/// 15 (N).
const NT16_CODE: [u8; 256] = {
    let mut t = [15u8; 256];
    let mut i = 0;
    while i < 16 {
        let c = NT16[i];
        t[c as usize] = i as u8;
        t[c.to_ascii_lowercase() as usize] = i as u8;
        i += 1;
    }
    t[b'0' as usize] = 1;
    t[b'1' as usize] = 2;
    t[b'2' as usize] = 4;
    t[b'3' as usize] = 8;
    t
};

/// htslib's 4-bit code of a base letter (`=ACMGRSVTWYHKDBN` are 0-15;
/// anything else is 15, N).
pub fn nt16_code(b: u8) -> u8 {
    NT16_CODE[b as usize]
}

/// A base as SAM shows it after BAM's 4-bit round trip.
const SAM_BASE: [u8; 256] = {
    let mut t = [0u8; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = NT16[NT16_CODE[i] as usize];
        i += 1;
    }
    t
};

/// Appends SAM bases as htslib reads them (`SAM_BASE`). Bases that are all A, C, G, T or N,
/// in either case, are copied and uppercased, which vectorises where the table does not.
fn push_bases(out: &mut Vec<u8>, seq: &[u8]) {
    let at = out.len();
    out.extend_from_slice(seq);
    out[at..].make_ascii_uppercase();
    if !plain_bases(&out[at..]) {
        out.truncate(at);
        out.extend(seq.iter().map(|&b| SAM_BASE[b as usize]));
    }
}

/// Whether uppercase bases are all A, C, G, T or N: on x86-64, 16 at a time with SSE2 (part
/// of x86-64, so always there); LLVM does not vectorise this test by itself.
fn plain_bases(s: &[u8]) -> bool {
    #[cfg(target_arch = "x86_64")]
    let s = {
        use std::arch::x86_64::{_mm_cmpeq_epi8, _mm_loadu_si128, _mm_movemask_epi8, _mm_or_si128, _mm_set1_epi8};
        let (blocks, rest) = s.as_chunks::<16>();
        for b in blocks {
            // SAFETY: SSE2 is part of x86-64, and the load reads the 16 bytes of `b`
            let ok = unsafe {
                let v = _mm_loadu_si128(b.as_ptr().cast());
                let eq = |c: u8| _mm_cmpeq_epi8(v, _mm_set1_epi8(c as i8));
                _mm_movemask_epi8(_mm_or_si128(_mm_or_si128(_mm_or_si128(eq(b'A'), eq(b'C')), _mm_or_si128(eq(b'G'), eq(b'T'))), eq(b'N')))
            };
            if ok != 0xffff {
                return false;
            }
        }
        rest
    };
    s.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'N'))
}

/// Appends the decimal digits of `v` (no allocation).
#[inline]
pub fn num(out: &mut Vec<u8>, v: i64) {
    let mut buf = [0u8; 20];
    let mut i = buf.len();
    let mut u = v.unsigned_abs();
    loop {
        i -= 1;
        buf[i] = b'0' + (u % 10) as u8;
        u /= 10;
        if u == 0 {
            break;
        }
    }
    if v < 0 {
        out.push(b'-');
    }
    out.extend_from_slice(&buf[i..]);
}

fn le<const N: usize>(v: &[u8], i: usize) -> [u8; N] {
    let mut b = [0u8; N];
    if let Some(s) = v.get(i..i + N) {
        b.copy_from_slice(s);
    }
    b
}

/// Appends one tag as `XX:T:value`, with integer types shown as `i` and
/// floats as C's `%g`.
pub fn format_tag(out: &mut Vec<u8>, k: [u8; 2], ty: u8, v: &[u8]) {
    out.extend_from_slice(&k);
    out.push(b':');
    let int = |out: &mut Vec<u8>, x: i64| {
        out.extend_from_slice(b"i:");
        num(out, x);
    };
    match ty {
        b'c' => int(out, v.first().map_or(0, |&b| b as i8 as i64)),
        b'C' => int(out, v.first().map_or(0, |&b| b as i64)),
        b's' => int(out, i16::from_le_bytes(le(v, 0)) as i64),
        b'S' => int(out, u16::from_le_bytes(le(v, 0)) as i64),
        b'i' => int(out, i32::from_le_bytes(le(v, 0)) as i64),
        b'I' => int(out, u32::from_le_bytes(le(v, 0)) as i64),
        b'A' => {
            out.extend_from_slice(b"A:");
            out.push(v.first().copied().unwrap_or(b' '));
        }
        b'f' => {
            out.extend_from_slice(b"f:");
            out.extend_from_slice(fmt_g(f32::from_le_bytes(le(v, 0)) as f64).as_bytes());
        }
        b'd' => {
            out.extend_from_slice(b"d:");
            out.extend_from_slice(fmt_g(f64::from_le_bytes(le(v, 0))).as_bytes());
        }
        b'Z' | b'H' => {
            out.push(ty);
            out.push(b':');
            let end = v.iter().position(|&b| b == 0).unwrap_or(v.len());
            out.extend_from_slice(&v[..end]);
        }
        b'B' => {
            let sub = v.first().copied().unwrap_or(b'c');
            let n = u32::from_le_bytes(le(v, 1)) as usize;
            out.extend_from_slice(b"B:");
            out.push(sub);
            let size = match sub {
                b'c' | b'C' | b'A' => 1,
                b's' | b'S' => 2,
                _ => 4,
            };
            for i in 0..n {
                let o = 5 + i * size;
                if o + size > v.len() {
                    break;
                }
                out.push(b',');
                match sub {
                    b'c' => num(out, v[o] as i8 as i64),
                    b'C' => num(out, v[o] as i64),
                    b's' => num(out, i16::from_le_bytes(le(v, o)) as i64),
                    b'S' => num(out, u16::from_le_bytes(le(v, o)) as i64),
                    b'i' => num(out, i32::from_le_bytes(le(v, o)) as i64),
                    b'I' => num(out, u32::from_le_bytes(le(v, o)) as i64),
                    b'f' => out.extend_from_slice(fmt_g(f32::from_le_bytes(le(v, o)) as f64).as_bytes()),
                    _ => out.push(b'?'),
                }
            }
        }
        _ => {
            out.extend_from_slice(b"Z:");
            out.extend_from_slice(v);
        }
    }
}

/// C's `printf("%g")`: six significant digits, trailing zeros dropped,
/// exponent form below 1e-4 and from 1e6.
pub fn fmt_g(x: f64) -> String {
    if x == 0.0 {
        return if x.is_sign_negative() { "-0".into() } else { "0".into() };
    }
    if !x.is_finite() {
        return if x.is_nan() {
            "nan".into()
        } else if x > 0.0 {
            "inf".into()
        } else {
            "-inf".into()
        };
    }
    let e = format!("{x:.5e}");
    let (mant, exp) = e.split_once('e').expect("exponent");
    let exp: i32 = exp.parse().expect("exponent");
    let trim = |s: &str| -> String {
        if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.').to_string() } else { s.to_string() }
    };
    if (-4..6).contains(&exp) {
        trim(&format!("{x:.*}", (5 - exp) as usize))
    } else {
        format!("{}e{}{:02}", trim(mant), if exp < 0 { '-' } else { '+' }, exp.abs())
    }
}

/// The SAM header text, with a trailing newline.
pub fn header_text(h: &SamHeader) -> &str {
    &h.text
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn printf_g() {
        for (x, want) in [
            (0.999937, "0.999937"),
            (48.1503, "48.1503"),
            (1e-5, "1e-05"),
            (123456789.0, "1.23457e+08"),
            (100.0, "100"),
            (0.0001, "0.0001"),
            (-2.5, "-2.5"),
            (999999.5, "1e+06"),
        ] {
            assert_eq!(fmt_g(x), want, "{x}");
        }
    }

    /// push_bases (16-byte SSE2 blocks, then the rest) gives what the table gives: plain
    /// bases in either case, and one other byte at any place, in a block or after them.
    #[test]
    fn push_bases_is_the_table() {
        let mut x = 0x2545_f491_4f6c_dd1du64;
        let mut rnd = |n: usize| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x % n as u64) as usize
        };
        let (mut seq, mut got) = (Vec::new(), Vec::new());
        for len in 0..80 {
            for trial in 0..60 {
                seq.clear();
                seq.extend((0..len).map(|_| b"ACGTNacgtn"[rnd(10)]));
                if trial > 0 && len > 0 {
                    seq[rnd(len)] = rnd(256) as u8;
                }
                got.clear();
                got.extend_from_slice(b"xy");
                push_bases(&mut got, &seq);
                let want: Vec<u8> = b"xy".iter().copied().chain(seq.iter().map(|&b| SAM_BASE[b as usize])).collect();
                assert_eq!(got, want, "{seq:?}");
            }
        }
    }
}

/// Reads SAM text (plain or gzip), chunk by chunk of whole lines; parse
/// chunks on any thread with [`decode_chunk`].
pub struct Reader<R: std::io::BufRead> {
    r: R,
    /// a partial line carried to the next chunk
    rest: Vec<u8>,
    eof: bool,
    names: std::sync::Arc<std::collections::HashMap<Vec<u8>, i32>>,
    /// The SAM header.
    pub header: SamHeader,
}

/// Whole SAM lines, with the reference name table to parse them.
pub struct Chunk {
    /// The lines.
    pub lines: Vec<u8>,
    names: std::sync::Arc<std::collections::HashMap<Vec<u8>, i32>>,
}

impl<R: std::io::BufRead> Reader<R> {
    /// Reads the header (the leading `@` lines).
    pub fn new(mut r: R) -> crate::Result<Self> {
        let mut text = String::new();
        let mut rest = Vec::new();
        loop {
            let buf = r.fill_buf()?;
            if buf.first() != Some(&b'@') {
                break;
            }
            let mut line = Vec::new();
            r.read_until(b'\n', &mut line)?;
            text.push_str(&String::from_utf8_lossy(&line));
            if !line.ends_with(b"\n") {
                text.push('\n');
            }
        }
        let header = SamHeader::parse(&text);
        let names = header.refs.iter().enumerate().map(|(i, (n, _))| (n.as_bytes().to_vec(), i as i32)).collect();
        rest.clear();
        Ok(Self { r, rest, eof: false, names: std::sync::Arc::new(names), header })
    }

    /// The next chunk of whole lines (about 4 MiB), or None at the end.
    pub fn next_chunk(&mut self) -> crate::Result<Option<Chunk>> {
        if self.eof && self.rest.is_empty() {
            return Ok(None);
        }
        let mut buf = std::mem::take(&mut self.rest);
        let want = 4 << 20;
        while buf.len() < want && !self.eof {
            let at = buf.len();
            buf.resize(want.max(at + 65536), 0);
            let n = self.r.read(&mut buf[at..])?;
            buf.truncate(at + n);
            if n == 0 {
                self.eof = true;
            }
        }
        let cut = if self.eof { buf.len() } else { buf.iter().rposition(|&b| b == b'\n').map_or(0, |i| i + 1) };
        self.rest = buf.split_off(cut);
        if buf.is_empty() && self.eof {
            return Ok(None);
        }
        Ok(Some(Chunk { lines: buf, names: std::sync::Arc::clone(&self.names) }))
    }
}

fn bad_line(line: &[u8]) -> crate::Error {
    crate::Error::Format(format!("bad SAM line: {}", String::from_utf8_lossy(&line[..line.len().min(200)])))
}

fn sam_err(line: &[u8], what: &str) -> crate::Error {
    crate::Error::Format(format!("{what} in SAM line: {}", String::from_utf8_lossy(&line[..line.len().min(200)])))
}

fn parse_num<T: std::str::FromStr>(s: &[u8], line: &[u8]) -> crate::Result<T> {
    std::str::from_utf8(s).ok().and_then(|x| x.parse().ok()).ok_or_else(|| bad_line(line))
}

/// CIGAR operations that consume the query: M, I, S, = and X (bits by operation code).
const QUERY_OPS: u32 = 1 << cigar::M | 1 << cigar::I | 1 << cigar::S | 1 << 7 | 1 << 8;

/// POS and PNEXT: unsigned, as htslib reads them (so -1 is an error).
fn parse_pos(s: &[u8], line: &[u8]) -> crate::Result<i64> {
    let v: u64 = parse_num(s, line)?;
    i64::try_from(v).map_err(|_| bad_line(line))
}

/// Parses the lines of a chunk into `out`.
///
/// Records come out as samtools 1.20 shows them, so htslib's rules for reading SAM
/// (`sam_parse1`) apply: a read at position 0 loses its reference; a read with no reference
/// or no CIGAR is flagged unmapped (0x4); RNEXT `=` takes the reference as changed, and a
/// mate at position 0 loses its reference; bases go through htslib's table (`U` and `.` are
/// N). As in htslib, every line after the header is a record, one starting with `@` too, and
/// an empty line is an error, as are a QNAME over 254 characters, a CIGAR without operations
/// or with trailing digits, a CIGAR and SEQ of different lengths, and SEQ and QUAL of
/// different lengths. QUAL characters and tags are checked only when they are decoded.
pub fn decode_chunk(chunk: &Chunk, want: &crate::Want, out: &mut crate::Records) -> crate::Result<()> {
    let keep_tags = want.all_tags || !want.tags.is_empty();
    if chunk.lines.is_empty() {
        return Ok(());
    }
    // chunks end with a newline (but for a last line without one): every piece is a line
    let body = chunk.lines.strip_suffix(b"\n").unwrap_or(&chunk.lines);
    for line in body.split(|&b| b == b'\n') {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if line.is_empty() {
            return Err(crate::Error::Format("empty line in SAM records".into()));
        }
        let mut f = line.split(|&b| b == b'\t');
        let mut next = || f.next().ok_or_else(|| bad_line(line));
        let (qname, flag, rname, pos, mapq, cig) = (next()?, next()?, next()?, next()?, next()?, next()?);
        let (rnext, pnext, tlen, seq, qual) = (next()?, next()?, next()?, next()?, next()?);
        if qname.len() > 254 {
            return Err(sam_err(line, "query name longer than 254 characters"));
        }
        let r = out.push();
        let id = |n: &[u8]| -> crate::Result<i32> {
            if n == b"*" { Ok(-1) } else { chunk.names.get(n).copied().ok_or_else(|| bad_line(line)) }
        };
        r.flag = parse_num(flag, line)?;
        r.ref_id = id(rname)?;
        r.pos = parse_pos(pos, line)?;
        if r.pos == 0 {
            r.ref_id = -1;
        }
        if r.ref_id < 0 {
            r.flag |= 4;
        }
        r.mapq = parse_num(mapq, line)?;
        r.mate_ref = if rnext == b"=" { r.ref_id } else { id(rnext)? };
        r.mate_pos = parse_pos(pnext, line)?;
        if r.mate_pos == 0 {
            r.mate_ref = -1;
        }
        r.tlen = parse_num(tlen, line)?;
        if want.names {
            r.name.extend_from_slice(qname);
        }
        let mut qlen = 0u64;
        if cig == b"*" {
            r.flag |= 4;
        } else {
            let (mut n, mut digits) = (0u32, false);
            for &c in cig {
                if c.is_ascii_digit() {
                    // BAM holds 28 bits; htslib refuses longer operations
                    n = n.checked_mul(10).and_then(|n| n.checked_add((c - b'0') as u32)).filter(|&n| n < 1 << 28).ok_or_else(|| sam_err(line, "CIGAR operation too long"))?;
                    digits = true;
                } else {
                    let op = cigar::LETTERS.iter().position(|&l| l == c).ok_or_else(|| bad_line(line))? as u32;
                    r.cigar.push(n << 4 | op);
                    if QUERY_OPS & (1 << op) != 0 {
                        qlen += n as u64;
                    }
                    (n, digits) = (0, false);
                }
            }
            if digits || r.cigar.is_empty() {
                return Err(sam_err(line, "CIGAR without an operation"));
            }
        }
        let l_seq = if seq == b"*" { 0 } else { seq.len() };
        if l_seq > 0 && !r.cigar.is_empty() && qlen != l_seq as u64 {
            return Err(sam_err(line, "CIGAR and SEQ of different lengths"));
        }
        if qual != b"*" && qual.len() != l_seq {
            return Err(sam_err(line, "SEQ and QUAL of different lengths"));
        }
        r.end = if r.flag & 4 == 0 && !r.cigar.is_empty() { r.pos + r.ref_len() - 1 } else { r.pos };
        if !(want.cigar || want.seq || want.tlen) {
            r.cigar.clear();
        }
        if want.seq && seq != b"*" {
            push_bases(&mut r.seq, seq);
        }
        if want.qual && qual != b"*" {
            let at = r.qual.len();
            r.qual.extend(qual.iter().map(|q| q.wrapping_sub(33)));
            // htslib's test: a character below '!' or above 160 sets the top bit
            if r.qual[at..].iter().fold(0, |a, &q| a | q) & 0x80 != 0 {
                return Err(sam_err(line, "invalid QUAL character"));
            }
        }
        if keep_tags {
            for t in f {
                if t.len() < 5 || t[2] != b':' || t[4] != b':' {
                    return Err(bad_line(line));
                }
                let name = [t[0], t[1]];
                if want.all_tags || want.tags.contains(&name) {
                    push_tag(&mut r.aux, name, t[3], &t[5..]).ok_or_else(|| bad_line(line))?;
                }
            }
        }
    }
    Ok(())
}

/// Appends a SAM text tag to a BAM-layout buffer (integers in the
/// smallest type, as htslib).
///
/// As htslib 1.20's `aux_parse`: types `a`, `c` and `C` are read as `A`, `I` as `i`, and `d`
/// (a double) is taken; an integer written with a minus sign gets a signed type, `-0` too;
/// floats are read as doubles and then rounded to single precision (`strtod`; rounding the text
/// straight to single precision differs where the double falls on a halfway point); and a B
/// array with a value its subtype cannot hold takes the smallest subtype that holds them all
/// (see [`push_b_array`]).
fn push_tag(aux: &mut Vec<u8>, name: [u8; 2], ty: u8, v: &[u8]) -> Option<()> {
    let s = std::str::from_utf8(v).ok()?;
    aux.extend_from_slice(&name);
    match ty {
        b'A' | b'a' | b'c' | b'C' => {
            aux.push(b'A');
            aux.push(*v.first()?);
        }
        b'i' | b'I' => {
            let x: i64 = s.parse().ok()?;
            // htslib: a negative value must fit int32, any other uint32
            if x < i64::from(i32::MIN) || x > i64::from(u32::MAX) {
                return None;
            }
            if s.starts_with('-') {
                if x >= -128 {
                    aux.push(b'c');
                    aux.push(x as i8 as u8);
                } else if x >= -32768 {
                    aux.push(b's');
                    aux.extend_from_slice(&(x as i16).to_le_bytes());
                } else {
                    aux.push(b'i');
                    aux.extend_from_slice(&(x as i32).to_le_bytes());
                }
            } else if x <= 255 {
                aux.push(b'C');
                aux.push(x as u8);
            } else if x <= 65535 {
                aux.push(b'S');
                aux.extend_from_slice(&(x as u16).to_le_bytes());
            } else {
                aux.push(b'I');
                aux.extend_from_slice(&(x as u32).to_le_bytes());
            }
        }
        b'f' => {
            aux.push(b'f');
            aux.extend_from_slice(&(s.parse::<f64>().ok()? as f32).to_le_bytes());
        }
        b'd' => {
            aux.push(b'd');
            aux.extend_from_slice(&s.parse::<f64>().ok()?.to_le_bytes());
        }
        b'Z' | b'H' => {
            if ty == b'H' && !v.len().is_multiple_of(2) {
                return None;
            }
            aux.push(ty);
            aux.extend_from_slice(v);
            aux.push(0);
        }
        b'B' => {
            let mut it = s.split(',');
            let sub = it.next()?.as_bytes();
            // the subtype is one letter, then a comma or the end
            let [sub] = *sub else { return None };
            push_b_array(aux, sub, &it.collect::<Vec<_>>())?;
        }
        _ => return None,
    }
    Some(())
}

/// Appends a B array (from its `B`) as htslib 1.20's `sam_parse_B_vals` reads it: an empty
/// value is 0; when a value does not fit the subtype (or an unsigned subtype has a negative
/// one), the array takes the smallest subtype that holds them all, counting from 0: c, s or i
/// when one is negative, else C (up to 254 only, as htslib), S or I. Floats are read as
/// doubles, then rounded.
fn push_b_array(aux: &mut Vec<u8>, sub: u8, vals: &[&str]) -> Option<()> {
    aux.push(b'B');
    let count = u32::try_from(vals.len()).ok()?.to_le_bytes();
    if sub == b'f' {
        aux.push(b'f');
        aux.extend_from_slice(&count);
        for x in vals {
            let v = if x.is_empty() { 0.0 } else { x.parse::<f64>().ok()? };
            aux.extend_from_slice(&(v as f32).to_le_bytes());
        }
        return Some(());
    }
    let range = |sub: u8| -> Option<(i64, i64)> {
        Some(match sub {
            b'c' => (-128, 127),
            b'C' => (0, 255),
            b's' => (-32768, 32767),
            b'S' => (0, 65535),
            b'i' => (i32::MIN.into(), i32::MAX.into()),
            b'I' => (0, u32::MAX.into()),
            _ => return None,
        })
    };
    let v: Vec<i64> = vals.iter().map(|x| if x.is_empty() { Some(0) } else { x.parse().ok() }).collect::<Option<_>>()?;
    // an unsigned subtype takes no minus sign, not even on 0
    let fits = |sub: u8| {
        range(sub).is_some_and(|(lo, hi)| v.iter().all(|x| (lo..=hi).contains(x)) && (lo < 0 || !vals.iter().any(|x| x.starts_with('-'))))
    };
    range(sub)?;
    let sub = if fits(sub) {
        sub
    } else {
        let (min, max) = (v.iter().fold(0, |a, &x| a.min(x)), v.iter().fold(0, |a, &x| a.max(x)));
        let within = |lo: i64, hi: i64| min >= lo && max <= hi;
        match () {
            _ if min < 0 && within(-128, 127) => b'c',
            _ if min < 0 && within(-32768, 32767) => b's',
            _ if min < 0 && within(i32::MIN.into(), i32::MAX.into()) => b'i',
            _ if min >= 0 && max < 255 => b'C',
            _ if min >= 0 && max <= 65535 => b'S',
            _ if min >= 0 && max <= u32::MAX.into() => b'I',
            _ => return None,
        }
    };
    // htslib retypes once: `-0` in an unsigned array, retyped unsigned, is an error there
    if !fits(sub) {
        return None;
    }
    aux.push(sub);
    aux.extend_from_slice(&count);
    for x in v {
        match sub {
            b'c' | b'C' => aux.push(x as u8),
            b's' | b'S' => aux.extend_from_slice(&(x as u16).to_le_bytes()),
            _ => aux.extend_from_slice(&(x as u32).to_le_bytes()),
        }
    }
    Some(())
}
