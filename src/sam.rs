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

/// htslib's `seq_nt16_table`: base letter (either case) to 4-bit code.
const NT16_CODE: [u8; 256] = {
    let mut t = [15u8; 256];
    let mut i = 0;
    while i < 16 {
        let c = NT16[i];
        t[c as usize] = i as u8;
        t[c.to_ascii_lowercase() as usize] = i as u8;
        i += 1;
    }
    t[b'U' as usize] = 8;
    t[b'u' as usize] = 8;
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

fn parse_num<T: std::str::FromStr>(s: &[u8], line: &[u8]) -> crate::Result<T> {
    std::str::from_utf8(s).ok().and_then(|x| x.parse().ok()).ok_or_else(|| bad_line(line))
}

/// Parses the lines of a chunk into `out`.
pub fn decode_chunk(chunk: &Chunk, want: &crate::Want, out: &mut crate::Records) -> crate::Result<()> {
    let keep_tags = want.all_tags || !want.tags.is_empty();
    for line in chunk.lines.split(|&b| b == b'\n') {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if line.is_empty() || line[0] == b'@' {
            continue;
        }
        let mut f = line.split(|&b| b == b'\t');
        let mut next = || f.next().ok_or_else(|| bad_line(line));
        let (qname, flag, rname, pos, mapq, cig) = (next()?, next()?, next()?, next()?, next()?, next()?);
        let (rnext, pnext, tlen, seq, qual) = (next()?, next()?, next()?, next()?, next()?);
        let r = out.push();
        let id = |n: &[u8]| -> crate::Result<i32> {
            if n == b"*" { Ok(-1) } else { chunk.names.get(n).copied().ok_or_else(|| bad_line(line)) }
        };
        r.flag = parse_num(flag, line)?;
        r.ref_id = id(rname)?;
        r.pos = parse_num(pos, line)?;
        r.mapq = parse_num(mapq, line)?;
        r.mate_ref = if rnext == b"=" { r.ref_id } else { id(rnext)? };
        r.mate_pos = parse_num(pnext, line)?;
        r.tlen = parse_num(tlen, line)?;
        if want.names && qname != b"*" {
            r.name.extend_from_slice(qname);
        }
        if cig != b"*" {
            let mut n = 0u32;
            for &c in cig {
                if c.is_ascii_digit() {
                    n = n * 10 + (c - b'0') as u32;
                } else {
                    let op = cigar::LETTERS.iter().position(|&l| l == c).ok_or_else(|| bad_line(line))? as u32;
                    r.cigar.push(n << 4 | op);
                    n = 0;
                }
            }
        }
        r.end = if r.flag & 4 == 0 && !r.cigar.is_empty() { r.pos + r.ref_len() - 1 } else { r.pos };
        if !(want.cigar || want.seq || want.tlen) {
            r.cigar.clear();
        }
        if want.seq && seq != b"*" {
            r.seq.extend(seq.iter().map(|b| b.to_ascii_uppercase()));
        }
        if want.qual && qual != b"*" {
            r.qual.extend(qual.iter().map(|q| q.wrapping_sub(33)));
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
fn push_tag(aux: &mut Vec<u8>, name: [u8; 2], ty: u8, v: &[u8]) -> Option<()> {
    let s = std::str::from_utf8(v).ok()?;
    aux.extend_from_slice(&name);
    match ty {
        b'A' => {
            aux.push(b'A');
            aux.push(*v.first()?);
        }
        b'i' => {
            let x: i64 = s.parse().ok()?;
            if x < 0 {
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
            aux.extend_from_slice(&s.parse::<f32>().ok()?.to_le_bytes());
        }
        b'Z' | b'H' => {
            aux.push(ty);
            aux.extend_from_slice(v);
            aux.push(0);
        }
        b'B' => {
            let mut it = s.split(',');
            let sub = it.next()?.as_bytes().first().copied()?;
            let vals: Vec<&str> = it.collect();
            aux.push(b'B');
            aux.push(sub);
            aux.extend_from_slice(&(vals.len() as u32).to_le_bytes());
            for x in vals {
                match sub {
                    b'c' => aux.push(x.parse::<i8>().ok()? as u8),
                    b'C' => aux.push(x.parse::<u8>().ok()?),
                    b's' => aux.extend_from_slice(&x.parse::<i16>().ok()?.to_le_bytes()),
                    b'S' => aux.extend_from_slice(&x.parse::<u16>().ok()?.to_le_bytes()),
                    b'i' => aux.extend_from_slice(&x.parse::<i32>().ok()?.to_le_bytes()),
                    b'I' => aux.extend_from_slice(&x.parse::<u32>().ok()?.to_le_bytes()),
                    b'f' => aux.extend_from_slice(&x.parse::<f32>().ok()?.to_le_bytes()),
                    _ => return None,
                }
            }
        }
        _ => return None,
    }
    Some(())
}
