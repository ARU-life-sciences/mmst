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
