//! The CRAM codec test streams of samtools/hts-specs (`test/cram/codecs`): each stream is
//! decoded with mmst's codec and compared with the original in `codecs/gzip`, prepared as that
//! folder's README describes (qualities: the first column with no newlines; names: one per
//! line, which tok3 gives NUL-terminated; u32: as it is; fqzcomp: Phred, without the +33).
//!
//! It needs a checkout of hts-specs, so it is skipped unless HTS_SPECS names its `test/` folder:
//!
//!     HTS_SPECS=/path/to/hts-specs/test cargo test --release --test hts_specs -- --nocapture
//!
//! The whole-file SAM, BAM and CRAM tests are compared with samtools by dev/hts-specs/run.sh.

use std::io::Read;
use std::path::{Path, PathBuf};

fn root() -> Option<PathBuf> {
    let p = PathBuf::from(std::env::var_os("HTS_SPECS")?).join("cram/codecs");
    assert!(p.is_dir(), "HTS_SPECS is set but {} is not a folder", p.display());
    Some(p)
}

fn gunzip(p: &Path) -> Vec<u8> {
    let mut out = Vec::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(p).expect("open original"))
        .read_to_end(&mut out)
        .expect("gunzip");
    out
}

/// The data a codec stream should decode to, from its original `gzip/BASE.gz`.
fn expected(codecs: &Path, base: &str) -> Vec<u8> {
    let raw = gunzip(&codecs.join("gzip").join(format!("{base}.gz")));
    if base == "u32" || base.ends_with(".names") {
        return raw;
    }
    // quality files: the first field of each line, concatenated
    let mut out = Vec::with_capacity(raw.len());
    for line in raw.split(|&b| b == b'\n') {
        out.extend(line.split(|&b| b == b' ' || b == b'\t').next().unwrap_or_default());
    }
    out
}

fn decode(codec: &str, data: &[u8], size: usize) -> mmst::Result<Vec<u8>> {
    match codec {
        "rans4x8" => mmst::rans::decode_4x8(data),
        "ransNx16" => mmst::rans_nx16::decode_nx16(data, size),
        "range" => mmst::arith::decode(data, size),
        "fqzcomp" => mmst::fqzcomp::decode(data),
        "tok3" => mmst::tok3::decode(data).map(|v| {
            // NUL-terminated names to one per line
            v.into_iter().map(|b| if b == 0 { b'\n' } else { b }).collect()
        }),
        _ => unreachable!(),
    }
}

#[test]
fn codec_streams_decode_to_their_originals() {
    let Some(codecs) = root() else {
        eprintln!("HTS_SPECS not set: skipping the hts-specs codec streams");
        return;
    };
    let mut n = 0;
    let mut bad = Vec::new();
    for codec in ["rans4x8", "ransNx16", "range", "fqzcomp", "tok3"] {
        let mut files: Vec<PathBuf> = std::fs::read_dir(codecs.join(codec))
            .expect("codec folder")
            .map(|e| e.expect("entry").path())
            .filter(|p| !matches!(p.file_name().and_then(|f| f.to_str()), Some("README.md" | "LICENSE")))
            .collect();
        files.sort();
        for f in files {
            let name = f.file_name().unwrap().to_string_lossy().into_owned();
            let base = name.rsplit_once('.').expect("BASE.VARIANT").0;
            let mut want = expected(&codecs, base);
            if codec == "fqzcomp" {
                // htscodecs' fqzcomp_qual_test (which made these) takes 33 off the ASCII
                // qualities before compressing, so the streams hold Phred values as CRAM does
                want.iter_mut().for_each(|q| *q -= 33);
            }
            let data = std::fs::read(&f).expect("read stream");
            n += 1;
            match std::panic::catch_unwind(|| decode(codec, &data, want.len())) {
                Ok(Ok(got)) if got == want => {}
                Ok(Ok(got)) => {
                    let at = got.iter().zip(&want).position(|(a, b)| a != b).unwrap_or(got.len().min(want.len()));
                    let show = |v: &[u8]| format!("{:?}", &v[at..v.len().min(at + 8)]);
                    bad.push(format!(
                        "{codec}/{name}: {} bytes, expected {}; first difference at byte {at}: {} vs {}",
                        got.len(),
                        want.len(),
                        show(&got),
                        show(&want)
                    ));
                }
                Ok(Err(e)) => bad.push(format!("{codec}/{name}: error: {e}")),
                Err(_) => bad.push(format!("{codec}/{name}: PANIC")),
            }
        }
    }
    eprintln!("{n} codec streams, {} differ", bad.len());
    assert!(n >= 197, "only {n} streams found");
    assert!(bad.is_empty(), "{} of {n} codec streams differ:\n{}", bad.len(), bad.join("\n"));
}
