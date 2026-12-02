//! mmst against samtools: synthetic reads (tests/data/make.py) written by
//! samtools as CRAM 3.0 and the three CRAM 3.1 profiles, with samtools'
//! own outputs as the expected results.

use mmst::cram::{Context, Want, decode_slice_with};
use mmst::{Fasta, Record, SamHeader};
use std::path::PathBuf;

fn data(f: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(f)
}

fn expected(f: &str) -> String {
    std::fs::read_to_string(data(f)).expect("expected output")
}

/// Every record of a CRAM, decoded with `want` and the test reference.
fn records(cram: &str, want: &Want) -> (SamHeader, Vec<Record>) {
    let fasta = Fasta::open(data("ref.fa")).expect("reference");
    let mut r = mmst::open_cram(data(cram)).expect("open");
    let header = r.header.clone();
    let ctx = Context { header: Some(&header), reference: Some(&fasta), name_prefix: cram, ..Default::default() };
    let mut out = Vec::new();
    while let Some(c) = r.next_container().expect("container") {
        if c.n_records <= 0 {
            continue;
        }
        let (ch, slices) = c.parse().expect("parse");
        for s in &slices {
            out.extend(decode_slice_with(&ch, s, want, &ctx).expect("decode"));
        }
    }
    (header, out)
}

fn sam_lines(h: &SamHeader, recs: &[Record]) -> Vec<String> {
    let mut out = Vec::new();
    for r in recs {
        mmst::sam::format_record(&mut out, r, h);
    }
    String::from_utf8(out).expect("utf8").lines().map(String::from).collect()
}

fn expected_records(f: &str) -> Vec<String> {
    expected(f).lines().filter(|l| !l.starts_with('@')).map(String::from).collect()
}

fn same(got: &[String], want: &[String], what: &str) {
    assert_eq!(got.len(), want.len(), "{what}: record count");
    for (i, (g, w)) in got.iter().zip(want).enumerate() {
        assert_eq!(g, w, "{what}: record {i}");
    }
}

#[test]
fn sam_matches_samtools_all_profiles() {
    let want = expected_records("expected.sam");
    for cram in ["v30.cram", "v31_normal.cram", "v31_small.cram", "v31_archive.cram"] {
        let (h, recs) = records(cram, &Want::all());
        same(&sam_lines(&h, &recs), &want, cram);
    }
}

#[test]
fn header_matches_samtools() {
    let (h, _) = records("v30.cram", &Want::default());
    let want: String = expected("expected.sam").lines().filter(|l| l.starts_with('@')).map(|l| format!("{l}\n")).collect();
    assert_eq!(h.text, want);
}

#[test]
fn flagstat_and_idxstats_match_samtools() {
    let (h, recs) = records("v30.cram", &mmst::stats::Flagstat::want());
    let mut f = mmst::stats::Flagstat::default();
    recs.iter().for_each(|r| f.add(r));
    let mut out = Vec::new();
    f.write(&mut out).expect("write");
    assert_eq!(String::from_utf8(out).expect("utf8"), expected("expected.flagstat"));

    let (_, recs) = records("v31_archive.cram", &mmst::stats::Idxstats::want());
    let mut s = mmst::stats::Idxstats::new(h.refs.len());
    recs.iter().for_each(|r| s.add(r));
    let mut out = Vec::new();
    s.write(&mut out, &h).expect("write");
    assert_eq!(String::from_utf8(out).expect("utf8"), expected("expected.idxstats"));
}

#[test]
fn fastq_matches_samtools() {
    for cram in ["v30.cram", "v31_small.cram"] {
        let (_, recs) = records(cram, &mmst::stats::fastq_want());
        let mut out = Vec::new();
        for r in recs.iter().filter(|r| r.flag & 0x900 == 0) {
            mmst::stats::format_fastq(&mut out, r, true);
        }
        assert_eq!(String::from_utf8(out).expect("utf8"), expected("expected.fq"), "{cram}");
    }
}

#[test]
fn depth_matches_samtools_bedcov() {
    let (h, recs) = records("v30.cram", &mmst::stats::WindowDepth::want());
    let d = mmst::stats::WindowDepth::new(&h, 3000);
    for r in recs.iter().filter(|r| r.flag & 0x704 == 0) {
        d.add(r);
    }
    let mut out = Vec::new();
    d.write_bed(&mut out, &h).expect("write");
    let got: Vec<(String, u64)> = String::from_utf8(out)
        .expect("utf8")
        .lines()
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[0].to_string(), f[3].parse().expect("sum"))
        })
        .collect();
    // windows.bed: chrA 0-3000, chrA 3000-6000, chrB 0-4000 (two windows here)
    let want: Vec<u64> = expected("expected.bedcov").lines().map(|l| l.split('\t').nth(3).expect("sum").parse().expect("sum")).collect();
    assert_eq!(got[0].1, want[0]);
    assert_eq!(got[1].1, want[1]);
    assert_eq!(got[2].1 + got[3].1, want[2]);
}

#[test]
fn region_query_matches_samtools() {
    let fasta = Fasta::open(data("ref.fa")).expect("reference");
    let mut r = mmst::open_cram(data("v30.cram")).expect("open");
    let header = r.header.clone();
    let ctx = Context { header: Some(&header), reference: Some(&fasta), name_prefix: "", ..Default::default() };
    let crai = mmst::index::Crai::read(data("v30.cram.crai")).expect("crai");
    let region = mmst::index::Region::parse("chrA:2000-2600", &header).expect("region");
    let mut got = Vec::new();
    mmst::index::query(&mut r, &crai, &region, &Want::all(), &ctx, |recs| {
        got.extend(sam_lines(&header, &recs));
        true
    })
    .expect("query");
    same(&got, &expected_records("expected.region.sam"), "region");
}

#[test]
fn selective_decoding_agrees_with_full() {
    // fields decoded alone must equal the same fields decoded with everything
    let (_, all) = records("v31_normal.cram", &Want::all());
    let (_, few) = records("v31_normal.cram", &Want { mapq: true, cigar: true, ..Default::default() });
    for (a, b) in all.iter().zip(&few) {
        assert_eq!((a.flag & !0x29, a.ref_id, a.pos, a.mapq, &a.cigar, a.end), (b.flag & !0x29, b.ref_id, b.pos, b.mapq, &b.cigar, b.end));
    }
}

#[test]
fn wrong_reference_is_an_error() {
    // one base changed: the slices' MD5s no longer match
    let mut seqs = mmst::reference::InMemory::default();
    let text = std::fs::read_to_string(data("ref.fa")).expect("ref");
    let mut name = String::new();
    let mut seq = Vec::new();
    for line in text.lines().chain([">end"]) {
        if let Some(h) = line.strip_prefix('>') {
            if !name.is_empty() {
                seqs.insert(name.clone(), std::mem::take(&mut seq));
            }
            name = h.split_whitespace().next().unwrap_or("").to_string();
        } else {
            seq.extend_from_slice(line.as_bytes());
        }
    }
    let good = seqs.clone();
    let s = std::sync::Arc::make_mut(seqs.0.get_mut("chrA").expect("chrA"));
    s[1000] = if s[1000] == b'A' { b'C' } else { b'A' };
    let mut r = mmst::open_cram(data("v30.cram")).expect("open");
    let header = r.header.clone();
    let c = r.next_container().expect("read").expect("container");
    let (ch, slices) = c.parse().expect("parse");
    let ctx = |reference| Context { header: Some(&header), reference: Some(reference), ..Default::default() };
    assert!(decode_slice_with(&ch, &slices[0], &Want::all(), &ctx(&good)).is_ok());
    let err = decode_slice_with(&ch, &slices[0], &Want::all(), &ctx(&seqs)).expect_err("wrong reference");
    assert!(err.to_string().contains("MD5"), "{err}");
}

/// Every record of a BAM or SAM file, through the common Source trait.
fn any_records(path: &std::path::Path, want: &Want) -> (SamHeader, Vec<Record>) {
    use mmst::Source;
    let mut r = mmst::open(path).expect("open");
    let header = r.header().clone();
    let mut out = mmst::Records::new();
    while let Some(c) = r.next_chunk(want).expect("chunk") {
        mmst::AnyReader::decode(&c, want, &Context::default(), &mut out).expect("decode");
    }
    (header, out.into_vec())
}

#[test]
fn bam_and_sam_input_match_samtools() {
    let want = expected_records("expected.sam");
    for f in ["v30.bam", "expected.sam"] {
        let (h, recs) = any_records(&data(f), &Want::all());
        same(&sam_lines(&h, &recs), &want, f);
    }
}

#[test]
fn index_build_matches_samtools() {
    let built = mmst::index::build(data("v30.cram")).expect("build");
    let theirs = mmst::index::Crai::read(data("v30.cram.crai")).expect("read");
    assert_eq!(built.to_text(), theirs.to_text());
}

#[test]
fn cram_written_by_mmst_reads_back() {
    let fasta = Fasta::open(data("ref.fa")).expect("reference");
    for src in ["v30.cram", "v30.bam", "expected.sam"] {
        let (header, recs) = if src.ends_with(".cram") {
            records(src, &Want::all())
        } else {
            any_records(&data(src), &Want::all())
        };
        // both versions, and 3.1 at a level that tries every codec
        for (minor, level) in [(0u8, 5u32), (1, 5), (1, 9)] {
        let o = mmst::write::Options { minor, level };
        let mut file = Vec::new();
        let mut w = mmst::write::Writer::with_options(&mut file, &header, &o).expect("writer");
        // several containers, so record numbering and the index are exercised
        for chunk in recs.chunks(100) {
            w.write(mmst::write::encode(chunk, &header, Some(&fasta), &o).expect("encode")).expect("write");
        }
        let index = w.finish().expect("finish");
        assert_eq!(&file[4..6], &[3, minor]);
        let path = std::env::temp_dir().join(format!("mmst_test_{}_{minor}_{level}_{src}.cram", std::process::id()));
        std::fs::write(&path, &file).expect("save");
        let mut r = mmst::open_cram(&path).expect("open");
        let h2 = r.header.clone();
        let ctx = Context { header: Some(&h2), reference: Some(&fasta), ..Default::default() };
        let mut back = Vec::new();
        while let Some(c) = r.next_container().expect("container") {
            if c.n_records > 0 {
                let (ch, slices) = c.parse().expect("parse");
                for s in &slices {
                    back.extend(decode_slice_with(&ch, s, &Want::all(), &ctx).expect("decode"));
                }
            }
        }
        same(&sam_lines(&h2, &back), &expected_records("expected.sam"), src);
        assert_eq!(index.to_text(), mmst::index::build(&path).expect("index").to_text(), "{src} index");
        std::fs::remove_file(&path).ok();
        }
    }
}

#[test]
fn contacts_from_bam_match_cram() {
    let o = mmst::hic::ContactOptions::default();
    let mut a = Vec::new();
    let mut r = mmst::open_cram(data("v30.cram")).expect("cram");
    mmst::hic::contacts(&mut r, &o, |cs| a.extend_from_slice(cs)).expect("contacts");
    for f in ["v30.bam", "v30.cram", "expected.sam"] {
        let mut b = Vec::new();
        let mut r2 = mmst::open(data(f)).expect("open");
        mmst::hic::contacts_any(&mut r2, &o, |cs| b.extend_from_slice(cs)).expect("contacts_any");
        let (mut x, mut y) = (a.clone(), b);
        x.sort();
        y.sort();
        assert!(!x.is_empty());
        assert_eq!(x, y, "{f}");
    }
}

#[test]
fn record_iterator_matches_samtools() {
    use mmst::Source;
    let want = expected_records("expected.sam");
    for f in ["v30.bam", "expected.sam"] {
        let mut r = mmst::open(data(f)).expect("open");
        let h = r.header().clone();
        let recs: Vec<Record> = r.records(&Want::all()).collect::<mmst::Result<_>>().expect("records");
        same(&sam_lines(&h, &recs), &want, f);
    }
    // CRAM: the bases of mapped reads need the reference
    let fasta = Fasta::open(data("ref.fa")).expect("reference");
    let mut r = mmst::open(data("v30.cram")).expect("open");
    let h = r.header().clone();
    let ctx = Context { header: Some(&h), reference: Some(&fasta), name_prefix: "v30.cram", ..Default::default() };
    let recs: Vec<Record> = r.records_with(&Want::all(), ctx).collect::<mmst::Result<_>>().expect("records");
    same(&sam_lines(&h, &recs), &want, "v30.cram");
    let mut r = mmst::open(data("v30.cram")).expect("open");
    let err = r.records(&Want::all()).find_map(|x| x.err());
    assert!(matches!(err, Some(mmst::Error::Reference(_))), "{err:?}");
    // ... unless '=' bases are asked for
    let mut r = mmst::open(data("v30.cram")).expect("open");
    let ctx = Context { require_reference: false, ..Default::default() };
    assert!(r.records_with(&Want::all(), ctx).all(|x| x.is_ok()));
}

#[test]
fn flag_helpers() {
    let (h, recs) = any_records(&data("v30.bam"), &Want::all());
    for r in &recs {
        assert_eq!(r.is_reverse(), r.flag & 0x10 != 0);
        assert_eq!(r.is_primary(), r.flag & 0x900 == 0);
        assert_eq!(r.is_mapped(), !r.is_unmapped());
        assert_eq!(r.ref_name(&h).is_some(), r.ref_id >= 0);
    }
    assert!(recs.iter().any(|r| r.is_read2()) && recs.iter().any(|r| r.is_supplementary()));
}

#[test]
fn convert_round_trip_and_parallel_count() {
    use mmst::Source;
    let fasta = Fasta::open(data("ref.fa")).expect("reference");
    let path = std::env::temp_dir().join(format!("mmst_convert_{}.cram", std::process::id()));
    let (n, index) = mmst::write::convert(data("v30.bam"), &path, Some(&fasta), &Default::default()).expect("convert");
    let want = expected_records("expected.sam");
    assert_eq!(n as usize, want.len());
    assert_eq!(index.to_text(), mmst::index::build(&path).expect("index").to_text());
    let mut r = mmst::open(&path).expect("open");
    let h = r.header().clone();
    let ctx = Context { header: Some(&h), reference: Some(&fasta), ..Default::default() };
    let recs: Vec<Record> = r.records_with(&Want::all(), ctx).collect::<mmst::Result<_>>().expect("records");
    same(&sam_lines(&h, &recs), &want, "converted");
    let count = std::sync::atomic::AtomicUsize::new(0);
    let mut r = mmst::open(&path).expect("open");
    mmst::par::for_each_record(&mut r, &Want::default(), &Context::default(), |_| {
        count.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    })
    .expect("walk");
    assert_eq!(count.into_inner(), want.len());
    std::fs::remove_file(&path).ok();
}
