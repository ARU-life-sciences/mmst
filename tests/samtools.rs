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

// BAM writing, against samtools 1.20's `view -b --no-PG`: expected.bam is its BAM of v30.cram,
// v30.bam its own BAM-to-BAM output, expected.edge.bam its BAM of edge.sam.gz (edge.py: every
// tag type and B subtype, the tags htslib takes beyond the spec, CIGARs of more than 65,535
// operations, a read of 300,000 bases, ...). Compressed bytes depend on libdeflate's version, so
// the blocks are compared inflated, one by one: that checks the layout as well as the bytes.

/// mmst's exit status, standard output and standard error for `args`, run quietly.
fn mmst_run(args: &[&str]) -> (bool, Vec<u8>, String) {
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_mmst"))
        .args(args)
        .env("MM_LOG", "quiet")
        .env_remove("MM_NO_PROVENANCE")
        .output()
        .expect("run mmst");
    (out.status.success(), out.stdout, String::from_utf8_lossy(&out.stderr).into_owned())
}

/// mmst's standard output for `args`, which must succeed.
fn mmst_ok(args: &[&str]) -> Vec<u8> {
    let (ok, out, err) = mmst_run(args);
    assert!(ok, "{args:?}: {err}");
    out
}

/// A BGZF file's blocks: compressed address and inflated bytes of each.
fn bgzf_blocks(b: &[u8]) -> Vec<(u64, Vec<u8>)> {
    let mut out = Vec::new();
    let mut at = 0;
    while at < b.len() {
        assert_eq!(&b[at..at + 4], b"\x1f\x8b\x08\x04", "BGZF block at {at}");
        let size = usize::from(u16::from_le_bytes([b[at + 16], b[at + 17]])) + 1;
        let mut data = Vec::new();
        std::io::Read::read_to_end(&mut flate2::read::GzDecoder::new(&b[at..at + size]), &mut data).expect("inflate");
        out.push((at as u64, data));
        at += size;
    }
    out
}

fn inflated_blocks(b: &[u8]) -> Vec<Vec<u8>> {
    bgzf_blocks(b).into_iter().map(|(_, d)| d).collect()
}

/// The inflated blocks after the header's (which htslib ends with a block of its own).
fn record_blocks(blocks: &[Vec<u8>]) -> &[Vec<u8>] {
    let all = blocks.concat();
    let u32_at = |i: usize| u32::from_le_bytes(all[i..i + 4].try_into().unwrap()) as usize;
    let mut at = 8 + u32_at(4);
    let n_ref = u32_at(at);
    at += 4;
    for _ in 0..n_ref {
        at += 8 + u32_at(at);
    }
    let (mut i, mut len) = (0, 0);
    while len < at {
        len += blocks[i].len();
        i += 1;
    }
    assert_eq!(len, at, "the header ends a block");
    &blocks[i..]
}

fn tmp(name: &str) -> String {
    PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(name).to_str().expect("UTF-8 path").to_string()
}

/// Input, samtools' BAM of it (for the CRAM 3.1 files, of v30.cram: their headers differ in
/// samtools' @PG lines, so only the blocks after the header are compared).
const BAM_CASES: [(&str, &str); 6] = [
    ("v30.cram", "expected.bam"),
    ("v31_normal.cram", "expected.bam"),
    ("v31_small.cram", "expected.bam"),
    ("v31_archive.cram", "expected.bam"),
    ("v30.bam", "v30.bam"),
    ("edge.sam.gz", "expected.edge.bam"),
];

#[test]
fn bam_matches_samtools() {
    let fa = data("ref.fa");
    let fa = fa.to_str().unwrap();
    for (input, expected) in BAM_CASES {
        let want = inflated_blocks(&std::fs::read(data(expected)).expect("expected BAM"));
        assert!(want.last().is_some_and(Vec::is_empty), "{expected}: EOF block");
        let path = data(input);
        let input_path = path.to_str().unwrap();
        for level in [None, Some("-u"), Some("-1")] {
            let mut first: Option<Vec<u8>> = None;
            for j in ["1", "3", "8"] {
                let out = tmp(&format!("bam_{input}_{j}.bam"));
                let mut args = vec!["view", input_path, "-T", fa, "-j", j, "--no-PG", "-o", &out];
                args.extend(level);
                mmst_ok(&args);
                let got = std::fs::read(&out).expect("output");
                let blocks = inflated_blocks(&got);
                if input.starts_with("v31") {
                    assert!(record_blocks(&blocks) == record_blocks(&want), "{input} {level:?} -j {j}: not samtools' blocks");
                    let header = mmst_ok(&["view", input_path, "-H", "--no-PG"]);
                    assert!(mmst_ok(&["view", &out, "-H", "--no-PG"]) == header, "{input}: header");
                } else {
                    assert!(blocks == want, "{input} {level:?} -j {j}: not samtools' blocks");
                }
                if level == Some("-u") {
                    // stored blocks (BFINAL, BTYPE 00), as samtools view -u writes them
                    assert!(bgzf_blocks(&got).iter().all(|(at, d)| d.is_empty() || got[*at as usize + 18] == 1), "{input} -u");
                }
                // the same file for any number of threads
                assert!(*first.get_or_insert_with(|| got.clone()) == got, "{input} {level:?}: -j 1 and -j {j} differ");
                std::fs::remove_file(&out).ok();
            }
        }
    }
}

#[test]
fn bam_from_the_library_matches_samtools() {
    use mmst::bam::write::{Options, convert};
    for (input, expected) in [("edge.sam.gz", "expected.edge.bam"), ("v30.bam", "v30.bam")] {
        let want = inflated_blocks(&std::fs::read(data(expected)).unwrap());
        let out = tmp(&format!("lib_{input}.bam"));
        let n = convert(data(input), &out, None, &Options::default()).expect("convert");
        assert!(inflated_blocks(&std::fs::read(&out).unwrap()) == want, "{input}");
        assert_eq!(n as usize, any_records(&data(input), &Want::all()).1.len());
        std::fs::remove_file(&out).ok();
    }
    let fasta = Fasta::open(data("ref.fa")).unwrap();
    let out = tmp("lib_v30.cram.bam");
    convert(data("v30.cram"), &out, Some(&fasta), &Options { level: 1, threads: 2, offsets: false }).expect("convert");
    assert!(inflated_blocks(&std::fs::read(&out).unwrap()) == inflated_blocks(&std::fs::read(data("expected.bam")).unwrap()));
    std::fs::remove_file(&out).ok();
}

/// The writer's placements (the hook for a BAI/CSI builder) say where each record is.
#[test]
fn bam_writer_places_every_record() {
    use mmst::bam::write::{Options, Writer};
    for input in ["v30.bam", "edge.sam.gz"] {
        let (h, recs) = any_records(&data(input), &Want::all());
        for threads in [1, 4] {
            let o = Options { threads, offsets: true, ..Default::default() };
            let mut w = Writer::new(Vec::new(), &h, &o).expect("writer");
            let mut placed = Vec::new();
            for r in &recs {
                w.write_record(r).expect("write");
                w.drain_placed(&mut placed);
            }
            w.finish().expect("finish");
            w.drain_placed(&mut placed);
            let bytes = w.into_inner().expect("the output");
            assert_eq!(placed.len(), recs.len(), "{input}");
            let blocks = bgzf_blocks(&bytes);
            let inflated: Vec<u8> = blocks.iter().flat_map(|(_, d)| d.iter().copied()).collect();
            // virtual offset -> offset in the inflated stream
            let at = |v: u64| {
                let i = blocks.iter().position(|(a, _)| *a == v >> 16).expect("a block's address");
                blocks[..i].iter().map(|(_, d)| d.len()).sum::<usize>() + (v & 0xffff) as usize
            };
            for (k, (p, r)) in placed.iter().zip(&recs).enumerate() {
                let (s, e) = (at(p.start), at(p.stop));
                let rec = &inflated[s..e];
                assert_eq!(u32::from_le_bytes(rec[..4].try_into().unwrap()) as usize + 4, rec.len(), "{input} record {k}");
                assert_eq!(i32::from_le_bytes(rec[4..8].try_into().unwrap()), r.ref_id);
                assert_eq!(i64::from(i32::from_le_bytes(rec[8..12].try_into().unwrap())), r.pos - 1);
                assert_eq!((p.ref_id, p.beg, p.mapped), (r.ref_id, r.pos - 1, r.flag & 4 == 0), "{input} record {k}");
                assert!(p.end > p.beg, "{input} record {k}: end");
                if let Some(next) = placed.get(k + 1) {
                    // the next record starts where this one stops, or at the start of a new block
                    assert!(next.start == p.stop || (next.start & 0xffff == 0 && at(next.start) == e), "{input} record {k}");
                }
            }
        }
    }
}

#[test]
fn bam_filters_limits_regions_and_header_only_as_sam() {
    let fa = data("ref.fa");
    let fa = fa.to_str().unwrap();
    let out = tmp("filters.bam");
    for input in ["v30.cram", "v30.bam", "edge.sam.gz"] {
        let p = data(input);
        let p = p.to_str().unwrap();
        let mut cases: Vec<Vec<&str>> = vec![
            vec![],
            vec!["-q", "30"],
            vec!["-F", "0x10"],
            vec!["-f", "0x40", "-F", "0x900"],
            vec!["-f", "4"],
            vec!["-n", "0"],
            vec!["-n", "10"],
            vec!["-n", "100", "-q", "1"],
            vec!["-H"],
        ];
        if input == "v30.cram" {
            cases.extend([vec!["chrA:2000-2600"], vec!["chrB", "chrA:1-100", "-n", "5"], vec!["*"]]);
        }
        for args in cases {
            let sam = mmst_ok(&[&["view", p, "-T", fa, "-h", "--no-PG"][..], &args].concat());
            mmst_ok(&[&["view", p, "-T", fa, "--no-PG", "-o", &out][..], &args].concat());
            let back = mmst_ok(&["view", &out, "-h", "--no-PG"]);
            assert!(sam == back, "{input} {args:?}: the BAM reads back as other records");
        }
    }
    std::fs::remove_file(&out).ok();
}

/// samtools view's choice of format: -O, then -b or -C (the last), then the -o file's
/// extension (any case), else SAM, but BAM with -u or -1 or to standard output.
#[test]
fn view_output_format_rules() {
    let (p, fa) = (data("v30.bam"), data("ref.fa"));
    let (p, fa) = (p.to_str().unwrap(), fa.to_str().unwrap());
    let kind = |b: &[u8]| -> &str {
        if b.starts_with(b"CRAM") {
            "cram"
        } else if b.starts_with(b"\x1f\x8b") {
            if inflated_blocks(b).concat().starts_with(b"BAM\x01") { "bam" } else { "gzip" }
        } else if b.first().is_some_and(u8::is_ascii_alphanumeric) || b.starts_with(b"@") {
            "sam"
        } else {
            "?"
        }
    };
    let file = |name: &str, args: &[&str]| {
        let out = tmp(name);
        mmst_ok(&[&["view", p, "-T", fa, "-o", &out, "--no-PG"][..], args].concat());
        let b = std::fs::read(&out).unwrap();
        std::fs::remove_file(&out).ok();
        b
    };
    let sam = mmst_ok(&["view", p]);
    for (name, args, want) in [
        ("f.bam", &[][..], "bam"),
        ("f.BAM", &[], "bam"),
        ("f.cram", &[], "cram"),
        ("f.sam", &[], "sam"),
        ("f.out", &[], "sam"),
        ("f.out", &["-u"], "bam"),
        ("f.out", &["-1"], "bam"),
        ("f.out", &["-b"], "bam"),
        ("f.out", &["-b", "-C"], "cram"),
        ("f.cram", &["-C", "-b"], "bam"),
        ("f.sam", &["-O", "BAM"], "bam"),
        ("f.bam", &["--output-fmt", "sam"], "sam"),
        ("f.bam", &["-O", "cram"], "cram"),
    ] {
        let b = file(name, args);
        assert_eq!(kind(&b), want, "-o {name} {args:?}");
        if want == "sam" {
            assert!(b == sam, "-o {name} {args:?}: SAM as on standard output");
        }
    }
    for (args, want) in [(&["-b"][..], "bam"), (&["-u"], "bam"), (&["-1"], "bam"), (&["-O", "bam"], "bam"), (&[], "sam"), (&["-o", "-", "-b"], "bam")] {
        assert_eq!(kind(&mmst_ok(&[&["view", p, "--no-PG"][..], args].concat())), want, "{args:?} to standard output");
    }
    // levels: -1, -l 1 and -O bam,level=1 are the same; -O bam,level=6 is samtools' default
    let default = file("d.bam", &[]);
    assert!(file("l1.bam", &["-1"]) == file("l1b.bam", &["-l", "1"]));
    assert!(file("l1.bam", &["-1"]) == file("l1c.bam", &["-O", "bam,level=1"]));
    assert!(file("l6.bam", &["-O", "bam,level=6"]) == default);
    assert!(file("l7.bam", &["-l", "7"]) == default);
    assert!(file("l0.bam", &["-l", "0"]) == file("u.bam", &["-u"]));
    // with provenance, the BAM header has mmst's @PG line, as SAM and CRAM do
    let out = tmp("prov.bam");
    mmst_ok(&["view", p, "-o", &out]);
    let h = String::from_utf8(mmst_ok(&["view", &out, "-H"])).unwrap();
    assert!(h.contains("\tPN:mmst\t") && h.contains("@CO\tmm {"), "{h}");
    std::fs::remove_file(&out).ok();
    // errors
    for (args, msg) in [
        (&["-o", "x.sam.gz"][..], "gzipped SAM"),
        (&["-o", "x.bam", "--write-index"], "samtools index"),
        (&["-b", "--write-index"], "output file"),
        (&["-O", "fastq"], "sam, bam or cram"),
        (&["-O", "bam,nthreads=2"], "level=N"),
        (&["-o", "x.fq.gz"], "mmst fastq"),
        (&["-o", "x.FASTA", "-u"], "mmst fastq"),
    ] {
        let (ok, _, err) = mmst_run(&[&["view", p][..], args].concat());
        assert!(!ok && err.contains(msg), "{args:?}: {err}");
    }
}
