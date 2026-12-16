//! BAM indexes (.bai, .csi), BAM region queries and tabix, against files samtools and tabix
//! 1.20 made (tests/data/index, written by dev/index/fixtures.sh). The comparisons on more and
//! larger inputs are dev/index/compare.sh and tabix_compare.sh, which need samtools.

use std::path::{Path, PathBuf};
use std::process::Command;

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/index").join(name)
}

/// A folder of its own for a test's outputs.
fn tmp_dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).expect("test folder");
    d
}

/// Copies fixtures into `dir` (indexes are looked for beside the data).
fn copy_in(dir: &Path, names: &[&str]) {
    for n in names {
        std::fs::copy(data(n), dir.join(n)).expect("copy fixture");
    }
}

fn mmst(args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_mmst"))
        .args(args)
        .env("MM_NO_PROVENANCE", "1")
        .env("MM_LOG", "quiet")
        .output()
        .expect("run mmst")
}

fn inflate(path: &Path) -> Vec<u8> {
    use std::io::Read;
    let mut v = Vec::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(path).expect("open")).read_to_end(&mut v).expect("inflate");
    v
}

fn lines(name: &str) -> Vec<String> {
    std::fs::read_to_string(data(name)).expect("read").lines().map(String::from).collect()
}

fn s(p: &Path) -> &str {
    p.to_str().expect("utf-8 path")
}

#[test]
fn bai_is_samtools_byte_for_byte() {
    let d = tmp_dir("bai");
    for bam in ["edge.bam", "edge.records.bam"] {
        copy_in(&d, &[bam]);
        let out = d.join(format!("{bam}.bai"));
        let r = mmst(&["index", s(&d.join(bam))]);
        assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
        assert_eq!(std::fs::read(&out).unwrap(), std::fs::read(data(&format!("{bam}.bai"))).unwrap(), "{bam}");
    }
}

#[test]
fn csi_is_samtools_inflated() {
    let d = tmp_dir("csi");
    copy_in(&d, &["edge.bam", "long.bam"]);
    for (bam, args, expected) in [
        ("edge.bam", vec!["-c"], "edge.bam.csi"),
        ("edge.bam", vec!["-m", "12"], "edge.m12.csi"),
        ("long.bam", vec!["-c"], "long.bam.csi"),
    ] {
        let out = d.join("out.csi");
        let input = d.join(bam);
        let mut a = vec!["index", s(&input)];
        a.extend(args.iter().copied());
        a.extend(["-o", s(&out)]);
        let r = mmst(&a);
        assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
        assert_eq!(inflate(&out), inflate(&data(expected)), "{bam} {args:?}");
    }
}

#[test]
fn library_index_reads_back_and_rewrites_the_same() {
    for name in ["edge.bam.bai", "edge.bam.csi", "calls.vcf.gz.tbi"] {
        let idx = mmst::hts_index::Index::read(data(name)).expect("read index");
        let want = if name.ends_with(".bai") { std::fs::read(data(name)).unwrap() } else { inflate(&data(name)) };
        assert_eq!(idx.to_bytes(), want, "{name}");
    }
}

#[test]
fn bai_refuses_positions_past_512_mb() {
    let d = tmp_dir("long");
    copy_in(&d, &["long.bam"]);
    let r = mmst(&["index", s(&d.join("long.bam"))]);
    assert!(!r.status.success());
    let e = String::from_utf8_lossy(&r.stderr);
    assert!(e.contains("cannot be stored in a bai index. Try using a csi index"), "{e}");
}

#[test]
fn unsorted_bam_is_refused_as_samtools() {
    let d = tmp_dir("unsorted");
    copy_in(&d, &["unsorted.bam"]);
    let r = mmst(&["index", s(&d.join("unsorted.bam"))]);
    assert_eq!(r.status.code(), Some(1));
    let e = String::from_utf8_lossy(&r.stderr);
    assert!(e.contains("Unsorted positions on sequence #1: 2000 followed by 1000"), "{e}");
    assert!(e.contains("Read 'b' with ref_name='r1', ref_length=100000, flags=0, pos=1000 cannot be indexed"), "{e}");
    assert!(!d.join("unsorted.bam.bai").exists());
}

/// `view` with the regions of edge.regions, all in one call, as samtools printed them (a
/// record in two regions twice; invalid regions skipped), with the .bai, the .csi or both.
#[test]
fn bam_regions_are_samtools_view() {
    let regs = lines("edge.regions");
    let want = std::fs::read(data("edge.regions.sam")).unwrap();
    for (bam, idx) in [("edge.bam", "edge.bam.bai"), ("edge.bam", "edge.bam.csi"), ("edge.records.bam", "edge.records.bam.bai")] {
        let d = tmp_dir(&format!("regions-{idx}"));
        copy_in(&d, &[bam, idx]);
        let input = d.join(bam);
        let mut a = vec!["view", s(&input)];
        a.extend(regs.iter().map(String::as_str));
        let r = mmst(&a);
        assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
        assert!(r.stdout == want, "{bam} with {idx}: output differs from samtools'");
    }
}

#[test]
fn bam_region_count_and_filters_are_samtools_view() {
    let d = tmp_dir("count");
    copy_in(&d, &["edge.bam", "edge.bam.bai"]);
    let regs = lines("edge.regions");
    let input = d.join("edge.bam");
    let mut a = vec!["view", s(&input), "-c", "-F", "4", "-q", "1"];
    a.extend(regs.iter().map(String::as_str));
    let r = mmst(&a);
    assert!(r.status.success());
    assert_eq!(String::from_utf8_lossy(&r.stdout), std::fs::read_to_string(data("edge.count")).unwrap());
}

#[test]
fn bam_regions_need_an_index() {
    let d = tmp_dir("noindex");
    copy_in(&d, &["edge.bam"]);
    let r = mmst(&["view", s(&d.join("edge.bam")), "c1"]);
    assert_eq!(r.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&r.stderr).contains("regions need an index"));
}

#[test]
fn tabix_index_is_tabix_inflated() {
    let d = tmp_dir("tabix");
    copy_in(&d, &["calls.vcf.gz", "peaks.bed.gz"]);
    let r = mmst(&["tabix", s(&d.join("calls.vcf.gz"))]);
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    assert_eq!(inflate(&d.join("calls.vcf.gz.tbi")), inflate(&data("calls.vcf.gz.tbi")));
    let r = mmst(&["tabix", "-C", s(&d.join("peaks.bed.gz"))]);
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    assert_eq!(inflate(&d.join("peaks.bed.gz.csi")), inflate(&data("peaks.bed.gz.csi")));
    // an index newer than the file is kept unless -f
    let r = mmst(&["tabix", s(&d.join("calls.vcf.gz"))]);
    assert_eq!(r.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&r.stderr).contains("the index file exists. Please use '-f' to overwrite."));
    assert!(mmst(&["tabix", "-f", s(&d.join("calls.vcf.gz"))]).status.success());
}

#[test]
fn tabix_queries_are_tabix() {
    for (gz, idx, regions, out) in [
        ("calls.vcf.gz", "calls.vcf.gz.tbi", "calls.regions", "calls.regions.out"),
        ("peaks.bed.gz", "peaks.bed.gz.csi", "peaks.regions", "peaks.regions.out"),
    ] {
        let d = tmp_dir(&format!("tq-{gz}"));
        copy_in(&d, &[gz, idx]);
        let regs = lines(regions);
        let input = d.join(gz);
        let mut a = vec!["tabix", s(&input), "-h"];
        a.extend(regs.iter().map(String::as_str));
        let r = mmst(&a);
        assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
        assert!(r.stdout == std::fs::read(data(out)).unwrap(), "{gz}: output differs from tabix'");
    }
}

#[test]
fn tabix_refuses_plain_gzip() {
    let d = tmp_dir("plain");
    let p = d.join("x.bed.gz");
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    std::io::Write::write_all(&mut gz, b"c1\t1\t5\n").unwrap();
    std::fs::write(&p, gz.finish().unwrap()).unwrap();
    let r = mmst(&["tabix", s(&p)]);
    assert_eq!(r.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&r.stderr).contains("is not BGZF"));
}
