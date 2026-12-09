//! The provenance record (mm-io): mmst's @PG and `@CO mm` lines in SAM and CRAM headers (into
//! pipes too, as samtools' @PG), the `#mm` line atop tables written to a file (never into a
//! pipe), and the switches that turn it off, which give samtools' output byte for byte.

use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name)
}

fn tmp(name: &str) -> PathBuf {
    Path::new(env!("CARGO_TARGET_TMPDIR")).join(name)
}

/// mmst with `args`, stdout into a pipe, without MM_NO_PROVENANCE from the caller.
fn mmst(args: &[&str]) -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mmst"));
    c.args(args).env_remove("MM_NO_PROVENANCE");
    c
}

fn stdout(mut c: Command) -> String {
    let out = c.output().expect("run mmst");
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    String::from_utf8(out.stdout).expect("UTF-8")
}

/// mmst's stdout redirected to a new, empty file, as `mmst ... > FILE` does; returns the file.
fn to_file(mut c: Command, name: &str) -> String {
    let p = tmp(name);
    let f = std::fs::File::create(&p).expect("create");
    let st = c.stdout(Stdio::from(f)).status().expect("run mmst");
    assert!(st.success());
    std::fs::read_to_string(&p).expect("read")
}

#[test]
fn view_header_gets_pg_after_the_last_pg_and_co_at_the_end() {
    let (cram, fa) = (data("v30.cram"), data("ref.fa"));
    let got = stdout(mmst(&["view", "-h", cram.to_str().unwrap(), "-T", fa.to_str().unwrap()]));
    let want = std::fs::read_to_string(data("expected.sam")).unwrap();
    let lines: Vec<&str> = got.lines().collect();
    let want_lines: Vec<&str> = want.lines().collect();
    let last_pg = want_lines.iter().rposition(|l| l.starts_with("@PG\t")).expect("@PG in the test data");
    let header_end = want_lines.iter().position(|l| !l.starts_with('@')).expect("records");
    // mmst's @PG right after samtools.1, the last @PG, chained to it
    let pg = lines[last_pg + 1];
    let version = env!("CARGO_PKG_VERSION");
    assert!(pg.starts_with(&format!("@PG\tID:mmst\tPN:mmst\tPP:samtools.1\tVN:{version}\tCL:mmst view -h ")), "{pg}");
    // the full record ends the header: the tool, its version and the inputs
    let co = lines[header_end + 1];
    assert!(co.starts_with(&format!("@CO\tmm {{\"tool\":\"mmst\",\"version\":\"{version}\"")), "{co}");
    assert!(co.contains("\"inputs\":[{\"path\":") && co.contains("ref.fa") && co.contains("\"fp\":\"xxh3:"), "{co}");
    // and nothing else changes
    let rest: Vec<&str> = lines.iter().enumerate().filter(|&(i, _)| i != last_pg + 1 && i != header_end + 1).map(|(_, l)| *l).collect();
    assert!(rest == want_lines, "SAM differs beyond the two provenance lines");
}

#[test]
fn off_switches_give_samtools_output() {
    let (cram, fa) = (data("v30.cram"), data("ref.fa"));
    let (cram, fa) = (cram.to_str().unwrap(), fa.to_str().unwrap());
    let want = std::fs::read_to_string(data("expected.sam")).unwrap();
    for off in ["--no-PG", "--no-provenance"] {
        assert!(stdout(mmst(&["view", "-h", cram, "-T", fa, off])) == want, "{off}");
    }
    let mut c = mmst(&["view", "-h", cram, "-T", fa]);
    c.env("MM_NO_PROVENANCE", "1");
    assert!(stdout(c) == want, "MM_NO_PROVENANCE=1");
    // MM_NO_PROVENANCE=0 leaves it on
    let mut c = mmst(&["view", "-H", cram]);
    c.env("MM_NO_PROVENANCE", "0");
    assert!(stdout(c).contains("@PG\tID:mmst\t"));
}

#[test]
fn tables_get_mm_line_in_files_only() {
    let cram = data("v30.cram");
    let cram = cram.to_str().unwrap();
    for (cmd, expected) in [("flagstat", "expected.flagstat"), ("idxstats", "expected.idxstats")] {
        let want = std::fs::read_to_string(data(expected)).unwrap();
        assert_eq!(stdout(mmst(&[cmd, cram])), want, "{cmd} into a pipe");
        let got = to_file(mmst(&[cmd, cram]), &format!("pv_{cmd}.txt"));
        let (first, rest) = got.split_once('\n').expect("lines");
        assert!(first.starts_with("#mm {\"tool\":\"mmst\""), "{cmd}: {first}");
        assert!(mmio::is_record_line(first));
        assert_eq!(rest, want, "{cmd} into a file, after the #mm line");
        let got = to_file(mmst(&[cmd, cram, "--no-provenance"]), &format!("pv_{cmd}_off.txt"));
        assert_eq!(got, want, "{cmd} --no-provenance into a file");
    }
    // depth and blocks too
    for args in [&["depth", cram][..], &["blocks", cram][..]] {
        let piped = stdout(mmst(args));
        let got = to_file(mmst(args), &format!("pv_{}.txt", args[0]));
        let (first, rest) = got.split_once('\n').expect("lines");
        assert!(first.starts_with("#mm {") && rest == piped, "{}", args[0]);
    }
    // fastq has no place for it, in a file or not
    let fa = data("ref.fa");
    let got = to_file(mmst(&["fastq", cram, "-T", fa.to_str().unwrap()]), "pv_fastq.fq");
    assert_eq!(got, std::fs::read_to_string(data("expected.fq")).unwrap());
}

#[test]
fn written_cram_carries_the_record_and_reading_it_chains() {
    let (cram, fa) = (data("v30.cram"), data("ref.fa"));
    let (cram, fa) = (cram.to_str().unwrap(), fa.to_str().unwrap());
    let out = tmp("pv_written.cram");
    let out = out.to_str().unwrap();
    let st = mmst(&["view", cram, "-T", fa, "-o", out]).stderr(Stdio::null()).status().expect("run");
    assert!(st.success());
    // the file's own header has mmst's @PG and @CO; reading it adds mmst.1, chained to mmst
    let h = stdout(mmst(&["view", "-H", out]));
    let pgs: Vec<&str> = h.lines().filter(|l| l.starts_with("@PG\tID:mmst")).collect();
    assert_eq!(pgs.len(), 2, "{h}");
    assert!(pgs[0].starts_with("@PG\tID:mmst\tPN:mmst\tPP:samtools.1\t") && pgs[0].contains(" -o "), "{}", pgs[0]);
    assert!(pgs[1].starts_with("@PG\tID:mmst.1\tPN:mmst\tPP:mmst\t"), "{}", pgs[1]);
    assert_eq!(h.lines().filter(|l| l.starts_with("@CO\tmm ")).count(), 2);
    // records unchanged
    let want = std::fs::read_to_string(data("expected.sam")).unwrap();
    let recs = |s: &str| s.lines().filter(|l| !l.starts_with('@')).map(str::to_string).collect::<Vec<_>>();
    assert!(recs(&stdout(mmst(&["view", out, "-T", fa]))) == recs(&want));
    // and with the record off, the written header is the input's
    let st = mmst(&["view", cram, "-T", fa, "-o", out, "--no-PG"]).stderr(Stdio::null()).status().expect("run");
    assert!(st.success());
    let header: String = want.lines().take_while(|l| l.starts_with('@')).map(|l| format!("{l}\n")).collect();
    assert_eq!(stdout(mmst(&["view", "-H", out, "--no-PG"])), header);
}

/// Where samtools 1.20 puts its @PG (checked with `samtools view -h` on these headers): right
/// after the last @PG, even with other lines after it, or at the end when there is no @PG.
#[test]
fn pg_goes_where_samtools_puts_it() {
    let rec = "q1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tFFFF\n";
    let cases = [
        (
            "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:100\n@PG\tID:bwa\tPN:bwa\n@CO\tfirst comment\n@SQ\tSN:c2\tLN:50\n@RG\tID:r1\n@CO\tlast comment\n",
            ["@HD", "@SQ\tSN:c1", "@PG\tID:bwa", "@PG\tID:mmst\tPN:mmst\tPP:bwa\t", "@CO\tfirst", "@SQ\tSN:c2", "@RG", "@CO\tlast", "@CO\tmm {"].as_slice(),
        ),
        (
            "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:100\n@CO\tcomment\n@RG\tID:r1\n",
            ["@HD", "@SQ", "@CO\tcomment", "@RG", "@PG\tID:mmst\tPN:mmst\tVN:", "@CO\tmm {"].as_slice(),
        ),
    ];
    for (i, (header, want)) in cases.iter().enumerate() {
        let sam = tmp(&format!("pv_place{i}.sam"));
        std::fs::write(&sam, format!("{header}{rec}")).unwrap();
        let got = stdout(mmst(&["view", "-H", sam.to_str().unwrap()]));
        let lines: Vec<&str> = got.lines().collect();
        assert_eq!(lines.len(), want.len(), "case {i}: {got}");
        for (l, w) in lines.iter().zip(want.iter()) {
            assert!(l.starts_with(w), "case {i}: {l:?} should start {w:?}\n{got}");
        }
    }
}
