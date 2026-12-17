//! The run log (mm-io 0.2): the start line, steps and summary on stderr; the levels (-v, -vv,
//! --quiet, MM_LOG; -q stays samtools' MAPQ filter); --log FILE; failures; and stdout the same
//! whatever the log does. Also the BGZF that fastq and index write, now compressed with
//! libdeflate through mmio::bgzf: it decompresses to samtools' text, for any thread count.

use std::io::{BufRead, Read};
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

fn data(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name).to_str().expect("UTF-8 path").to_string()
}

fn tmp(name: &str) -> PathBuf {
    Path::new(env!("CARGO_TARGET_TMPDIR")).join(name)
}

/// mmst with `args`, with no log or provenance settings from the caller's environment.
fn mmst(args: &[&str]) -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mmst"));
    c.args(args);
    for v in ["MM_LOG", "MM_PROGRESS", "MM_PROGRESS_EVERY", "MM_NO_PROVENANCE"] {
        c.env_remove(v);
    }
    c
}

fn run(mut c: Command) -> (Output, String) {
    let o = c.output().expect("run mmst");
    let err = String::from_utf8_lossy(&o.stderr).into_owned();
    (o, err)
}

fn gunzip(gz: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    flate2::read::MultiGzDecoder::new(gz).read_to_end(&mut out).expect("gzip");
    out
}

#[test]
fn default_log_is_a_start_line_and_a_summary_and_stdout_is_unchanged() {
    let bam = data("v30.bam");
    let (o, err) = run(mmst(&["flagstat", &bam]));
    assert!(o.status.success(), "{err}");
    let lines: Vec<&str> = err.lines().collect();
    assert_eq!(lines.len(), 2, "{err}");
    let start = format!("mmst {} flagstat · started ", env!("CARGO_PKG_VERSION"));
    assert!(lines[0].starts_with(&start), "{err}");
    assert!(lines[0].contains(" UTC · ") && lines[0].ends_with(&format!("{bam} (61.6 kB)")), "{err}");
    assert!(lines[1].starts_with("mmst done in ") && lines[1].contains(" · peak memory "), "{err}");
    // stdout is samtools' flagstat, at every level
    let want = std::fs::read(data("expected.flagstat")).unwrap();
    assert_eq!(o.stdout, want);
    for args in [&["--quiet"][..], &["-v"], &["-vv"]] {
        let (o, _) = run(mmst(&[&["flagstat", bam.as_str()][..], args].concat()));
        assert_eq!(o.stdout, want, "{args:?}");
    }
}

#[test]
fn levels_from_flags_and_mm_log_the_flag_winning() {
    let bam = data("v30.bam");
    let stderr = |args: &[&str], env: Option<&str>| {
        let mut c = mmst(&[&["idxstats", bam.as_str()][..], args].concat());
        if let Some(v) = env {
            c.env("MM_LOG", v);
        }
        let (o, err) = run(c);
        assert!(o.status.success(), "{err}");
        err
    };
    let quiet = stderr(&["--quiet"], None);
    assert_eq!(quiet, "");
    assert_eq!(stderr(&[], Some("quiet")), "");
    // -v: details (the reading summary); -vv: debug lines too
    let verbose = stderr(&["-v"], None);
    assert!(verbose.contains("] reading done: 61.6 kB in ") && !verbose.contains("] log: stderr "), "{verbose}");
    assert!(stderr(&["--verbose"], None).contains("] reading done: "));
    assert!(stderr(&["-vv"], None).contains("] log: stderr is a file or pipe at level debug"));
    assert!(stderr(&[], Some("verbose")).contains("] reading done: "));
    // a flag wins over MM_LOG
    assert!(stderr(&["-v"], Some("quiet")).contains("] reading done: "));
    assert_eq!(stderr(&["--quiet"], Some("debug")), "");
    // an unknown MM_LOG is a warning, at the normal level
    let odd = stderr(&[], Some("loud"));
    assert!(odd.contains("warning") && odd.contains("MM_LOG") && odd.contains("mmst done in "), "{odd}");
}

#[test]
fn minus_q_stays_samtools_mapq_filter() {
    let (cram, fa) = (data("v30.cram"), data("ref.fa"));
    let (all, _) = run(mmst(&["view", &cram, "-T", &fa]));
    let (high, err) = run(mmst(&["view", &cram, "-T", &fa, "-q", "30"]));
    assert!(high.status.success(), "{err}");
    let mapq_30 = String::from_utf8(all.stdout)
        .unwrap()
        .lines()
        .filter(|l| l.split('\t').nth(4).unwrap().parse::<u8>().unwrap() >= 30)
        .count();
    assert!(mapq_30 > 0);
    assert_eq!(String::from_utf8(high.stdout).unwrap().lines().count(), mapq_30);
    // and not quiet
    assert!(err.contains("mmst done in "), "{err}");
}

#[test]
fn a_failure_prints_the_summary_and_the_error_naming_the_file_at_every_level() {
    let missing = tmp("no-such-file.bam");
    let missing = missing.to_str().unwrap();
    for args in [&[][..], &["--quiet"]] {
        let (o, err) = run(mmst(&[&["flagstat", missing][..], args].concat()));
        assert_eq!(o.status.code(), Some(1), "{err}");
        let lines: Vec<&str> = err.lines().collect();
        let n = lines.len();
        assert!(lines[n - 2].starts_with("mmst failed after "), "{err}");
        assert!(lines[n - 1].starts_with(&format!("mmst: error: {missing}: ")), "{err}");
        if !args.is_empty() {
            assert_eq!(n, 2, "{err}");
        }
    }
    // a usage error is found before the run starts: only the message
    let (o, err) = run(mmst(&["flagstat", &data("v30.bam"), "--frobnicate"]));
    assert_eq!(o.status.code(), Some(1));
    assert_eq!(err, "mmst: flagstat: unknown option --frobnicate (mmst flagstat --help lists them)\n");
    // an error found once the header is read (regions of a BAM file without an index): after
    // the summary
    let (o, err) = run(mmst(&["view", &data("v30.bam"), "chrA", "--quiet"]));
    assert_eq!(o.status.code(), Some(1));
    assert!(err.trim_end().ends_with(&format!("(make one with 'mmst index {}')", data("v30.bam"))), "{err}");
    // an unknown region is a warning, as in samtools, for CRAM as for BAM (RG-01; up to 0.3.0 an
    // error for CRAM)
    let (o, err) = run(mmst(&["view", &data("v30.cram"), "chrZ", "-T", &data("ref.fa"), "--quiet"]));
    assert_eq!(o.status.code(), Some(0));
    assert_eq!(err, "mmst: warning: region \"chrZ\" specifies an invalid region or unknown reference; continuing\n");
}

#[test]
fn log_file_has_the_record_then_every_line_with_times() {
    let bam = data("v30.bam");
    let log = tmp("idxstats.log");
    let log_s = log.to_str().unwrap();
    let st = mmst(&["idxstats", &bam, "--log", log_s, "--quiet"]).stdout(Stdio::null()).status().unwrap();
    assert!(st.success());
    let text = std::fs::read_to_string(&log).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    assert!(lines[0].starts_with("#mm {\"tool\":\"mmst\"") && lines[0].contains("\"idxstats\""), "{text}");
    // "2026-12-14 00:22:27 [0:00:00] mmst 0.2.5 idxstats · started …", at the debug level
    let stamp = |l: &str| l.len() > 30 && l.as_bytes()[4] == b'-' && l.as_bytes()[10] == b' ' && l[19..].starts_with(" [");
    assert!(lines[1..].iter().all(|l| stamp(l)), "{text}");
    assert!(lines[1].contains("] mmst ") && lines[1].contains(" idxstats · started "), "{text}");
    assert!(text.contains("] log: stderr ") && text.contains("] reading done: "), "{text}");
    assert!(lines.last().unwrap().contains("] mmst done in "), "{text}");
    // no record with --no-provenance or MM_NO_PROVENANCE; fastq, whose output has none, makes its own
    let first_line = |c: &mut Command| {
        assert!(c.stdout(Stdio::null()).stderr(Stdio::null()).status().unwrap().success());
        std::fs::read_to_string(&log).unwrap().lines().next().unwrap().to_string()
    };
    assert!(!first_line(&mut mmst(&["idxstats", &bam, "--log", log_s, "--no-provenance"])).starts_with("#mm"));
    assert!(!first_line(mmst(&["idxstats", &bam, "--log", log_s]).env("MM_NO_PROVENANCE", "1")).starts_with("#mm"));
    let fq = first_line(&mut mmst(&["fastq", &bam, "--log", log_s]));
    assert!(fq.starts_with("#mm {\"tool\":\"mmst\"") && fq.contains("\"fastq\""), "{fq}");
    assert!(!first_line(&mut mmst(&["fastq", &bam, "--log", log_s, "--no-provenance"])).starts_with("#mm"));
}

#[test]
fn closed_stdout_is_not_an_error() {
    // 130 kB of SAM, more than a pipe holds: mmst meets the closed pipe
    let mut child = mmst(&["view", &data("v30.cram"), "-T", &data("ref.fa")])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut first = String::new();
    std::io::BufReader::new(child.stdout.take().unwrap()).read_line(&mut first).unwrap();
    assert!(first.starts_with("r00001\t"));
    let o = child.wait_with_output().unwrap();
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(o.status.success(), "{err}");
    assert!(err.lines().last().unwrap().starts_with("mmst done in "), "{err}");
}

#[test]
fn fastq_gz_is_bgzf_of_samtools_fastq_the_same_for_any_thread_count() {
    let want = std::fs::read(data("expected.fq")).unwrap();
    let write = |name: &str, args: &[&str]| {
        let p = tmp(name);
        let o = mmst(&[&["fastq", &data("v30.bam"), "-o", p.to_str().unwrap(), "--quiet"][..], args].concat()).output().unwrap();
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        std::fs::read(p).unwrap()
    };
    let gz = write("t1.fq.gz", &["-j", "1"]);
    assert_eq!(gunzip(&gz), want);
    // BGZF blocks (the BC extra field), ended by the EOF block
    assert_eq!(&gz[..4], &[0x1f, 0x8b, 8, 4]);
    assert_eq!(&gz[12..14], b"BC");
    assert_eq!(&gz[gz.len() - 28..], mmst::bgzf::EOF);
    assert_eq!(write("t4.fq.gz", &["-j", "4"]), gz);
    // libdeflate's levels: 0 stores, 12 is the most
    for level in ["0", "1", "12"] {
        assert_eq!(gunzip(&write(&format!("l{level}.fq.gz"), &["-l", level])), want, "level {level}");
    }
}

#[test]
fn crai_written_by_index_holds_samtools_lines() {
    let out = tmp("v30.crai");
    let o = mmst(&["index", &data("v30.cram"), "-o", out.to_str().unwrap()]).output().unwrap();
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(o.status.success(), "{err}");
    assert!(err.contains(&format!("] wrote 3 index lines to {}", out.display())), "{err}");
    let ours = std::fs::read(&out).unwrap();
    let theirs = std::fs::read(data("v30.cram.crai")).unwrap();
    assert_eq!(gunzip(&ours), gunzip(&theirs));
    assert_eq!(&ours[ours.len() - 28..], mmst::bgzf::EOF);
}

/// RL-01 (mm-io 0.2.1's note, 2026-12-14): `--log FILE` naming an input truncated it before it
/// was read: in 0.2.5, `flagstat x.bam --log x.bam` left x.bam holding the log. mm-io 0.2.1's
/// `init` refuses a log file that is an input (the file, or the reference given to -T), by its
/// path, a symlink or a hard link, and the input is left as it was.
#[test]
fn rl01_a_log_file_that_is_an_input_is_refused_and_the_input_kept() {
    let dir = tmp("rl01");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let bam = dir.join("x.bam");
    let fa = dir.join("ref.fa");
    std::fs::copy(data("v30.bam"), &bam).unwrap();
    std::fs::copy(data("ref.fa"), &fa).unwrap();
    std::fs::copy(data("ref.fa.fai"), dir.join("ref.fa.fai")).unwrap();
    std::os::unix::fs::symlink(&bam, dir.join("sym.bam")).unwrap();
    std::fs::hard_link(&bam, dir.join("hard.bam")).unwrap();
    let (b, f) = (bam.to_str().unwrap(), fa.to_str().unwrap());
    let (bam_bytes, fa_bytes) = (std::fs::read(&bam).unwrap(), std::fs::read(&fa).unwrap());
    let sym = dir.join("sym.bam");
    let hard = dir.join("hard.bam");
    for (args, log) in [
        (vec!["flagstat", b], b),
        (vec!["flagstat", b], sym.to_str().unwrap()),
        (vec!["flagstat", b], hard.to_str().unwrap()),
        (vec!["view", b, "-T", f], f),
        (vec!["flagstat", b, "--no-provenance"], b),
    ] {
        let (o, err) = run(mmst(&[&args[..], &["--log", log]].concat()));
        assert!(!o.status.success(), "{args:?} --log {log}: not refused\n{err}");
        assert!(o.stdout.is_empty(), "{args:?} --log {log}: wrote output");
        assert!(err.contains("is also an input") && err.contains("not overwriting it"), "{args:?} --log {log}: {err}");
        assert_eq!(std::fs::read(&bam).unwrap(), bam_bytes, "{args:?} --log {log}: x.bam changed");
        assert_eq!(std::fs::read(&fa).unwrap(), fa_bytes, "{args:?} --log {log}: ref.fa changed");
    }
    // a log file beside the input is still written
    let log = dir.join("run.log");
    let (o, err) = run(mmst(&["flagstat", b, "--log", log.to_str().unwrap()]));
    assert!(o.status.success(), "{err}");
    assert!(std::fs::read_to_string(&log).unwrap().contains("mmst done in"));
}
