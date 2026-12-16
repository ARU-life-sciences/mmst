//! Regression tests, one per bug, named after the finding. HS-nn came from the samtools/hts-specs
//! test files (dev/hts-specs/README.md); each builds its input here, so no data files are needed.

use mmst::block::RawBlock;

/// HS-01: htsjdk writes rANS blocks of 0 bytes for empty data series; mmst failed with
/// "unexpected end of data" (hts-specs 1301_slice_aux.cram). htslib treats any block with a
/// raw size of 0 as empty.
#[test]
fn hs01_empty_block_with_a_codec_is_empty() {
    for method in [1, 2, 4, 5, 6, 7, 8] {
        let b = RawBlock { method, content_type: 4, content_id: 3, raw_size: 0, data: &[] };
        assert_eq!(b.decode().expect("empty block"), Vec::<u8>::new(), "method {method}");
    }
}

/// Writes `text` to a file of its own in the test temp folder.
fn tmp_file(name: &str, text: &[u8]) -> std::path::PathBuf {
    let p = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    std::fs::write(&p, text).expect("write test input");
    p
}

/// Every record of a SAM/BAM/CRAM file, or the first error.
fn read_all(path: &std::path::Path, want: &mmst::Want) -> mmst::Result<(mmst::SamHeader, Vec<mmst::Record>)> {
    use mmst::Source;
    let mut r = mmst::open(path)?;
    let h = r.header().clone();
    let recs = r.records(want).collect::<mmst::Result<Vec<_>>>()?;
    Ok((h, recs))
}

fn sam_text(h: &mmst::SamHeader, recs: &[mmst::Record]) -> String {
    let mut out = Vec::new();
    for r in recs {
        mmst::sam::format_record(&mut out, r, h);
    }
    // lossy, so a failure shows the records (the bytes that are not UTF-8 replaced)
    String::from_utf8_lossy(&out).into_owned()
}

/// SAM records that htslib changes as it reads them (see HS-02..04), and what samtools 1.20
/// `view` prints for them.
const RULES_SAM: &str = "@SQ\tSN:chr1\tLN:1000
r1\t0\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII
r2\t16\tchr1\t51\t0\t*\t*\t0\t0\tACGT\tIIII
r3\t0\tchr1\t0\t0\t4M\t*\t0\t0\tACGT\tIIII
r4\t99\tchr1\t51\t1\t4M\t=\t0\t200\tACGT\tIIII
r5\t4\t*\t0\t0\t*\t*\t0\t0\tU.0123acgtn\tIIIIIIIIIII
*\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII
@x\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII
";
const RULES_SAMTOOLS_VIEW: &str = "r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII
r2\t20\tchr1\t51\t0\t*\t*\t0\t0\tACGT\tIIII
r3\t4\t*\t0\t0\t4M\t*\t0\t0\tACGT\tIIII
r4\t99\tchr1\t51\t1\t4M\t*\t0\t200\tACGT\tIIII
r5\t4\t*\t0\t0\t*\t*\t0\t0\tNNACGTACGTN\tIIIIIIIIIII
*\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII
@x\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII
";

/// HS-02: htslib reads a mapped read with RNAME `*`, POS 0 or CIGAR `*` as unmapped, and a
/// mate at PNEXT 0 as having no reference; mmst kept them as written, so view, flagstat and
/// fastq differed from samtools, and writing CRAM failed (hts-specs SAMtags, cigar.pass2,
/// flag.warn, pnext.warn). HS-03: bases go through htslib's table, `U` and `.` to N and
/// `0123` to ACGT (seq.warn, seq.fail2). HS-04: after the header every line is a record, one
/// starting with `@` too; mmst dropped it (qname.fail2). HS-05: QNAME `*` is kept, so fastq
/// prints `@*` (qname.pass).
#[test]
fn hs02_to_hs05_sam_records_read_as_htslib_reads_them() {
    let p = tmp_file("hs02.sam", RULES_SAM.as_bytes());
    let (h, recs) = read_all(&p, &mmst::Want::all()).expect("read");
    assert_eq!(sam_text(&h, &recs), RULES_SAMTOOLS_VIEW);
    let mut fq = Vec::new();
    for r in &recs {
        mmst::stats::format_fastq(&mut fq, r, true);
    }
    let names: Vec<&str> = std::str::from_utf8(&fq).unwrap().lines().step_by(4).collect();
    assert_eq!(names, ["@r1", "@r2", "@r3", "@r4/1", "@r5", "@*", "@@x"]);
}

/// HS-03: the whole base table against htslib 1.20's `seq_nt16_table` (hts.c), copied here.
#[test]
fn hs03_base_table_is_htslibs() {
    const HTSLIB: [u8; 128] = [
        15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, //
        15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, //
        15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, //
        1, 2, 4, 8, 15, 15, 15, 15, 15, 15, 15, 15, 15, 0, 15, 15, //
        15, 1, 14, 2, 13, 15, 15, 4, 11, 15, 15, 12, 15, 3, 15, 15, //
        15, 15, 5, 6, 8, 15, 7, 9, 15, 10, 15, 15, 15, 15, 15, 15, //
        15, 1, 14, 2, 13, 15, 15, 4, 11, 15, 15, 12, 15, 3, 15, 15, //
        15, 15, 5, 6, 8, 15, 7, 9, 15, 10, 15, 15, 15, 15, 15, 15, //
    ];
    for b in 0..=255u8 {
        let want = if b < 128 { HTSLIB[b as usize] } else { 15 };
        assert_eq!(mmst::sam::nt16_code(b), want, "byte {b} ({:?})", b as char);
    }
}

/// HS-06: SAM that samtools rejects and mmst passed on (hts-specs sam/failed): each line must
/// be an error, and the message must not call SAM "CRAM".
#[test]
fn hs06_bad_sam_records_are_errors() {
    let long = "q".repeat(255);
    let cases = [
        ("SEQ and QUAL of different lengths", "r\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIII"),
        ("QUAL without SEQ", "r\t4\t*\t0\t0\t*\t*\t0\t0\t*\tIII"),
        ("CIGAR and SEQ of different lengths", "r\t0\tchr1\t1\t0\t5M\t*\t0\t0\tACGT\tIIII"),
        ("CIGAR with trailing digits", "r\t0\tchr1\t1\t0\t4M2\t*\t0\t0\tACGT\tIIII"),
        ("empty CIGAR", "r\t0\tchr1\t1\t0\t\t*\t0\t0\tACGT\tIIII"),
        ("QNAME over 254 characters", &format!("{long}\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII")),
        ("negative POS", "r\t0\tchr1\t-1\t0\t2M\t*\t0\t0\tAC\tII"),
        ("negative PNEXT", "r\t0\tchr1\t1\t0\t2M\t=\t-1\t0\tAC\tII"),
        ("QUAL character below '!'", "r\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tI "),
        ("odd hex digits", "r\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII\tXH:H:ABC"),
        ("integer over uint32", "r\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII\tXI:i:4294967296"),
        ("integer under int32", "r\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII\tXI:i:-2147483649"),
    ];
    for (what, line) in cases {
        let p = tmp_file("hs06.sam", format!("@SQ\tSN:chr1\tLN:1000\n{line}\n").as_bytes());
        match read_all(&p, &mmst::Want::all()) {
            Ok(_) => panic!("{what}: accepted"),
            Err(e) => assert!(!e.to_string().contains("CRAM"), "{what}: {e}"),
        }
    }
    // an empty line among the records (hts-specs rnext.fail3), but a missing final newline is fine
    let p = tmp_file("hs06b.sam", b"r\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII\n\n");
    assert!(read_all(&p, &mmst::Want::all()).is_err(), "empty line accepted");
    let p = tmp_file("hs06c.sam", b"r\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII");
    assert_eq!(read_all(&p, &mmst::Want::all()).expect("no final newline").1.len(), 1);
    // the edges that are fine: int32 minimum, uint32 maximum, QUAL up to 160 as htslib allows
    let p = tmp_file("hs06d.sam", b"r\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tI\xa0\tXA:i:-2147483648\tXB:i:4294967295\n");
    read_all(&p, &mmst::Want::all()).expect("edge values");
}

/// HS-07: samtools fastq keeps, of neighbouring records with the same name, one per read part
/// (read 1, read 2, other): the first with base qualities, else the first; and writes read 1,
/// read 2, then the other, whatever the file order. mmst wrote every record in file order
/// (hts-specs level-*.bam/.cram, pos.warn1, aux.pass-*). The input is written as CRAM with
/// three records per container, so groups run across containers; the expected text is
/// samtools 1.20's `fastq` of the same records.
#[test]
fn hs07_fastq_keeps_samtools_choice_of_neighbouring_records() {
    let sam = "a\t141\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII
a\t77\t*\t0\t0\t*\t*\t0\t0\tTTTT\tIIII
b\t77\t*\t0\t0\t*\t*\t0\t0\tCCCC\t*
b\t77\t*\t0\t0\t*\t*\t0\t0\tGGGG\tJJJJ
b\t141\t*\t0\t0\t*\t*\t0\t0\tAAAA\tIIII
c\t4\t*\t0\t0\t*\t*\t0\t0\tACAC\tIIII
c\t77\t*\t0\t0\t*\t*\t0\t0\tGTGT\tIIII
d\t77\t*\t0\t0\t*\t*\t0\t0\tAAAA\tIIII
d\t77\t*\t0\t0\t*\t*\t0\t0\tCCCC\tKKKK
e\t4\t*\t0\t0\t*\t*\t0\t0\tTGCA\tIIII
";
    let samtools = "@a/1\nTTTT\n+\nIIII\n@a/2\nACGT\n+\nIIII\n@b/1\nGGGG\n+\nJJJJ\n@b/2\nAAAA\n+\nIIII\n\
                    @c/1\nGTGT\n+\nIIII\n@c\nACAC\n+\nIIII\n@d/1\nAAAA\n+\nIIII\n@e\nTGCA\n+\nIIII\n";
    let sam_path = tmp_file("hs07.sam", sam.as_bytes());
    let (h, recs) = read_all(&sam_path, &mmst::Want::all()).expect("read");
    let cram_path = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("hs07.cram");
    let o = mmst::write::Options::default();
    let mut w = mmst::write::Writer::with_options(std::fs::File::create(&cram_path).unwrap(), &h, &o).unwrap();
    for c in recs.chunks(3) {
        w.write(mmst::write::encode(c, &h, None, &o).expect("encode")).expect("write");
    }
    w.finish().expect("finish");
    for input in [&sam_path, &cram_path] {
        for j in ["1", "4"] {
            let out = std::process::Command::new(env!("CARGO_BIN_EXE_mmst"))
                .args(["fastq", "-j", j])
                .arg(input)
                .output()
                .expect("run mmst");
            assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
            assert_eq!(String::from_utf8_lossy(&out.stdout), samtools, "{} -j {j}", input.display());
        }
    }
}

/// A FASTA in lines of 60 bases and its `.fai`.
fn fasta_and_fai(seqs: &[(&str, &[u8])]) -> (Vec<u8>, String) {
    let (mut fa, mut fai) = (Vec::new(), String::new());
    for (name, s) in seqs {
        fa.extend_from_slice(format!(">{name}\n").as_bytes());
        fai.push_str(&format!("{name}\t{}\t{}\t60\t61\n", s.len(), fa.len()));
        for line in s.chunks(60) {
            fa.extend_from_slice(line);
            fa.push(b'\n');
        }
    }
    (fa, fai)
}

/// RF-01: a BGZF reference block whose header gives it fewer bytes than its own header and
/// trailer made `Fasta::fetch` panic (a slice out of range); it is an error now. Blocks are
/// inflated with zflate, their sizes and CRCs checked, as for BAM. Fetches from the BGZF copy
/// match the plain FASTA: short ones, and a whole sequence long enough to be inflated on
/// several threads (256 blocks or more).
#[test]
fn rf01_bgzf_reference_reads_as_plain_and_bad_blocks_are_errors() {
    use mmst::{Fasta, Reference};
    let mut x = 0x2545_f491_4f6c_dd1du64;
    let mut bases = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGTN"[(x % 5) as usize]
            })
            .collect()
    };
    let (a, b) = (bases(17_500_000), bases(1_000));
    let (fa, fai) = fasta_and_fai(&[("chrA", &a), ("chrB", &b)]);
    let mut gz = Vec::new();
    mmst::bgzf::compress(&fa, 1, &mut gz);
    gz.extend_from_slice(mmst::bgzf::EOF);
    let plain = tmp_file("rf01.fa", &fa);
    tmp_file("rf01.fa.fai", fai.as_bytes());
    let good = tmp_file("rf01.fa.gz", &gz);
    tmp_file("rf01.fa.gz.fai", fai.as_bytes());
    let (p, g) = (Fasta::open(&plain).expect("plain"), Fasta::open(&good).expect("BGZF"));
    for (name, s, e) in
        [("chrA", 0, 17_500_000), ("chrA", 1_234_567, 1_300_001), ("chrA", 65_270, 65_300), ("chrB", 0, 1_000), ("chrB", 999, 1_000)]
    {
        let (mut u, mut v) = (Vec::new(), Vec::new());
        p.fetch(name, s, e, &mut u).expect("plain fetch");
        g.fetch(name, s, e, &mut v).expect("BGZF fetch");
        assert!(u.len() as u64 == e - s && u == v, "{name}:{s}-{e}");
    }

    // the blocks after the first, as a .gzi lists them, so that a bad first block is read
    let bsize = |at: usize| u16::from_le_bytes([gz[at + 16], gz[at + 17]]) as usize + 1;
    let (mut c, mut u, mut gzi) = (0, 0u64, Vec::new());
    while c < gz.len() {
        let n = bsize(c);
        u += u32::from_le_bytes(gz[c + n - 4..c + n].try_into().expect("4 bytes")) as u64;
        c += n;
        if c < gz.len() {
            gzi.push((c as u64, u));
        }
    }
    let mut gzi_bytes = (gzi.len() as u64).to_le_bytes().to_vec();
    for (c, u) in &gzi {
        gzi_bytes.extend_from_slice(&c.to_le_bytes());
        gzi_bytes.extend_from_slice(&u.to_le_bytes());
    }
    let first = bsize(0);
    let mut bad_crc = gz.clone();
    bad_crc[first - 8] ^= 1;
    let mut short = gz.clone();
    short[16..18].copy_from_slice(&19u16.to_le_bytes());
    for (case, bytes, want) in [("crc", &bad_crc, "CRC"), ("short", &short, "BGZF block")] {
        let f = tmp_file(&format!("rf01_{case}.fa.gz"), bytes);
        tmp_file(&format!("rf01_{case}.fa.gz.fai"), fai.as_bytes());
        tmp_file(&format!("rf01_{case}.fa.gz.gzi"), &gzi_bytes);
        let r = Fasta::open(&f).expect("open");
        let err = r.fetch("chrA", 0, 100, &mut Vec::new()).expect_err(case).to_string();
        assert!(err.contains(want), "{case}: {err}");
    }
}

/// What samtools 1.20 prints for these reads written to CRAM, by samtools (MD and NM aside) or
/// by mmst. b1, b2 and b3 have no qualities and a base CRAM stores whole: an IUPAC base, or A
/// over the reference's R. q1 has qualities; s1 only ACGTN substitutions; c1 IUPAC bases in a
/// soft clip and an insertion, which carry no quality; u1 is unmapped.
const MA01_SAM: &str = "\
b1\t0\tchr1\t1\t60\t20M\t*\t0\t0\tGCTARAGACAATTACATAAC\t*
b2\t16\tchr1\t21\t60\t20M\t*\t0\t0\tATAYACGTCAGCACGKAACT\t*
q1\t0\tchr1\t41\t60\t20M\t*\t0\t0\tTGTTGGCMCAGTGTGAATCG\tABCDEFGHIJKLMNOPQRST
s1\t0\tchr1\t61\t60\t20M\t*\t0\t0\tCTNAAGGGTAAAGTAAGTGT\t*
b3\t0\tchr1\t91\t60\t20M\t*\t0\t0\tCCTTTACTTGATGTGTCCAC\t*
c1\t0\tchr1\t121\t60\t2S10M1I8M\t*\t0\t0\tWSTGGCATTTTTDATTACACT\t*
u1\t4\t*\t0\t0\t*\t*\t0\t0\tACGTRYKMBDHVN\t*
";

/// MA-01 (found by mmat): a read without qualities (QUAL `*`) with a base CRAM stores whole,
/// with its quality (a 'B' feature: an IUPAC base, or any base over an IUPAC reference base),
/// was written without the flag saying its qualities are stored. Decoders then fill the other
/// qualities with '?' (htslib's cram_decode.c, htsjdk): samtools and mmst read
/// `???? ???????????????` back for b1. htslib's encoder always stores qualities in CRAM 3; mmst
/// now stores them (0xFF, missing) for such reads, in CRAM 3.1 and 3.0.
#[test]
fn ma01_iupac_base_on_read_without_qualities_reads_back_as_star() {
    use mmst::Source;
    const REF: &[u8] = b"GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTGRTGTGTCCACCCCATCGGACTGGCATTTTTATTACACTCAGAAACAGAACTCGGGTAATTTTGACAGGTCACGCAGAGGCGCGCCCTCCTGAAGTGCGTG";
    let (fa, fai) = fasta_and_fai(&[("chr1", REF)]);
    let fa_path = tmp_file("ma01.fa", &fa);
    tmp_file("ma01.fa.fai", fai.as_bytes());
    let fasta = mmst::Fasta::open(&fa_path).expect("reference");
    let sam = tmp_file("ma01.sam", format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:200\n{MA01_SAM}").as_bytes());
    for minor in [1, 0] {
        let cram = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("ma01.3{minor}.cram"));
        let o = mmst::write::Options { minor, ..Default::default() };
        mmst::write::convert(&sam, &cram, Some(&fasta), &o).expect("write CRAM");
        let mut r = mmst::open(&cram).expect("open");
        let h = r.header().clone();
        let ctx = mmst::Context { header: Some(&h), reference: Some(&fasta), ..Default::default() };
        let recs = r.records_with(&mmst::Want::all(), ctx).collect::<mmst::Result<Vec<_>>>().expect("read back");
        assert_eq!(sam_text(&h, &recs), MA01_SAM, "CRAM 3.{minor}");
    }
}

/// CL-01 (found in the mm-io 0.2 check, 2026-12-14): `view -o OUT.cram -n N` wrote every record,
/// though `-n` means "stop after N records" (it did for SAM, where `-n 0` printed the first byte
/// of a record, found by this test). Now the CRAM holds the first N
/// records that -f/-F/-q keep, in file order, the same bytes for any number of threads. The input
/// here has 75 containers of 7 records, so cuts fall inside containers and across the batches of
/// containers decoded together (2 per thread).
#[test]
fn cl01_view_n_limits_the_records_written_to_cram() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let fa = dir.join("ref.fa");
    let fasta = mmst::Fasta::open(&fa).expect("reference");
    let (h, recs) = {
        use mmst::Source;
        let mut r = mmst::open(dir.join("v30.bam")).expect("open");
        let h = r.header().clone();
        let ctx = mmst::Context { header: Some(&h), reference: Some(&fasta), ..Default::default() };
        let recs = r.records_with(&mmst::Want::all(), ctx).collect::<mmst::Result<Vec<_>>>().expect("read");
        (h, recs)
    };
    assert_eq!(recs.len(), 521);
    let tmp = std::path::Path::new(env!("CARGO_TARGET_TMPDIR"));
    let input = tmp.join("cl01.in.cram");
    let o = mmst::write::Options::default();
    let mut w = mmst::write::Writer::with_options(std::fs::File::create(&input).unwrap(), &h, &o).unwrap();
    for c in recs.chunks(7) {
        w.write(mmst::write::encode(c, &h, Some(&fasta), &o).expect("encode")).expect("write");
    }
    w.finish().expect("finish");
    let mmst = |args: &[&str]| {
        let out = std::process::Command::new(env!("CARGO_BIN_EXE_mmst"))
            .args(args)
            .env("MM_LOG", "quiet")
            .env_remove("MM_NO_PROVENANCE")
            .output()
            .expect("run mmst");
        assert!(out.status.success(), "{args:?}: {}", String::from_utf8_lossy(&out.stderr));
        String::from_utf8(out.stdout).expect("UTF-8")
    };
    let (input, fa) = (input.to_str().unwrap(), fa.to_str().unwrap());
    for filter in [&[][..], &["-q", "30"], &["-F", "0x10"]] {
        for n in ["0", "1", "10", "100", "520", "521", "600"] {
            // the SAM path's -n: the records wanted
            let want = mmst(&[&["view", input, "-T", fa, "-n", n][..], filter].concat());
            let mut bytes = None;
            for j in ["1", "4"] {
                let out = tmp.join(format!("cl01.{j}.cram"));
                let out_s = out.to_str().unwrap();
                mmst(&[&["view", input, "-T", fa, "-n", n, "-j", j, "-o", out_s, "--no-PG", "--write-index"][..], filter].concat());
                let got = mmst(&["view", out_s, "-T", fa]);
                assert_eq!(got, want, "-n {n} {filter:?} -j {j}");
                let b = std::fs::read(&out).unwrap();
                assert_eq!(*bytes.get_or_insert_with(|| b.clone()), b, "-n {n} {filter:?}: -j 1 and -j {j} differ");
                let index = mmst::index::Crai::read(format!("{out_s}.crai")).expect("crai").to_text();
                assert_eq!(index, mmst::index::build(&out).expect("index").to_text());
            }
        }
    }
}

/// A reference that counts the whole sequences asked of it, over a `Fasta`.
struct Counting {
    fasta: mmst::Fasta,
    calls: std::sync::Mutex<std::collections::HashMap<String, usize>>,
}

impl mmst::reference::Reference for Counting {
    fn fetch(&self, name: &str, start: u64, end: u64, out: &mut Vec<u8>) -> mmst::Result<()> {
        self.fasta.fetch(name, start, end, out)
    }
    fn sequence(&self, name: &str, len: u64) -> mmst::Result<std::sync::Arc<Vec<u8>>> {
        *self.calls.lock().unwrap().entry(name.to_string()).or_default() += 1;
        self.fasta.sequence(name, len)
    }
}

/// UC-01 (mmat's note, 2026-12-09): a CRAM not sorted by position (mmat's, in query order) read
/// 300-1,500x slower than with samtools (pieris pair: 953 s against 2.3 s). Its slices hold reads
/// on many sequences, and each change of sequence from one read to the next asked the reference
/// for the whole sequence again; `Fasta` kept only the last 4, so with more than 4 nearly every
/// read loaded a whole chromosome. Now `Fasta` keeps every whole sequence it loads (plain,
/// BGZF, and plain gzip read into memory, which hands out its own copy), and reading and
/// writing ask for each sequence once per slice. Here 144 reads cycle through 12 sequences in
/// one slice, and the records read back are the ones written.
#[test]
fn uc01_slices_over_many_sequences_load_each_once() {
    use mmst::Source;
    use mmst::reference::Reference;
    use std::io::Write;
    let mut x = 12345u64;
    let mut base = || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        b"ACGTacgt"[(x % 8) as usize]
    };
    let seqs: Vec<(String, Vec<u8>)> = (0..12).map(|i| (format!("s{i}"), (0..1000 + 37 * i).map(|_| base()).collect())).collect();
    let named: Vec<(&str, &[u8])> = seqs.iter().map(|(n, s)| (n.as_str(), s.as_slice())).collect();
    let (fa, fai) = fasta_and_fai(&named);
    // the same reference plain, BGZF (with a .fai, no .gzi) and plain gzip (no index: in memory)
    let plain = tmp_file("uc01.fa", &fa);
    tmp_file("uc01.fa.fai", fai.as_bytes());
    let mut bgzf = Vec::new();
    mmst::bgzf::compress(&fa, 6, &mut bgzf);
    bgzf.extend_from_slice(mmst::bgzf::EOF);
    let bgzf = tmp_file("uc01.bgz.fa.gz", &bgzf);
    tmp_file("uc01.bgz.fa.gz.fai", fai.as_bytes());
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    gz.write_all(&fa).unwrap();
    let gzip = tmp_file("uc01.gz.fa.gz", &gz.finish().unwrap());
    for path in [&plain, &bgzf, &gzip] {
        let f = mmst::Fasta::open(path).expect("reference");
        let first: Vec<_> = seqs.iter().map(|(n, s)| f.sequence(n, s.len() as u64).expect("sequence")).collect();
        for ((n, s), a) in seqs.iter().zip(&first) {
            assert_eq!(**a, s.to_ascii_uppercase(), "{n} from {}", path.display());
            let b = f.sequence(n, s.len() as u64).unwrap();
            assert!(std::sync::Arc::ptr_eq(a, &b), "{n} from {} loaded twice", path.display());
        }
    }
    // reads cycling through the sequences, each with a mismatch
    let mut sam = String::from("@HD\tVN:1.6\tSO:unsorted\n");
    for (n, s) in &seqs {
        sam.push_str(&format!("@SQ\tSN:{n}\tLN:{}\n", s.len()));
    }
    let mut body = String::new();
    for i in 0..144usize {
        let (n, s) = &seqs[i % 12];
        let pos = 3 + (i / 12) * 50;
        let mut read = s[pos - 1..pos - 1 + 40].to_ascii_uppercase();
        read[10] = if read[10] == b'A' { b'C' } else { b'A' };
        body.push_str(&format!("r{i}\t0\t{n}\t{pos}\t60\t40M\t*\t0\t0\t{}\t{}\n", String::from_utf8_lossy(&read), "I".repeat(40)));
    }
    sam.push_str(&body);
    let sam = tmp_file("uc01.sam", sam.as_bytes());
    let (h, recs) = read_all(&sam, &mmst::Want::all()).expect("read SAM");
    for path in [&plain, &gzip] {
        let counting = Counting { fasta: mmst::Fasta::open(path).unwrap(), calls: Default::default() };
        let o = mmst::write::Options::default();
        let cram = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("uc01.cram");
        let mut w = mmst::write::Writer::with_options(std::fs::File::create(&cram).unwrap(), &h, &o).unwrap();
        w.write(mmst::write::encode(&recs, &h, Some(&counting), &o).expect("encode")).expect("write");
        w.finish().expect("finish");
        let most = |c: &Counting| c.calls.lock().unwrap().values().copied().max().unwrap_or(0);
        assert_eq!(counting.calls.lock().unwrap().len(), 12);
        assert_eq!(most(&counting), 1, "writing asked for a sequence more than once: {:?}", counting.calls.lock().unwrap());
        counting.calls.lock().unwrap().clear();
        let mut r = mmst::open(&cram).expect("open");
        let h2 = r.header().clone();
        let ctx = mmst::Context { header: Some(&h2), reference: Some(&counting), ..Default::default() };
        let back = r.records_with(&mmst::Want::all(), ctx).collect::<mmst::Result<Vec<_>>>().expect("read back");
        assert_eq!(most(&counting), 1, "reading asked for a sequence more than once: {:?}", counting.calls.lock().unwrap());
        assert_eq!(sam_text(&h2, &back), body, "{}", path.display());
    }
}

/// IX-01 (found while writing BAM region queries, 2026-12-16): a region's last chunk can end
/// inside a record that is cut across two BGZF blocks; the reader stopped at the chunk's last
/// block and lost that record, and dropped the bytes it had read past it. Here edge.bam (from
/// tests/data/index) is cut into blocks of 77 bytes, also with an empty block after each, then
/// indexed by mmst and queried: the records must be samtools' for the original layout.
#[test]
fn ix01_regions_over_records_cut_across_blocks() {
    use std::io::Read;
    let data = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/index");
    let mut raw = Vec::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(data.join("edge.bam")).unwrap())
        .read_to_end(&mut raw)
        .unwrap();
    let regions: Vec<String> = std::fs::read_to_string(data.join("edge.regions")).unwrap().lines().map(String::from).collect();
    let want = std::fs::read(data.join("edge.regions.sam")).unwrap();
    let count = std::fs::read_to_string(data.join("edge.count")).unwrap();
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("ix01");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let mmst = |args: &[&str]| {
        let out = std::process::Command::new(env!("CARGO_BIN_EXE_mmst"))
            .args(args)
            .env("MM_LOG", "quiet")
            .output()
            .expect("run mmst");
        assert!(out.status.success(), "{args:?}: {}", String::from_utf8_lossy(&out.stderr));
        out.stdout
    };
    for empty_between in [false, true] {
        let mut bam = Vec::new();
        for piece in raw.chunks(77) {
            mmst::bgzf::block(piece, 6, &mut bam);
            if empty_between {
                mmst::bgzf::block(&[], 6, &mut bam);
            }
        }
        bam.extend_from_slice(mmst::bgzf::EOF);
        let path = dir.join(format!("cut{}.bam", empty_between as u8));
        std::fs::write(&path, &bam).unwrap();
        let p = path.to_str().unwrap();
        for index in [&[][..], &["-c"]] {
            let _ = std::fs::remove_file(format!("{p}.bai"));
            let _ = std::fs::remove_file(format!("{p}.csi"));
            mmst(&[&["index", p][..], index].concat());
            let mut args = vec!["view", p];
            args.extend(regions.iter().map(String::as_str));
            assert!(mmst(&args) == want, "empty blocks {empty_between}, index {index:?}: records differ from samtools'");
            args.extend(["-c", "-F", "4", "-q", "1"]);
            assert_eq!(String::from_utf8(mmst(&args)).unwrap(), count, "empty blocks {empty_between}, index {index:?}");
        }
    }
}

/// The tags of the one record of a SAM file, as mmst stores them (BAM's binary layout).
fn aux_of(name: &str, tags: &str) -> mmst::Result<Vec<u8>> {
    let p = tmp_file(name, format!("r\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII\t{tags}\n").as_bytes());
    Ok(read_all(&p, &mmst::Want::all())?.1.remove(0).aux)
}

/// BW-01 (found writing BAM from SAM, 2026-12-16): an `f` tag was read straight into single
/// precision; htslib reads it as a double (strtod) and then rounds that to single precision. The
/// two differ where the double falls on a halfway point: 1.00000005960464477539063 is above the
/// halfway point between 1 and the next float, so mmst gave 1.0000001, but its nearest double
/// is that halfway point, which rounds to even: 1, as samtools 1.20 writes it to BAM (and CRAM).
#[test]
fn bw01_float_tags_round_through_double_as_htslib() {
    let x = "1.00000005960464477539063";
    assert_eq!(aux_of("bw01.sam", &format!("XF:f:{x}")).unwrap(), b"XFf\x00\x00\x80\x3f");
    let mut want = b"XBBf\x03\x00\x00\x00".to_vec();
    for v in [0f32, 0.0, 1.0] {
        want.extend(v.to_le_bytes());
    }
    // an empty value is 0, and 1e-50 is 0 in single precision
    assert_eq!(aux_of("bw01b.sam", &format!("XB:B:f,,1e-50,{x}")).unwrap(), want);
}

/// BW-02 (found writing BAM from SAM, 2026-12-16): htslib's SAM reader takes tag types beyond
/// the spec, which mmst rejected as bad lines: `a`, `c` and `C` are read as `A`, `I` as `i`,
/// and `d` (double) is kept. And an integer written with a minus sign gets a signed type, `-0`
/// too (mmst gave `C`). The bytes are those of samtools 1.20's BAM.
#[test]
fn bw02_tag_types_htslib_takes() {
    let cases: [(&str, &[u8]); 7] = [
        ("XA:a:x", b"XAAx"),
        ("XC:c:y", b"XCAy"),
        ("XD:C:z", b"XDAz"),
        ("XI:I:5", b"XIC\x05"),
        ("XE:d:3.25", b"XEd\x00\x00\x00\x00\x00\x00\x0a\x40"),
        ("XN:i:-0", b"XNc\x00"),
        ("XP:i:+7", b"XPC\x07"),
    ];
    for (tag, want) in cases {
        assert_eq!(aux_of("bw02.sam", tag).unwrap(), want, "{tag}");
    }
}

/// BW-03 (found writing BAM from SAM, 2026-12-16): a B array with a value its subtype cannot
/// hold was an error in mmst; htslib gives the array the smallest subtype that holds every
/// value (counting 0 in; C only up to 254), and reads an empty value as 0. `-0` in an unsigned
/// array stays an error, as in htslib, and so is a subtype of two letters (`B:cc,1`, which mmst
/// read as `B:c,1`). The subtypes are those of samtools 1.20's BAM.
#[test]
fn bw03_b_arrays_retyped_as_htslib() {
    let cases: [(&str, &[u8]); 9] = [
        ("B0:B:c,200", b"B0BC\x01\x00\x00\x00\xc8"),
        ("B1:B:c,255", b"B1BS\x01\x00\x00\x00\xff\x00"),
        ("B2:B:C,-1", b"B2Bc\x01\x00\x00\x00\xff"),
        ("B3:B:S,-1,70000", b"B3Bi\x02\x00\x00\x00\xff\xff\xff\xff\x70\x11\x01\x00"),
        ("B4:B:c,1,,2", b"B4Bc\x03\x00\x00\x00\x01\x00\x02"),
        ("B5:B:c,", b"B5Bc\x01\x00\x00\x00\x00"),
        ("B6:B:i,3000000000", b"B6BI\x01\x00\x00\x00\x00\x5e\xd0\xb2"),
        ("B7:B:c", b"B7Bc\x00\x00\x00\x00"),
        ("B8:B:s,-40000,5", b"B8Bi\x02\x00\x00\x00\xc0\x63\xff\xff\x05\x00\x00\x00"),
    ];
    for (tag, want) in cases {
        assert_eq!(aux_of("bw03.sam", tag).unwrap(), want, "{tag}");
    }
    for bad in ["B9:B:C,-0", "B9:B:x,1", "B9:B:cc,1", "B9:B:i,5000000000", "B9:B:c,1,a"] {
        assert!(aux_of("bw03b.sam", bad).is_err(), "{bad} accepted");
    }
}

/// BW-04 (found writing BAM, 2026-12-16): a BAM header whose text is padded with NULs (its
/// `l_text` longer than the text, as some writers leave it) is written back by samtools 1.20's
/// `view -b --no-PG` as it was, padding and all; mmst's BAM reader drops the padding, so the
/// header mmst wrote was shorter. Now `view -o OUT.bam` writes a BAM input's header text as
/// stored when it does not change the header. Checked against samtools: its BAM of this input
/// inflates to the input's bytes.
#[test]
fn bw04_padded_bam_header_written_back_as_it_was() {
    use std::io::Read;
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let mut d = Vec::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(dir.join("v30.bam")).unwrap()).read_to_end(&mut d).unwrap();
    let l_text = u32::from_le_bytes(d[4..8].try_into().unwrap()) as usize;
    let mut padded = b"BAM\x01".to_vec();
    padded.extend((l_text as u32 + 20).to_le_bytes());
    padded.extend(&d[8..8 + l_text]);
    padded.extend([0u8; 20]);
    padded.extend(&d[8 + l_text..]);
    let mut bgzf = Vec::new();
    mmst::bgzf::compress(&padded, 6, &mut bgzf);
    bgzf.extend_from_slice(mmst::bgzf::EOF);
    let input = tmp_file("bw04.bam", &bgzf);
    let out = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("bw04.out.bam");
    for extra in [&[][..], &["-H"]] {
        let st = std::process::Command::new(env!("CARGO_BIN_EXE_mmst"))
            .args([&["view", input.to_str().unwrap(), "--no-PG", "-o", out.to_str().unwrap()][..], extra].concat())
            .env("MM_LOG", "quiet")
            .status()
            .expect("run mmst");
        assert!(st.success());
        let mut got = Vec::new();
        flate2::read::MultiGzDecoder::new(std::fs::File::open(&out).unwrap()).read_to_end(&mut got).unwrap();
        let header_len = if extra.is_empty() { padded.len() } else { got.len() };
        assert!(got.len() == header_len && got == padded[..header_len], "{extra:?}: not the input's bytes");
    }
    // the library reader gives the bytes as stored, and the header without the padding
    let r = mmst::bam::Reader::new(std::fs::File::open(&input).unwrap()).unwrap();
    assert_eq!(r.header_bytes(), &padded[8..8 + l_text + 20]);
    assert_eq!(r.header.text.as_bytes(), &d[8..8 + l_text]);
}

/// WC-01 (found adding BAM region queries, 2026-12-16): `view FILE REGION -o OUT.cram` (or -C)
/// ignored the regions and wrote every record to the CRAM. Until regions can be written to CRAM
/// it is an error, before any output file is made; as BAM or SAM the regions apply.
#[test]
fn wc01_regions_are_not_silently_dropped_when_writing_cram() {
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("wc01");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let data = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/index");
    for f in ["edge.bam", "edge.bam.bai"] {
        std::fs::copy(data.join(f), dir.join(f)).unwrap();
    }
    let run = |args: &[&str]| {
        std::process::Command::new(env!("CARGO_BIN_EXE_mmst"))
            .args(args)
            .env("MM_NO_PROVENANCE", "1")
            .env("MM_LOG", "quiet")
            .output()
            .unwrap()
    };
    let input = dir.join("edge.bam");
    let input = input.to_str().unwrap();
    let (cram, named) = (dir.join("out.cram"), dir.join("out.x"));
    for args in [
        vec!["view", input, "c1:1-20000", "-o", cram.to_str().unwrap()],
        vec!["view", input, "c1", "c2", "-C", "-o", named.to_str().unwrap()],
        vec!["view", input, "c1", "-O", "cram"],
    ] {
        let out = run(&args);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success() && err.contains("does not write regions to CRAM"), "{args:?}: {err}");
        assert!(out.stdout.is_empty(), "{args:?}: wrote to standard output");
    }
    assert!(!cram.exists() && !named.exists());
    // as BAM, only the region's records
    let bam = dir.join("out.bam");
    assert!(run(&["view", input, "c1:1-20000", "-o", bam.to_str().unwrap()]).status.success());
    let n = |args: &[&str]| String::from_utf8(run(args).stdout).unwrap().trim().parse::<u64>().unwrap();
    let in_region = n(&["view", "-c", input, "c1:1-20000"]);
    assert!(in_region > 0 && in_region < n(&["view", "-c", input]));
    assert_eq!(n(&["view", "-c", bam.to_str().unwrap()]), in_region);
}

/// BW-05 (found writing an indexed BAM of a whole Hi-C CRAM, 2026-12-16): the BAM writer sends
/// its blocks to the compression threads 32 at a time. A record that filled the 32nd block
/// exactly (or ran over blocks) sent them before its placement was noted, and the writer thread
/// dropped the address of the block it began in; placing it then panicked ("index out of
/// bounds"), so `view --write-index` failed on large BAMs. Here every record is 1,020 bytes in
/// BAM, 64 to a block, so every block ends at a record's end: the index must be the one
/// `mmst index` makes of the file, and the library must place every record.
#[test]
fn bw05_records_that_fill_the_last_block_of_a_job_are_placed() {
    use mmst::Source;
    use std::io::Read;
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("bw05");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let (seq, qual) = ("ACGT".repeat(162), "I".repeat(648));
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c1\tLN:1000000\n");
    let n = 5000;
    for i in 0..n {
        sam += &format!("r{i:06}\t0\tc1\t{}\t60\t648M\t*\t0\t0\t{seq}\t{qual}\n", 1 + i * 50);
    }
    let input = dir.join("in.sam");
    std::fs::write(&input, &sam).unwrap();
    for threads in ["1", "4"] {
        let out = dir.join(format!("out{threads}.bam"));
        let r = std::process::Command::new(env!("CARGO_BIN_EXE_mmst"))
            .args(["view", input.to_str().unwrap(), "--no-PG", "--write-index", "-o", out.to_str().unwrap(), "-j", threads])
            .env("MM_LOG", "quiet")
            .output()
            .unwrap();
        assert!(r.status.success(), "-j {threads}: {}", String::from_utf8_lossy(&r.stderr));
        let mut csi = Vec::new();
        flate2::read::MultiGzDecoder::new(std::fs::File::open(dir.join(format!("out{threads}.bam.csi"))).unwrap()).read_to_end(&mut csi).unwrap();
        assert_eq!(mmst::hts_index::build_bam(&out, 14).unwrap().to_bytes(), csi, "-j {threads}");
    }
    // the library: every record placed, in order, end to end
    let mut r = mmst::open(input.to_str().unwrap()).unwrap();
    let header = r.header().clone();
    let opts = mmst::bam::write::Options { offsets: true, ..Default::default() };
    let mut w = mmst::bam::Writer::new(Vec::new(), &header, &opts).unwrap();
    let mut placed = Vec::new();
    for rec in r.records(&mmst::Want::all()) {
        w.write_record(&rec.unwrap()).unwrap();
        w.drain_placed(&mut placed);
    }
    w.finish().unwrap();
    w.drain_placed(&mut placed);
    assert_eq!(placed.len(), n);
    let stride = 1020u64 * 64;
    let first = placed[0].start;
    for (i, p) in placed.iter().enumerate() {
        assert_eq!(p.beg, i as i64 * 50, "record {i}");
        // the 64th record of a block ends where the next block starts
        let in_block = (i as u64 % 64 + 1) * 1020;
        assert_eq!(p.stop & 0xffff, if in_block == stride { 0 } else { in_block }, "record {i}");
        if i > 0 {
            assert!(p.start == placed[i - 1].stop && p.start > first, "record {i}");
        }
    }
}
