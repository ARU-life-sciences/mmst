# mmst against the hts-specs test files

[samtools/hts-specs](https://github.com/samtools/hts-specs) `test/` holds hand-made files
meant to break SAM, BAM and CRAM decoders. Two checks use them:

- `tests/hts_specs.rs` decodes the 197 CRAM codec streams in `test/cram/codecs` (rANS 4x8,
  rANS Nx16, range, fqzcomp and tok3) and compares them with the originals. It is skipped
  unless `HTS_SPECS` names the `test/` folder:

      HTS_SPECS=/path/to/hts-specs/test cargo test --release --test hts_specs -- --nocapture

- `run.sh` runs `view -h`, `flagstat` and `fastq` on every SAM (`passed/` and `failed/`), BAM,
  CRAM 3.0/3.1 and SAMtags file through mmst and samtools 1.20, and compares standard output
  byte for byte, plus whether each tool succeeded. It takes about 3 minutes on 4 cores:

      git clone --depth 1 --filter=blob:none --sparse https://github.com/samtools/hts-specs
      (cd hts-specs && git sparse-checkout set test/sam test/bam test/cram test/SAMtags)
      cp target/release/mmst /lustre/.../mmst-frozen       # freeze the binary under test
      bq -q yesterday -n 4 -m 8G -t 1h -J hts_specs -- $PWD/dev/hts-specs/run.sh \
          /lustre/.../hts-specs/test /lustre/.../mmst-frozen /lustre/.../hts.tsv 4

  Keep the checkout on Lustre: the samtools container sees only /data, /lustre and /nfs.
  The `vs_spec_sam` column compares mmst's records with the SAM shipped beside each CRAM;
  samtools differs from those SAMs too (in all 42 files where mmst does, with 0.2.2), so only
  `mmst_failed` there says anything about mmst.

## Results

| | 0.2.2 (b5dac31) | branch hts-specs-fixes |
|---|---|---|
| identical to samtools | 603 | 651 |
| both succeed, output differs | 47 | 2 |
| only mmst fails | 31 | 28 |
| only samtools fails | 69 | 25 |
| both fail | 51 | 95 |
| panics, hangs, out of memory | 0 | 0 |

Of 801 whole-file comparisons (2026-12-08). All 197 codec streams decode exactly in both
(fqzcomp's hold Phred values; htscodecs' test tool adds 33 when it prints them).

What is left on the branch, all on purpose:

- `1001_name.cram` fastq: for CRAMs without read names, `samtools fastq` numbers mates
  apart while `samtools view` and mmst link them, as the spec's SAM does.
- `qname.fail4.sam` view: an empty QNAME (invalid) prints as `*`.
- lzma (`0903_comp_lzma`, `level-4`, 3.0 and 3.1): unsupported, with a clear error; flagstat
  works when it needs no lzma block.
- mmst rejects, samtools warns and goes on (11 `failed/` files): unknown RNAME/RNEXT, MAPQ 256,
  flag 65536, bad B, f or i values. The spec fails them.
- samtools rejects, mmst accepts (`flagstat` and `fastq` only): bad tags, and for flagstat bad
  QUAL characters, in fields those commands do not decode. `view` now rejects all of them.

Fixed on the branch (each has a test in `tests/regress.rs`): CRAM blocks of 0 bytes with a
codec (HS-01); htslib's SAM-reading rules (HS-02 to HS-05); SAM errors samtools reports
(HS-06); samtools' choice among neighbouring records with one name in `fastq` (HS-07).

## CRAM written by mmst, checked by samval

`samval.sh` writes every hts-specs file mmst reads as CRAM 3.1 and 3.0, validates it with
samval (github.com/jkbonfield/sam_validator, 8405958, htscodecs 19f83c8), and has samtools
decode it. On the branch, 276 of 316 attempts (158 inputs, each as 3.1 and 3.0) were
written. 242 pass samval and decode as the input does. 18 draw the same samval codes as
samtools' own CRAM of the input (from the input: aux types, header text) and decode as the
input does. 2 (`seq.pass2`) draw `cram.hdr.ltext`, below. 14 (7 inputs) decode as samtools'
own CRAM does but for the MD/NM samtools adds: mmst marks reads without MD/NM with htslib's
`cF` tag so none are added, while CIGAR `=`/`X` and zero-length operations become `M` in
both, as CRAM cannot keep them (2 of these, `cigar.pass3`, draw `cram.rec.featlen` as
samtools' CRAM does). The 40 not written: 6 lzma inputs, and 34 whose reference is not in
hts-specs (mmst writes mapped reads only against a reference). With 0.2.2, the SAM-reading
rules also stopped 4 inputs being written, and `1301_slice_aux` could not be read.

samval disagrees with htslib in two places, so its verdicts need a samtools control:
`cram.container.bases` (htslib's container base count is not the sum of read lengths;
samtools' own test CRAMs fail it) and `cram.hdr.ltext` (a header of 0 bytes, which htslib
writes too: mmst's CRAM of the headerless `seq.pass2.sam`; samtools only avoids it because
`--reference` makes it add @SQ lines).
