# Changelog

## 0.3.1 (Lactuca) - 2026-12-17

Less memory on BAM input; regions written to CRAM; CRAM containers cut as
samtools cuts them.

- BAM input takes 3 to 10 times less memory (BM-01). The reader inflated
  4 MB batches of BGZF blocks and handed each on whole, 12 to 14 MB of
  records, and the commands keep 2 to 4 such chunks per thread in flight; it
  now reads batches of 128 KB, up to 8 per thread inflating. On whole ToL
  files (job nodes, 8 threads, 4 for `index`), against 0.3.0 and samtools
  1.20: `index` of a 70 GB Hi-C BAM 116 MB (0.3.0: 0.90 GB; samtools 60 MB),
  `index -c` 130 MB (0.50 GB), `flagstat` 114 to 130 MB (0.72 GB), `index`
  of a raw HiFi BAM 0.18 GB (0.61 GB), `view -b` of it 216 MB (1.34 GB),
  `fastq` 190 to 356 MB (1.9 to 3.5 GB). Outputs are unchanged (indexes,
  flagstat, BAM and FASTQ the same bytes as 0.3.0's and samtools'). The
  cost is time on busy nodes (loads of 130 to 360): `flagstat` and `index`
  took 3 to 20% more than 0.3.0 on cached files (HiFi `flagstat` 12.8 s
  against 11.4 s, samtools 16.7 s; HiFi `index` about 18% more, the most),
  and a cold `flagstat` of the 70 GB BAM 5 to 30% more in four runs (100 to
  131 s against 91 to 106 s); `fastq` took the same or less (HiFi 35.9 s
  against 43.4 s, samtools 116 s). On a quiet machine the new reader is the
  faster. Fewer batches in flight, or bigger, were no faster; 32 per thread
  recovered about half the time with 2.5 times the memory. A record split across batches no longer copies the
  bytes gathered so far again with each batch (quadratic in a very long
  record). The BAM writer hands its threads 8 blocks at a time (32 up to
  0.3.0); its files are unchanged.
- `view FILE REGION... -o OUT.cram` (or `-C`, `-O cram`) writes the
  regions' records to CRAM, as samtools does: of a CRAM through its `.crai`,
  of a BAM through its `.bai` or `.csi`, with `-f`, `-F`, `-q`, `-n` and
  `--write-index`. 0.3.0 refused (WC-01). On whole ToL files the records
  were samtools' (two regions, out of order, of a Hi-C CRAM; a PacBio CRAM's
  chromosome; regions of a PacBio BAM with `-F 0x900 -q 5` and an unknown
  name), and the `.crai` lists the containers samtools' does; it is
  `samtools index`'s of the file where samtools will index it (it refuses a
  file whose regions run out of order, which `view --write-index` indexes
  in both). The Hi-C regions took 9.6 to 11.7 s against samtools' 6.8 to
  7.0 s; the PacBio BAM's regions 7.4 to 10.5 s against 8.4 to 11.3 s.
- CRAM written from BAM, and from regions and `-n`, goes in containers as
  samtools makes them: up to 10,000 records, or until the records' bases and
  tags reach 5,000,000, the bases being SEQ's length (or the CIGAR's query
  length for a record without SEQ) and the tags their bytes in BAM, `RG`
  included. This is htslib's rule as found from where samtools cuts: the
  same containers on a PacBio CRAM's region (28 of 28), 40,000 raw HiFi
  reads from BAM, reads with 10 kB tags and records without SEQ. Up to 0.3.0
  a container held a few MB of the BAM file. A whole CRAM file keeps its
  containers and a whole SAM file has one per 4 MB of text, as before.
  samtools also starts a container at each new reference unless its
  containers are small; mmst lets one run on into the next reference, as
  0.3.0 did. A whole raw HiFi BAM (9 GB) to CRAM took 144 to 165 s and
  1.37 GB, against 0.3.0's 118 to 137 s and 3.8 GB (samtools 213 to 232 s,
  0.53 to 0.79 GB); a Hi-C CRAM written again is 0.3.0's file, byte for
  byte.
- RG-01: regions of a CRAM file were read by a parser of mmst's own, so an
  unknown or invalid region stopped mmst with an error, where samtools warns
  and carries on, and htslib's `{NAME}`, `NAME:-END` and `.` were not
  understood (BAM used htslib's parser already). CRAM now reads regions as
  samtools does, for SAM, `-c`, BAM and CRAM output alike: k/M/G suffixes,
  `*`, `.`, and `region "X" specifies an invalid region or unknown
  reference; continuing` for the rest.
- In the library (additions): `write::stream` writes CRAM from records given
  in order through a `write::Feed` (`push`, `extend`, `take_from`),
  encoding on a pool of its own; `write::convert_first`;
  `write::RECORDS_PER_CONTAINER` and `BASES_PER_CONTAINER`;
  `Source::next_chunk_of` (a default method: chunks the size of a
  container where the format allows) and `bam::Reader::next_records`.
- Tests: RG-01, WC-01 (now regions written to CRAM, against samtools'
  records, on 1 and 4 threads, with `--write-index`), BM-01 (a BAM's chunks
  are a few blocks), and container sizes (records, bases, tags, no SEQ;
  whole files, regions and `-n`); 121 in all. `dev/bam-memory/whole.sh`
  compares whole ToL files with 0.3.0 and samtools.

## 0.3.0 (Harpalyce) - 2026-12-16

Writing BAM, with its index; BAM indexes (`.bai`, `.csi`), BAM region
queries, `view -c`, and `tabix`.

- `mmst view FILE -o OUT.bam` writes BAM from CRAM, BAM or SAM; `-b` writes
  BAM to standard output, `-u` uncompressed BAM (for a pipe), `-1` BAM at
  level 1. `-C` and `-O`/`--output-fmt` (`sam`, `bam` or `cram`, with
  `level=N` as a zlib level, as in samtools) are taken too, and the format is
  chosen by samtools view's rules: `-O`, then `-b` or `-C` (the last given),
  then the extension of the `-o` file (`.bam`, `.cram`, `.sam`, in any case);
  other names get SAM, or BAM with `-u` or `-1`. `-f`, `-F`, `-q`, `-n`, `-H`
  and regions apply as for SAM (regions of a BAM through its `.bai` or
  `.csi`, the records copied as stored), and BAM headers get the provenance
  record.
- `--write-index` writes the BAM's index as samtools view does: OUT.bam.csi,
  or a `.bai` with `-o OUT.bam##idx##OUT.bam.bai` (`##idx##` names a CRAM's
  `.crai` too). It is built as the blocks are written, as htslib builds it,
  and is samtools' (the `.bai` byte for byte, the `.csi` once inflated), the
  same one `samtools index` and `mmst index` make of the file. Records out
  of order stop the run with htslib's message (`Unsorted positions...`,
  `Chromosome blocks not continuous`), and no index is written. On whole ToL
  files with 8 threads (single runs on a busy node), the BAM and its index
  were samtools' bytes in 7 of 7 cases: Hi-C CRAM to 9.2 GB of BAM with its
  `.csi` in 127 s against samtools' 173 s (`-1` with a `.bai`: 81 s against
  197 s), raw HiFi BAM 135 s against 186 s, a PacBio CRAM's chromosome
  (3.1 GB) 44 s against 50 s, and regions of a 70 GB Hi-C BAM 17 s against
  24 s (1.3 GB of BAM) and 72 s against 116 s (4.6 GB, `-F 0x904 -q 10`).
- `view FILE REGION -o OUT.cram` (or `-C`) wrote every record, the regions
  ignored, up to 0.2.7; it is now an error until regions can be written to
  CRAM (write them as BAM or SAM) (WC-01).
- Up to 0.2.7, `view -o` wrote CRAM whatever the file's name. Now, as in
  samtools, a name not ending in `.cram` gets another format: write
  `-C -o NAME` (or `-O cram`) for CRAM under another name. A FASTQ or FASTA
  name (`.fq`, `.fastq`, `.fa`, `.fasta`, gzipped or not), which samtools
  view writes as such, is an error (use `mmst fastq`), as is `.sam.gz`.
- The records are those samtools 1.20's `view -b --no-PG` writes, byte for
  byte once inflated: htslib's bins, CIGARs of more than 65,535 operations in
  a `CG` tag, tags in their order with samtools' types, `RG` from CRAM read
  groups, and the same blocks (the header in blocks of its own, a record
  never split across blocks unless it is bigger than one). `-l` is
  libdeflate's level, 0-12; the default, 7, is what samtools' default level
  becomes in htslib, and the compressed files have been the same bytes as
  samtools' too (both use libdeflate). Blocks are compressed on all threads,
  and the file is the same whatever the number of threads. On whole ToL
  files with 8 threads it took 0.86 to 0.94 of samtools' time at the default
  level (Hi-C CRAM 147 s against 167 s, raw HiFi BAM 125 s against 146 s,
  PacBio CRAM 323 s against 345 s) and about the same CPU time; its memory
  is that of reading the input, as for SAM (1.2 GB on the HiFi BAM, against
  samtools' 12 MB).
- In the library: `mmst::bam::Writer` (`write_record`, `write_batch`,
  `finish`), `mmst::bam::write::convert`, and `write_records`, which decodes
  on rayon's pool meanwhile and copies BAM records as they are. With
  `Options::offsets` the writer reports where each record went (`Placed`:
  reference, span and virtual offsets), which `hts_index::Builder` takes
  (the module docs show how), and `Writer::eof_offset` where the index
  ends. `Batch::push_chunk` copies a BAM chunk's records that a filter
  keeps. `bam::Reader::header_bytes` gives a BAM header's text as stored.
- The SAM reader now reads tags as htslib does: `f` values through double
  precision (they differed where the double falls halfway between two
  floats; BW-01), the types `a`, `c` and `C` (as `A`), `I` and `d`, which
  were errors, and `-0` as a signed integer (BW-02), and B arrays with a
  value their subtype cannot hold retyped as htslib retypes them, empty
  values as 0 (BW-03; `B:cc,1` is now an error, as in samtools). These change
  CRAM written from such SAM as well.
- A BAM input's header text is written back with any NUL padding at its end,
  as samtools does when it does not change the header (BW-04).
- BW-05, WC-01 and BW-01 to BW-04 in `tests/regress.rs`; `tests/samtools.rs`
  and `tests/index.rs` compare with samtools 1.20's files, and
  `dev/index/write_index.sh` and `real-write-index.sh` with samtools itself.
- `mmst index FILE.bam` writes FILE.bam.bai, or with `-c` FILE.bam.csi
  (`-m INT` sets the CSI's smallest bins, 2^14 by default; `-o OUT`, or
  samtools' older `mmst index IN.bam OUT.bai`). The `.bai` is samtools index
  1.20's byte for byte, and the `.csi` is the same once inflated (mmst
  compresses it with libdeflate, htslib with zlib). A BAM out of order
  stops it with htslib's messages and the read that cannot be indexed, and
  a position past 2^29 in a `.bai` with htslib's advice to use a `.csi`; no
  index is written. The file is inflated and parsed on all threads: on a
  sorted Hi-C BAM of 70 GB with 4 threads, 150 s against samtools' 196 s,
  using 0.85 GB of memory against 62 MB.
- `view FILE.bam REGION...` with FILE.bam.csi or FILE.bam.bai (looked for as
  htslib does, the `.csi` first) prints the records samtools view prints:
  one region or many (a record in two regions twice, as samtools), `*` (the
  reads without a reference), `.` (the whole file), `chr:-TO`, and
  `{name}:FROM-TO` for names with `:` in them. As samtools, a region that is
  invalid or names no sequence is skipped with a warning (CRAM still stops
  with an error).
- `view -c` prints the number of records kept, as `samtools view -c`, for
  CRAM, BAM and SAM (regions on CRAM and BAM); with `-o` the count goes to
  that file.
- `mmst tabix`: tabix 1.20's indexing of BGZF-compressed text (`-p
  gff|bed|sam|vcf|gaf`, or `-s -b -e -S -c -0`; `-C` and `-m` for a `.csi`;
  `-f`) and its queries (`-h`, `-H`, `-l`, `-R`, `-T`, `--separate-regions`).
  The `.tbi` and `.csi` are tabix's once inflated, and the lines printed
  are tabix's. Plain gzip and unsorted input are refused as tabix refuses
  them.
- Library: `mmst::hts_index` reads, writes and queries `.bai`, `.csi` and
  `.tbi`; its `Builder` is htslib's `hts_idx_push`/`hts_idx_finish`, fed
  records in file order, so a BAM writer can index as it writes.
  `build_bam` indexes a BAM file, `bam_region` reads a region on all
  threads, `parse_region` and `locate` parse regions and find indexes as
  htslib does. `mmst::tabix` has tabix's presets, line parsing, indexing
  and queries. `bam::Reader` gives virtual offsets (`voffset`,
  `header_end`, `next_placed`, `seek_virtual`) and reads as fast as before:
  `flagstat` on a 9 GB HiFi BAM with 8 threads took 9.27 s against 0.2.6's
  9.22 s (medians of three).
- IX-01 in `tests/regress.rs`; `tests/index.rs` compares with files
  samtools and tabix 1.20 made (`dev/index/fixtures.sh`).

## 0.2.7 (Newtonia) - 2026-12-16

Reading CRAMs not sorted by position.

- A CRAM whose slices hold reads on several sequences (one in read-name or
  query order, such as mmat's) now reads about as fast as samtools reads it.
  Each change of sequence from one read to the next asked the reference for
  the whole sequence again, and `Fasta` kept only the last 4, so nearly
  every read loaded a whole chromosome. On mmat's CRAM of two Pieris genomes
  (271k alignments, 6 threads) 0.2.6 took 807 s and samtools 1.7 s; 0.2.7
  takes 1.1 s. `Fasta` now keeps every whole sequence it loads, and reading
  and writing CRAM ask for each sequence once per slice. Memory grows up to
  the size of the reference, as samtools': 0.73 GB against samtools'
  0.67 GB there, and 3.4 GB against 3.2 GB for two bat genomes (2.2 Gb).
  UC-01 in `tests/regress.rs`.
- Writing such records to CRAM (`view -o`) had the same cost: 3.2 s for the
  Pieris CRAM, which 0.2.6 had not finished after 20 minutes.
- A reference compressed with plain gzip, which is read whole into memory,
  now hands out its sequences without copying them.

Sorted CRAMs read in the same time as before.

## 0.2.6 (Arberella) - 2026-12-14

A fix to the run log: `--log FILE` naming an input no longer overwrites it.

- In 0.2.5, `--log` given the path of an input (the file read, or the
  reference given to `-T`) truncated that input and wrote the log into it
  before it was read: `mmst flagstat x.bam --log x.bam` left x.bam holding
  the log. mm-io 0.2.1 refuses such a log file, also through a symlink or a
  hard link, and the input is left as it was. RL-01 in `tests/runlog.rs`.

## 0.2.5 (Micractinium) - 2026-12-14

mm-io 0.2: the mm* tools' BGZF writer and run log; `view -n` with `-o`.

- BGZF output (`fastq`'s `.gz`/`.bgz` files, `.crai`) is compressed with
  libdeflate through `mmio::bgzf` (C, built by libdeflate-sys), not zlib-rs.
  The text inside is unchanged; the compressed bytes differ. `-l` takes
  libdeflate's levels, 0-12. `mmst::bgzf` keeps its functions, now on
  mm-io's.
- `fastq`'s default level is now 1, as samtools fastq's. On a raw Hi-C CRAM
  (4.1 GB; `-1`/`-2`, 6 threads) the files are as small as 0.2.4's at its
  default level 3 (+0.7%) and take 18% less time to write. At the same
  level number libdeflate's files are smaller and slower to write than
  zlib-rs's: 5% smaller and 10% slower at level 3, 38% and 28% at level 1.
- The run log, on standard error, as in the other mm* tools: a start line
  (command, threads, inputs and their sizes), steps, progress through the
  input, and a summary with wall time, CPU time, cores used and peak memory.
  `-v`/`-vv` show more, `--quiet` only warnings and errors (`-q` stays
  samtools' MAPQ filter), `--log FILE` writes everything with times after
  the provenance record; `MM_LOG` sets the level when no flag does. A failed
  run prints the summary, then `mmst: error: ...`; a closed pipe (`| head`)
  is still not an error. Standard output is unchanged.
- `view -o OUT.cram -n N` writes the first N records (those -f/-F/-q keep);
  it wrote them all. `view -n 0` printed the first byte of a record; it now
  prints none. CL-01 in `tests/regress.rs`.
- Errors opening or creating a file name it (`mmst: error: x.bam: No such
  file or directory`).
- `cram::Reader::position` and `bam::Reader::position`: how far into the
  file a reader has got, for progress reports.

## 0.2.4 (Dracontioides) - 2026-12-09

A fix to CRAM writing, and release binaries.

- CRAM writing: a read without qualities (QUAL `*`) whose bases include one
  CRAM stores whole (an IUPAC base other than N, or any base over an IUPAC
  base in the reference) now reads back with QUAL `*`. mmst stored that
  base's quality without setting the flag saying the read's qualities are
  stored, so samtools and mmst read `?` (Phred 30) for its other qualities.
  Such reads now store their missing qualities too, as htslib does; other
  reads are written as before. Found by mmat (MA-01 in `tests/regress.rs`).
- GitHub releases now carry binaries for Linux (x86_64) and macOS (x86_64,
  Apple silicon), built with cargo-dist.

## 0.2.3 (Orleanesia) - 2026-12-09

Fixes from the hts-specs test files, faster inflating with zflate, and the
mm* provenance record. Needs Rust 1.91 or later (0.2.2: 1.88).

The provenance record (mm-io 0.1), as in the other mm* tools:

- SAM and CRAM headers get an `@PG` line for mmst, where samtools puts its
  own (after the last `@PG`, chained to it with `PP`), and an `@CO mm {...}`
  line at the end with the full record: version, git commit, command line,
  and each input with a fingerprint (its size and the xxh3 of its first and
  last MiB; `--provenance-full` hashes whole files). `view -h` and `-H` add
  them in pipes too, as samtools adds its `@PG`; a CRAM written with `-o`
  always carries them.
- `flagstat`, `idxstats`, `depth`, `contacts` and `blocks` start with a
  `#mm {...}` line when their output goes to a file (`> out.txt`), never into
  a pipe or the terminal. `fastq` and `index` write none (FASTQ and `.crai`
  have no place for it).
- `--no-provenance`, or `MM_NO_PROVENANCE=1`, leaves it all out; `view` also
  takes samtools' `--no-PG`. With either, output is byte-identical to
  samtools' with `--no-PG`. `tests/provenance.rs` checks all of this, and the
  `dev/` comparison scripts set `MM_NO_PROVENANCE=1`.
- The library is unchanged: the record is the command line's.

Fixes from the samtools/hts-specs test files, which are built to break decoders
(`dev/hts-specs/`).

- CRAM: a block whose raw size is 0 is empty whatever its codec, as in htslib.
  htsjdk writes rANS blocks of 0 bytes, which mmst failed on ("unexpected end
  of data"; hts-specs `1301_slice_aux.cram`).
- SAM input is read as htslib reads it, so records match samtools: a mapped
  read with RNAME `*`, POS 0 or CIGAR `*` is flagged unmapped (and at POS 0
  loses its RNAME); PNEXT 0 clears RNEXT; bases go through htslib's table
  (`U` and `.` are N, `0123` are ACGT); QNAME `*` is kept, so `fastq` prints
  `@*`; a line starting with `@` after the header is a record (mmst dropped
  it).
- SAM input that samtools rejects is an error: an empty line, a QNAME over 254
  characters, a CIGAR without operations or with trailing digits, CIGAR and SEQ
  or SEQ and QUAL of different lengths, a negative POS or PNEXT; when they are
  decoded, QUAL characters below `!`, hex tags with an odd number of digits and
  integer tags beyond int32/uint32. (Unknown references, MAPQ over 255 and bad
  B, f or i values were already errors; samtools warns and goes on.)
  The checks cost time: on one thread, over 600,000 Hi-C records of SAM,
  `fastq` takes 20% longer than in 0.2.2, `flagstat` 10% and `view` 4%.
  Bases are checked 16 at a time with SSE2 on x86-64; looked up one at a
  time in htslib's table, they made `fastq` a third slower.
- `fastq` chooses among neighbouring records with the same name as samtools
  does: one each of read 1, read 2 and the rest, the first with base
  qualities, written read 1 first. mmst wrote every record in file order, so
  repeated records and mates stored read 2 first came out differently.
- Errors in SAM and BAM no longer say "malformed CRAM" (now "malformed
  input").
- `tests/hts_specs.rs` decodes the 197 codec test streams of hts-specs (set
  `HTS_SPECS`); `tests/regress.rs` has a test for each fix.

Faster inflating, with zflate (a pure-Rust port of libdeflate).

- BGZF blocks (BAM) are inflated and CRC-checked with zflate. On 7 threads,
  `flagstat` takes 28% less time on a HiFi BAM and 13% less on Hi-C, `fastq`
  18% and 12% less (`dev/bam-time.sh`; the median of six pairs). Each block's
  64 KB is zeroed before it is inflated, as zflate writes only to initialised
  memory.
- CRAM gzip blocks are inflated with zflate too, as htslib reads them with
  libdeflate: one gzip member, which must inflate to the stated size (mmst
  read any further members). `fastq` on a raw Hi-C CRAM uses 12% less CPU
  time; on mapped Hi-C and PacBio CRAMs the change is too small to see
  (`dev/read-time.sh`).
- BGZF references (`.fa.gz` with a `.fai`) are inflated with zflate too
  (about 1.6 times as fast in a profile), and each block's size and CRC are
  now checked. A block whose header gave it fewer bytes than its own header
  and trailer made `Fasta::fetch` panic; it is now an error (RF-01 in
  `tests/regress.rs`, which also checks BGZF fetches against the plain
  FASTA).
- Output is unchanged: the same md5s on HiFi and Hi-C BAM and three ToL CRAMs,
  and the same results on all 801 hts-specs comparisons. zlib-rs still reads
  gzip streams (SAM, and FASTA read whole: plain gzip, or BGZF without a
  `.fai`), and does all compressing.
- The minimum Rust version is now 1.91 (zflate needs it).

## 0.2.2 (Davilanthus) - 2026-12-03

Faster BAM reading.

- BAM: the file is read ahead in 4 MB batches while up to four batches
  inflate at once, each block straight into its place; buffers are reused
  and not zeroed first. Record boundaries are found as each block is
  inflated, while it is in cache, and where a record starts at a block's
  start (as in files samtools writes) the reader jumps the whole block
  instead of stepping record by record. `flagstat`, 8 threads, cached: a
  9 GB HiFi BAM in 16 s and 10 GB of a Hi-C BAM in 19 s, against samtools'
  12 s and 19 s; 0.2.1 took 1.9 and 2.8 times samtools' time.
- flate2's `runtime_detection` feature is now on (flate2 1.1.10 or later),
  so zlib-rs uses AVX2, BMI2 and PCLMULQDQ where the CPU has them. Without
  it, inflating was slower and CRC-32 checks took about a sixth of BAM
  reading. Gzip blocks in CRAM and CRAM writing gain too.
- BAM errors say more: a file that ends inside a BGZF block, a block that
  fails its CRC, inflates to the wrong size or claims more than 64 KiB.
- `examples/bam_read.rs` times BAM reading in parts (the reader alone, and
  inflating alone).

## 0.2.1 (Plukenetia) - 2026-12-02

A friendlier library, help pages, and Hi-C from BAM.

- `Source::records` and `records_with`: records one at a time from any
  input, as an iterator. `par::for_each_record`: the simple parallel walk.
- `Record` flag helpers (`is_reverse`, `is_primary`, `is_read1`,
  `is_duplicate` and the rest) and `ref_name` / `mate_ref_name`.
- `write::convert` (a file to CRAM in one call) and `convert_with` (any
  `Source`, a `Context` and a record filter); `mmst view -o` uses it.
- `Context` now requires the reference by default: wanting the bases of
  mapped reads from a CRAM without one is `Error::Reference`, not `=`
  bases. `require_reference: false` restores `=`.
- Crate docs rewritten around `open` and `records`, with a cookbook (SAM,
  parallel counting, regions, CRAM, FASTQ, Hi-C); they no longer claim
  BAM, SAM and CRAM writing are missing.
- Help: `mmst help COMMAND` or `mmst COMMAND --help` for every command
  (options, defaults, output columns, examples), `mmst help performance`,
  and `mmst --version`. `mmst COMMAND` without a file prints its help.
- Unknown options and commands are errors instead of being ignored.
- `view`, `fastq` and CRAM writing stop with an error when mapped CRAM
  reads need the reference and `-T` is missing, instead of printing `=`
  for their bases (`Context::require_reference`; the library default is
  unchanged).
- `blocks` no longer panics when its output pipe closes.
- `hic::contacts_any`: Hi-C contacts from any input (BAM, SAM or CRAM)
  through the parallel walkers; `contacts` stays the faster CRAM path.
- `ContactOptions::max_nm`: keep only reads with at most this many
  differences from the reference (`NM:i`) and take contacts from both
  mates, for hybrid samples mapped to one parent's assembly. `NM` is
  decoded only when this is set.

## 0.2.0 (Perebea) - 2026-12-01

Full records, every CRAM 3.1 profile, BAM and SAM input, CRAM 3.1 writing,
`.crai` building, samtools-style summaries, region queries, and reading
only the bytes a task needs.

### Decoding

- Whole records, identical to samtools' on ToL Hi-C and PacBio CRAMs and
  on synthetic edge cases: names (generated as htslib does when the file
  has none), CIGAR and alignment end, bases (rebuilt from a reference for
  mapped reads), qualities, read groups, all tags, MD and NM regenerated
  as htslib does, and template lengths of attached mates.
- CRAM 3.1's remaining codecs: the name tokeniser (tok3; samtools' default
  "normal" profile since 1.22), fqzcomp qualities ("small") and the
  adaptive arithmetic coder ("archive"). All four samtools profiles now
  decode, lzma aside.
- `reference`: plain or BGZF FASTA through `.fai`/`.gzi`, gzip or
  unindexed FASTA loaded into memory, references embedded in the file, or
  any source implementing `Reference`.
- `Want` gains `names`, `cigar`, `seq` (mapped reads too), `qual`,
  `read_group`, `tlen`, `all_tags`, `md_nm` and `Want::all()`. `mate` no
  longer decodes template lengths; `tlen` does.
- Reference bases are checked against each slice's stored MD5, as htslib
  does, so a wrong reference is an error (`Error::Reference`) rather than
  wrong bases (`Context::skip_md5` turns this off).
- `Context` carries the header, reference and name prefix;
  `decode_slice_with`, `decode_slice_into` and the `par::*_with` walkers
  take it.

### BAM and SAM input, CRAM writing, indexing

- `bam`: BAM reading; BGZF blocks inflated in parallel (on the reader's own
  thread pool), chunks cut at record boundaries, records parsed on any
  thread, long CIGARs (`CG:B:I`) restored. `sam`: SAM text, plain or gzip.
- `source::Source`: one trait for CRAM, BAM and SAM readers; `mmst::open`
  picks the format from the file's contents; the `par` walkers and every
  command (`view`, `flagstat`, `idxstats`, `depth`, `fastq`) take all three.
  On a raw ToL HiFi BAM, SAM and FASTQ output match samtools.
- `index::build` and `mmst index` write the `.crai` exactly as samtools
  index does (whole ToL Hi-C and PacBio indexes identical).
- `write`: CRAM writing, 3.1 by default (as samtools since 1.22) or 3.0
  (`--cram-version 3.0`). `encode` turns a batch of records into a
  container on any thread; `Writer` writes them in order and returns the
  index; `Encoder` tries every codec on the first container and only the
  ones that did well there on the rest (output is the same for any number
  of threads). Mapped reads are stored against the reference (with slice
  MD5s), and mates in the same slice are attached when decoders rebuild
  their mate fields and template lengths exactly. Codecs are new encoders:
  rANS Nx16 (order 0/1, bit-packing, run-length coding, byte lanes) and
  the name tokeniser for CRAM 3.1, rANS 4x8 for 3.0, plus gzip (and
  bzip2 for 3.0, or from `-l 7`). Records decode exactly as written, tag
  order included: MD/NM are dropped only when decoders regenerate them
  identically, and `cF` stops decoders adding them to reads that had
  none. `mmst view IN -o OUT.cram -T REF [--write-index]`. On ToL Hi-C
  and PacBio CRAMs, samtools decodes mmst's output identically to the
  original.

### Output and summaries

- `sam::format_record`: SAM lines as samtools prints them.
- `stats`: `Flagstat`, `Idxstats`, `WindowDepth` (as `samtools bedcov -j`)
  and `format_fastq` (as `samtools fastq`).
- `index`: `.crai` reading, `Region` parsing and `query` for records
  overlapping a region.
- `bgzf`: BGZF compression (independent gzip blocks, indexable by htslib).
- `mmst fastq -o OUT`, or `-1 R1 -2 R2 [-0 OTHER]` split by read 1 and 2;
  outputs ending `.gz`/`.bgz` are BGZF-compressed on the worker threads
  (`-l`, default 3). On a 3.7 GB raw Hi-C CRAM with 16 threads, paired
  `.fq.gz` output took 27 s (samtools fastq: 78 s), files 2% smaller.
- Command line: `view` now prints SAM (`-h`, `-H`, regions through the
  index, `-T` reference); new `flagstat`, `idxstats`, `depth` and `fastq`.

### Speed

- `Reader::next_container_for` leaves out the blocks a `Want` does not
  read: they are neither kept nor decompressed, and gaps of 1 MiB or more
  are skipped with a seek (`Reader::min_skip`; shorter ones are read
  through, which on uncached Lustre was five times faster than seeking).
- `for_each_container_with` hands containers to whichever thread is free
  and restores file order before the sink (a reorder window instead of
  batch barriers); its `batch` argument is now the window.
- Whole reference sequences are cached (`Reference::sequence`) for slices
  whose reads lie on several sequences; samtools writes many such slices
  even when all their reads are on one, and loading the sequence for each
  made PacBio SAM output 8x slower than samtools.
- Series resolved once per slice; values read straight from their blocks.
- Reference bases copied a line at a time; whole chromosomes inflated
  from BGZF on several threads; container data read without zero-filling.
  SAM output 15-30% faster than before these changes.
- `Records` reuses decoded records and their buffers; the walkers pass
  `&[Record]`.
- Tags kept in one buffer per record in BAM's layout (`Record::aux`,
  `Record::tags()`, `tag_int`, `tag_str`), replacing `Record::tags` as a
  vector.

### Breaking changes

- `Record::tags` is now a method; `Record::tlen` is `i64`.
- `Error` has a new `Reference` variant.
- Walker closures receive `&[Record]` instead of `Vec<Record>`; the
  walkers take any `Source` and pass its chunk type.

## 0.1.0 (Sphinctacanthus) - 2026-12-01

First release.

- Reads CRAM 3.0 and 3.1 in pure Rust. A `Want` names the fields to
  decode; only those series, and the ones they cannot be decoded without,
  are read, and blocks nothing reads are never decompressed.
- Block codecs: raw, gzip (zlib-rs), bzip2 (libbz2-rs-sys), rANS 4x8 and
  rANS Nx16 (all flags). All CRAM 3.0 encodings. Not yet: the CRAM 3.1
  arithmetic coder, tok3, fqzcomp, lzma, BAM, and the bases of mapped
  reads (which need the reference).
- Records carry flags, reference, position, MAPQ, mate fields, template
  length, kept tags and, for unmapped reads, bases.
- `par::for_each_container` (results in file order) and
  `par::for_each_container_unordered` decode containers on rayon's pool
  with a reader thread ahead.
- `hic::contacts` streams Hi-C contacts from read pairs and from chimeric
  `SA:Z` alignments (read-1-only files), filtered on duplicates and MAPQ.
- CLI: `mmst view`, `mmst contacts`, `mmst blocks`.
- `view` matches `samtools view` on 1.59M records from Tree of Life Hi-C
  CRAMs of every pipeline generation (template length aside for attached
  mates, where CRAM does not store it). `mmst contacts` reads a 13 GB Hi-C
  CRAM (459M records) in 16 s on 16 threads.
