# mmst

A minimal Rust SAM/BAM/CRAM toolkit that only decodes the fields needed (for CRAM this is the most performance gain). It reads CRAM, BAM and SAM, and writes CRAM (currently).

CRAM is columnar: each field (flags, positions, mapping quality, names, bases, qualities, tags) is its own data series, usually in its own compressed block. mmst decodes the series asked for, plus those it cannot skip (series in the shared core bit stream, and series sharing a block with a wanted one, as htslib's `cram_dependent_data_series`). Blocks nothing reads are never decompressed, and for files they are not even read from disk: `mmst flagstat` reads about 4% of a Hi-C CRAM.

Asked for everything, mmst gives the records samtools gives, byte for byte: names, CIGAR, bases rebuilt from the reference, qualities, tags, regenerated MD/NM and template lengths.

```sh
cargo add mmst        # the library
cargo install mmst    # the mmst command
```

mmst needs Rust 1.91 or later. Binaries for Linux (x86_64) and macOS are on the [releases page](https://github.com/ARU-life-sciences/mmst/releases) from 0.2.4.

## Command line

| Command | Output, as samtools gives it |
|---|---|
| `mmst view FILE [REGION...] [-T REF.fa] [-h\|-H] [-f/-F FLAGS] [-q MAPQ] [-n N] [-c]` | SAM (`samtools view`); regions in htslib's syntax (`chr`, `chr:from-to`, `{name}:from-to`, `*`, `.`) through `FILE.cram.crai`, or `FILE.bam.bai` or `.csi`, an invalid one skipped with samtools' warning; `-c` counts |
| `mmst view FILE [REGION...] -o OUT.cram -T REF.fa [--write-index] [-l 5] [--cram-version 3.0]` | CRAM 3.1 (`samtools view -C`; 3.0 on request), from CRAM, BAM or SAM, in containers of 10,000 records or 5 Mb of bases as samtools' (a whole CRAM keeps its containers); regions through the input's index |
| `mmst view FILE [REGION...] -o OUT.bam [-T REF.fa] [-l 7\|-1\|-u] [-b] [-O bam] [--write-index]` | BAM (`samtools view -b`), from CRAM, BAM or SAM: samtools' records and blocks, compressed on all threads, with the `.csi` (or `.bai`, `-o OUT.bam##idx##OUT.bam.bai`) samtools writes with `--write-index`; `-b` or `-u` alone write to standard output |
| `mmst index FILE.cram [-o OUT.crai]` | `samtools index` |
| `mmst index FILE.bam [-c] [-m 14] [-o OUT]` | `samtools index`: `.bai`, or `.csi` with `-c` |
| `mmst tabix FILE.gz [-p vcf\|bed\|gff\|sam] [-C]`, `mmst tabix FILE.gz REGION... [-h]` | `tabix`: the `.tbi` (or `.csi`) of sorted, BGZF-compressed text, and the lines in regions |
| `mmst flagstat FILE.cram` | `samtools flagstat` |
| `mmst idxstats FILE.cram` | `samtools idxstats` |
| `mmst depth FILE.cram [-w 10000] [-Q MAPQ] [-F 0x704]` | aligned bases and mean depth per window (BED; sums as `samtools bedcov -j`) |
| `mmst fastq FILE.cram [-T REF.fa] [-o OUT \| -1 R1 -2 R2 [-0 OTHER]] [-l 1] [-n\|-N] [-F 0x900]` | `samtools fastq`: reverse-strand reads reverse-complemented, `/1` `/2` unless `-n` (or with `-1`/`-2` unless `-N`); `.gz`/`.bgz` outputs BGZF-compressed on all threads |
| `mmst contacts FILE.cram [-q 10] [--keep-dup] [--no-chimeric] [--summary]` | Hi-C contacts: `ref1 pos1 ref2 pos2` |
| `mmst blocks FILE.cram [-c N]` | compression method and bytes per block content ID |

Input files may be CRAM, BAM or SAM (plain or gzip); regions need CRAM or BAM, and `contacts` and `blocks` need CRAM. `-j` sets threads (all cores by default). Mapped reads in CRAM need the reference (`-T`) for their bases, and `view` and `fastq` stop with an error without it (unless the file embeds it); a plain or BGZF FASTA with a `.fai` is read in place, and any other FASTA is loaded into memory.

`mmst help COMMAND` (or `mmst COMMAND --help`) gives each command's options, output columns and examples; `mmst help performance` explains how to make mmst run fastest (threads in batch jobs, references, compressed output, network file systems).

**Provenance.** As the other mm* tools do (through [mm-io](https://github.com/ARU-life-sciences/mmio)), mmst records how each output was made. SAM, BAM and CRAM headers get an `@PG` line for mmst, where samtools puts its own, and an `@CO mm {...}` line with the full record: version, git commit, command line, and each input with a fingerprint. Tables (`flagstat`, `idxstats`, `depth`, `contacts`, `blocks`) start with a `#mm {...}` line when written to a file, never in a pipe. FASTQ and `.crai` get none. `--no-provenance` or `MM_NO_PROVENANCE=1` turns it off (`view` also takes samtools' `--no-PG`); output is then byte-identical to samtools with `--no-PG`.

**Run log.** Also as the other mm* tools, mmst says on standard error what it is doing: a start line (command, threads, inputs and their sizes), steps (`wrote 521 records to aln.cram (36.5 kB)`), progress through the input for runs longer than 2 seconds (redrawn on a terminal, a line every 30 s in a file such as an LSF log), and a summary with wall time, CPU time, cores used and peak memory, the figure to size a job's memory from. A failed run prints the summary, then the error. Every command takes `-v` or `-vv` (more detail), `--quiet` (warnings and errors only; `-q` stays samtools' MAPQ filter) and `--log FILE` (everything, with times, after the provenance record); `MM_LOG=quiet` sets the level for a whole pipeline. Standard output is the same whatever the log does.

## Library

Open any file, say which fields you want, iterate:

```rust,no_run
use mmst::{Source, Want};

let mut r = mmst::open("aln.bam")?; // CRAM, BAM or SAM, by content
let header = r.header().clone();
let want = Want { mapq: true, ..Default::default() }; // flags and positions always come
for rec in r.records(&want) {
    let rec = rec?;
    if rec.is_primary() && rec.is_mapped() && rec.mapq >= 30 {
        println!("{}\t{}", rec.ref_name(&header).unwrap_or("*"), rec.pos);
    }
}
# Ok::<(), mmst::Error>(())
```

Mapped reads' bases in CRAM need the reference (`records_with` and a `Context`; without it, decoding them is an error). Convert anything to CRAM in one call:

```rust,no_run
let fasta = mmst::Fasta::open("ref.fa.gz")?;
let (n, index) = mmst::write::convert("aln.bam", "aln.cram", Some(&fasta), &Default::default())?;
index.write("aln.cram.crai")?;
# Ok::<(), mmst::Error>(())
```

The [crate docs](https://docs.rs/mmst) have a cookbook: whole records as SAM, counting on all threads, regions, CRAM, FASTQ and Hi-C contacts.

The library also provides:
- **`par`:** walkers that decode containers on rayon's pool with a reader thread ahead, in file order or in any order; `for_each_record` for the simple case.
- **`index`:** `.crai` region queries.
- **`stats`:** flagstat, idxstats, window depth and FASTQ.
- **`bgzf`:** BGZF compression in independent blocks, for compressing output on many threads.
- **`open`, `Source`:** CRAM, BAM and SAM readers behind one trait; the walkers and commands take any of them.
- **`write`:** CRAM 3.1 and 3.0 writing, encoding containers on any thread; `Encoder` learns each block's codecs from the first container; `stream` writes records given in order (a `Feed` cuts them into containers and they are encoded on a pool of their own), and `convert` does a whole file, a container per chunk of the input (`Source::next_chunk_of`).
- **`index::build`:** the `.crai` of a CRAM file.
- **`hts_index`:** `.bai`, `.csi` and `.tbi`: reading, writing and queries, and `Builder`, htslib's index builder, fed records in file order (by `hts_index::build_bam` for a BAM file, or by a writer as it writes); BAM region queries on all threads.
- **`tabix`:** tabix's presets and line parsing, indexing BGZF-compressed text, and queries.
- **`hic::contacts`:** Hi-C contacts, from read pairs or from chimeric `SA:Z` alignments in read-1-only files (`contacts_any` for BAM and SAM).
- **`Records`:** reusable storage, so decoding reuses buffers instead of allocating.

## Supports

| | |
|---|---|
| Formats | reading CRAM 3.0 and 3.1 (every samtools profile: fast, normal, small, archive), BAM, SAM; writing CRAM 3.1 (rANS Nx16, name tokeniser, gzip) and 3.0, and BAM |
| Block codecs | raw, gzip, bzip2, rANS 4x8, rANS Nx16, arith, fqzcomp, tok3 (not lzma) |
| Encodings | all CRAM 3.0 encodings |
| Fields | everything in SAM, plus MD/NM regenerated as htslib does |
| References | FASTA (plain or BGZF with `.fai`, or in memory), embedded references, or your own `Reference` |

Reading is pure Rust: zflate (a port of libdeflate) for BGZF and CRAM gzip blocks, zlib-rs for other gzip, and libbz2-rs-sys. Writing BGZF (BAM, `fastq`'s `.gz` outputs, `.crai`, `.csi`, `.tbi`) uses libdeflate, built from C, through the mm* tools' shared writer in mm-io; CRAM's gzip blocks are compressed with zlib-rs. Writing fqzcomp or arith (samtools' "small" and "archive" profiles) is not supported.

## Validation

**Byte-identical to samtools 1.20** (`view`, `view -b`, `view -c`, `flagstat`, `idxstats`, `fastq`, `bedcov -j` sums, region queries, `index`, and tabix 1.20's `tabix`; without mmst's provenance record and samtools' `@PG`):
- **Test suite:** synthetic reads (`tests/data/make.py`) covering every CIGAR operation, reference Ns, attached and detached mates, unmapped, secondary and supplementary records, and every tag type. They are written as CRAM 3.0 and as CRAM 3.1 in the normal, small and archive profiles.
- **ToL Hi-C CRAMs:** 1.59M records from four pipeline generations, and a crumble-processed file.
- **CRAM 3.1:** the same Hi-C reads rewritten in each 3.1 profile.
- **PacBio HiFi:** a whole ToL PacBio CRAM (long reads, supplementary alignments, two read groups).
- **ToL pipeline outputs:** flagstat and idxstats match the files the pipeline wrote, for whole Hi-C and PacBio CRAMs; so does the `.crai` from `mmst index`.
- **BAM and SAM input:** SAM, FASTQ, flagstat and idxstats match samtools on the test data and on a raw ToL HiFi BAM; flagstat also on a whole 9 GB HiFi BAM and 10 GB of a samtools-sorted Hi-C BAM, whose SAM output is unchanged from 0.2.1.
- **CRAMs not sorted by position:** mmat's CRAMs in query order for three genome pairs (271k to 1.2M alignments against references of 0.3 to 2.2 Gb): `view` gives samtools' output with the reference plain, BGZF or gzip, on 1 or 6 threads, and mmst's CRAMs of them read back unchanged.
- **Indexes and BAM regions:** the `.bai` is samtools' byte for byte, and the `.csi` and `.tbi` are the same once inflated (mmst compresses them with libdeflate, htslib with zlib). Generated BAMs (`dev/index/gen.py`: reads across bin boundaries from 16 kb to 64 Mb, a 600 Mb sequence, `*` CIGARs, placed unmapped mates, reads without a reference, a 70,001-operation CIGAR kept in a CG tag, empty and unsorted files), also rewritten into BGZF blocks of one record, of a few bytes, and with empty blocks between: 20 BAM files, 100 index builds and 683 `view` calls over 20,045 regions, none differing (`dev/index/compare.sh`). A whole sorted Hi-C BAM (70 GB): both indexes; 150 random regions (1 bp to 2 Mb) one at a time, and the first 100,000 records of `*` and `.`; and `view -c -F 0x904 -q 10` over 155 more regions with `*` and `.` among them (656,262,235 records), and `view -c` over 50 through the `.csi`. A raw HiFi BAM (9 GB, no references): both indexes, `*` and `.`.
- **tabix:** generated VCF (END tags, symbolic alleles, `##contig` lengths), BED, GFF3, SAM, a table read with `-s -b -e -S -c -0`, CRLF lines, positions past 2^29 and files tabix refuses (`dev/index/tabix_compare.sh`): 19 files and 574 query calls over 4,333 regions, none differing. An Ensembl GFF3 (*Bombus terrestris*, 620,863 lines): both indexes, and 304 regions (749,229 lines) one at a time and together with `-h`, `-l`, `-R` and `-H`.
- **BAM written by mmst** (`view -o OUT.bam`, `-b`, `-u`, `-1`): inflated, the same bytes as `samtools view -b --no-PG`, on 18 inputs with 0 differing: the test data (as CRAM 3.0 and 3.1 in each profile, BAM, and SAM edge cases from `tests/data/edge.py`: every tag type and B subtype, the tags htslib takes beyond the spec, CIGARs of more than 65,535 operations, a read of 300,000 bases, a header padded with NULs), a whole ToL Hi-C CRAM (9.2 GB of BAM), a whole PacBio CRAM (28.8 GB), a whole raw HiFi BAM (8.9 GB), mmat's three CRAMs in query order, and SAM and gzipped SAM made from one of them; also regions, `-n`, `-f`/`-F`/`-q` and `-H`. At the default level the compressed files of the real data were the same bytes too (a small header block of the test data has differed, compressed by another libdeflate version), and files are the same for any number of threads. samtools `quickcheck` passes, and samtools and mmst read the files back as the input. **With `--write-index`** (`dev/index/write_index.sh`, `real-write-index.sh`), the BAM and its `.csi` or `.bai` are samtools view --write-index's: generated edge cases at three levels with both index names, on 1 and 4 threads, and regions written as BAM; whole Hi-C CRAM, raw HiFi BAM, a PacBio CRAM's chromosome and regions of a 70 GB Hi-C BAM, all 7 the same bytes as samtools' and equal to `samtools index` of the file; unsorted input stops in both.
- **CRAM written by mmst:** samtools decodes it exactly as the input decodes, as CRAM 3.1 and 3.0: the test data, ToL Hi-C and PacBio subsets (including multi-reference slices and reads without bases), raw HiFi records, and whole ToL Hi-C and PacBio CRAMs. Output is the same for any number of threads. A whole raw HiFi BAM (9 GB) written as CRAM decodes as samtools' CRAM of it does (unmapped reads' MAPQ, 255 in the BAM, is not stored in CRAM and reads back as 0 from both). **Regions written to CRAM** (`dev/bam-memory/whole.sh`) are samtools' records: two regions out of order of a Hi-C CRAM, a PacBio CRAM's chromosome, and regions of a PacBio BAM with `-F 0x900 -q 5` and a name it lacks, as well as the regions of `tests/regress.rs` (RG-01: invalid regions, `*`, `.`, `{name}`, `chr:-TO`). Containers end where samtools ends them (the PacBio chromosome, 40,000 raw HiFi reads from BAM, reads with 10 kB tags, records without SEQ), so the `--write-index` `.crai` lists the containers samtools' does, and equals `samtools index` of the file where samtools indexes it (it refuses a file whose regions run out of order; `view --write-index` indexes those in both).
- **hts-specs test files** (github.com/samtools/hts-specs, made to break decoders): 651 of 801 `view`, `flagstat` and `fastq` runs give samtools' output; the rest are lzma (unsupported), input samtools only warns about (mmst stops) or that mmst need not decode, and two deliberate differences, listed in `dev/hts-specs/README.md`. All 197 codec test streams decode exactly. mmst's CRAMs of these files pass jkbonfield's samval, or draw the same codes as samtools' own CRAMs of them.

## Speed

Whole Tree of Life CRAMs on a farm node with nothing cached, 4 threads for each tool (samtools 1.20):

| | mmst | samtools |
|---|---|---|
| `flagstat`, Hi-C CRAM (10 GB) | 16 s | 54 s |
| `idxstats`, Hi-C CRAM | 10 s | 50 s |
| `flagstat`, PacBio CRAM (3.9 GB) | 3.4 s, 14 MB memory | 11 s, 556 MB |
| `idxstats`, PacBio CRAM | 1.6 s | 11 s |
| `fastq`, raw Hi-C CRAM (34 GB), to a pipe | 643 s | 1164 s |
| `fastq -1 R1.fq.gz -2 R2.fq.gz`, raw Hi-C CRAM (3.7 GB), 16 threads | 27 s, 2.78 GB per file | 78 s, 2.83 GB |
| `view` to SAM, PacBio CRAM (8.8M reads) | 461 s | 488 s |
| `depth`, PacBio CRAM, 100 kb windows | 14 s | |

Writing CRAM 3.1 (`view -o`, samtools `view -C --output-fmt-option version=3.1`), whole ToL CRAMs, 16 threads:

| | mmst | samtools |
|---|---|---|
| Hi-C CRAM (433M reads) | 296 s, 0.55 GB memory, 9.39 GB file | 333 s, 1.66 GB, 9.10 GB |
| PacBio CRAM (8.8M reads) | 139 s, 3.69 GB file | 166 s, 3.60 GB |

Writing BAM (`view -b`, samtools `view -b`), whole ToL files, 8 threads, into a pipe; samtools 1.20 built natively with libdeflate 1.19; the median of three alternating runs on one node (`-u` one run). The two write the same bytes:

| | mmst | samtools |
|---|---|---|
| Hi-C CRAM (4.4 GB) to 9.19 GB of BAM | 147 s, 1159 s CPU, 0.32 GB memory | 167 s, 1157 s CPU, 0.50 GB |
| `-1` (10.03 GB) | 71 s | 75 s |
| `-u` (43.3 GB) | 44 s | 55 s |
| raw HiFi BAM (9.0 GB) to 8.90 GB | 125 s, 995 s CPU, 1.19 GB | 146 s, 1005 s CPU, 12 MB |
| `-1` (10.03 GB) | 46 s | 50 s |
| `-u` (40.8 GB) | 39 s | 28 s |
| PacBio CRAM (3.9 GB) to 28.8 GB | 323 s, 2526 s CPU, 5.46 GB | 345 s, 2341 s CPU, 1.85 GB |
| `-1` (30.19 GB) | 204 s | 227 s |
| `-u` (144.7 GB) | 159 s | 154 s |

The memory is from a second run, with fewer batches in flight than the first (as released); on busier nodes it took 0.67 to 0.80 of samtools' time at the default level. mmst's memory is that of reading the input: `view` to SAM takes as much on the PacBio CRAM (5.4 GB, against a 1.9 Gb reference). On BAM input these are 0.3.0's figures; since BM-01 the reader holds far less: writing the HiFi BAM as BAM took 216 MB against 0.3.0's 1.34 GB (129 s against 119 s, samtools 152 s; single runs to a file on a busy node), and SAM from a 457 MB slice of a Hi-C BAM 133 MB against 1.28 GB. `-1` writes files 5 to 13% bigger in 37 to 63% of the time. On BAM input mmst's `-u` is slower than samtools' (one run each).

CRAMs in query order, written by mmat (multi-reference slices throughout), `view` to SAM, 6 threads:

| | mmst | samtools |
|---|---|---|
| Pieris pair (271k alignments, 0.3 Gb reference) | 1.1 s, 0.73 GB memory | 1.7 s, 0.67 GB |
| Pieris napi pair (578k alignments) | 2.1 s, 1.32 GB | 2.9 s, 1.12 GB |
| bat pair (1.2M alignments, 2.2 Gb reference) | 8.8 s, 3.38 GB | 8.1 s, 3.16 GB |

0.2.6 took 807 s on the first: it reloaded whole chromosomes for nearly every read.

Indexing a BAM, the same threads for each tool (samtools 1.20 built natively; single runs on busy job nodes, the HiFi BAM's the median of two; each samtools run came first, so its file was less cached):

| | mmst | 0.3.0 | samtools |
|---|---|---|---|
| `index`, sorted Hi-C BAM (70 GB), 4 threads | 114 s, 116 MB memory | 103 s, 0.90 GB | 128 s, 60 MB |
| `index -c`, the same | 144 s, 130 MB | 143 s, 0.50 GB | 130 s, 56 MB |
| `index`, raw HiFi BAM (9 GB), 8 threads | 13.3 s, 0.18 GB | 11.6 s, 0.61 GB | 16.1 s, 6 MB |

Up to 0.3.0 mmst's BAM reader inflated 4 MB batches of blocks and handed each on whole, 12 to 14 MB of records, and commands keep a few per thread in flight; it now reads batches of 128 KB (BM-01). On busy nodes that took 3 to 20% more time than 0.3.0's batches on cached files, and 5 to 30% on a cold `flagstat` of the 70 GB BAM (100 to 131 s against 91 to 106 s, four runs); on a quiet machine, less. Fewer batches in flight, or bigger ones, were no faster; 32 per thread rather than 8 recovered about half the time with 2.5 times the memory.

BAM `flagstat` and `fastq` (to `/dev/null`), 8 threads, files cached, the median of six runs alternating with 0.3.0 (samtools three) on a busy job node (`dev/bam-time.sh`; load 130 to 150):

| | mmst | 0.3.0 | samtools |
|---|---|---|---|
| `flagstat`, raw HiFi BAM (9 GB; 41 GB inflated) | 12.8 s, 165 MB | 11.4 s, 0.66 GB | 16.7 s, 6 MB |
| `flagstat`, Hi-C BAM, two chromosomes (about 12 GB) | 18.6 s, 117 MB | 16.7 s, 0.62 GB | 21.4 s, 6 MB |
| `fastq`, the HiFi BAM | 35.9 s, 356 MB | 43.4 s, 3.47 GB | 116 s, 7 MB |
| `fastq`, the Hi-C BAM | 35.6 s, 190 MB | 36.6 s, 1.94 GB | 124 s, 6 MB |

The three tools' outputs were the same bytes. mmst's `flagstat` used about the same CPU time as samtools' on HiFi and a tenth more on Hi-C. 0.2.1 took 1.9 times samtools' time on the HiFi BAM and 2.8 times on Hi-C; 0.2.3 inflated with zflate rather than zlib-rs, 28% and 13% less time.

samtools decodes both mmst files identically to the originals. mmst uses about a third more CPU time than samtools on Hi-C, and about the same on PacBio.

On 18 other Hi-C CRAMs read cold, `flagstat` ran at a median 750 MB/s against samtools' 185 MB/s. The two SAM and FASTQ runs were piped through `md5sum`, which probably limits both tools. Single-threaded `view` of 400,000 Hi-C records takes 0.55 s, against samtools' 1.07 s.

License: MIT.
