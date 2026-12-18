# mmst

mmst is a command-line tool and Rust library that reads CRAM, BAM and SAM files. It writes SAM,
BAM, CRAM, FASTQ, indexes and summary tables. Where samtools 1.20 has the same command, the output
is byte-identical to samtools', apart from mmst's provenance record. mmst decodes only the fields a
command needs: `flagstat` reads about 4% of a Hi-C CRAM. On whole CRAMs, `flagstat` and `idxstats`
run 3 to 5 times faster than samtools.

## Install

```sh
cargo install mmst     # the mmst command
cargo add mmst         # the library
```

Binaries for Linux x86_64 and macOS (Apple silicon and Intel) are on the
[releases page](https://github.com/ARU-life-sciences/mmst/releases). There is no Windows build.
Building needs Rust 1.91 or later and a C compiler: libdeflate, which writes BGZF, is built from C.

## Usage

```sh
mmst flagstat aln.cram                                  # samtools flagstat, from a few % of the file
mmst view aln.cram chr2:1,000,000-1,100,000 -T ref.fa   # SAM records in a region (through aln.cram.crai)
mmst view aln.bam -T ref.fa -o aln.cram --write-index   # BAM to CRAM 3.1, with aln.cram.crai
mmst view aln.cram -T ref.fa -o aln.bam --write-index   # CRAM to BAM, with aln.bam.csi
mmst index aln.bam                                      # aln.bam.bai
mmst fastq hic.cram -T ref.fa -1 R1.fq.gz -2 R2.fq.gz    # read pairs back to gzipped FASTQ
mmst depth aln.cram -w 100000 > depth.bed               # aligned bases and mean depth in 100 kb windows
mmst contacts hic.cram > contacts.tsv                   # Hi-C contacts from pairs and chimeric reads
```

| Command | What it does | Output as |
|---|---|---|
| `view` | records as SAM; with `-o`, CRAM (3.1 or 3.0) or BAM; `-c` counts | `samtools view` |
| `flagstat` | counts by flag | `samtools flagstat` |
| `idxstats` | mapped and unmapped reads per reference, without an index | `samtools idxstats` |
| `depth` | aligned bases and mean depth in windows, as BED | sums as `samtools bedcov -j` |
| `fastq` | reads as FASTQ, optionally split into read 1 and read 2, and gzipped | `samtools fastq` |
| `index` | the `.crai` of a CRAM; the `.bai`, or `.csi` with `-c`, of a BAM | `samtools index` |
| `tabix` | indexes and queries sorted, BGZF-compressed VCF, BED, GFF or SAM | `tabix` |
| `contacts` | Hi-C contacts from read pairs and chimeric `SA:Z` alignments (CRAM only) | |
| `blocks` | codec and bytes of each kind of block in a CRAM file | |

Input files may be CRAM, BAM or SAM (plain or gzip). Regions use htslib's syntax and need an index
(`.crai`, `.bai` or `.csi`). Mapped reads in CRAM need the reference (`-T`) for their bases, unless
the file embeds it. A FASTA with a `.fai` (plain or BGZF) is read in place; any other is loaded into
memory. `-j` sets the threads (default: all cores). `mmst help COMMAND` gives each command's
options; [docs/commands.md](docs/commands.md) has the main ones in one table.

### Library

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

Mapped reads' bases in CRAM need the reference (`records_with` and a `Context`; without it,
decoding them is an error). Convert anything to CRAM in one call:

```rust,no_run
let fasta = mmst::Fasta::open("ref.fa.gz")?;
let (n, index) = mmst::write::convert("aln.bam", "aln.cram", Some(&fasta), &Default::default())?;
index.write("aln.cram.crai")?;
# Ok::<(), mmst::Error>(())
```

API docs and a cookbook: [docs.rs/mmst](https://docs.rs/mmst). [docs/library.md](docs/library.md)
lists the modules.

## Output

| Command | Output |
|---|---|
| `view` | SAM records (`-h` adds the header, `-H` prints only the header); with `-o`, CRAM or BAM, chosen by samtools view's rules |
| `flagstat`, `idxstats` | samtools' lines |
| `depth` | BED: reference, window start (0-based), window end, aligned bases, mean depth |
| `fastq` | reads as sequenced (reverse-strand reads reverse-complemented); `/1` and `/2` on names unless `-n`; `.gz` and `.bgz` files are BGZF |
| `contacts` | TSV `ref1 pos1 ref2 pos2`, each position the 1-based leftmost aligned base of one end; counts on standard error |
| `blocks` | TSV with a header: `type content_id method blocks bytes raw_bytes` |
| `index`, `tabix` | `FILE.cram.crai`, `FILE.bam.bai` or `.csi`, `FILE.gz.tbi` or `.csi` |

**Provenance.** SAM, BAM and CRAM headers get an `@PG` line for mmst, where samtools puts its own,
and an `@CO mm {...}` line with the full record: version, git commit, command line, and each input
with a fingerprint. Tables start with a `#mm {...}` line when written to a file, never in a pipe.
FASTQ and indexes get none. `--no-provenance` or `MM_NO_PROVENANCE=1` turns it off (`view` also
takes samtools' `--no-PG`); output is then byte-identical to samtools with `--no-PG`.

**Standard error** has the run log, as in every mm* tool: a start line, steps, progress for runs
over 2 seconds, and a summary with wall time, CPU time and peak memory. `--quiet` keeps only
warnings and errors (`-q` is samtools' MAPQ filter), `-v` and `-vv` add detail, and `--log FILE`
keeps everything. Standard output is the same whatever the log does.

```text
$ mmst view aln.bam -T ref.fa -o aln.cram --write-index -j 8
mmst 0.3.1 view · started 2026-12-17 18:30:57 UTC · 8 threads · aln.bam (61.6 kB), ref.fa (10.2 kB)
mmst [0:00:00] writing aln.cram (CRAM 3.1)
mmst [0:00:00] wrote 521 records to aln.cram (36.5 kB)
mmst [0:00:00] wrote aln.cram.crai
mmst done in 0.0s · CPU 0.0s · peak memory 6.3 MB
```

## Performance

| Task (data) | Threads | mmst | samtools 1.20 |
|---|---|---|---|
| `flagstat`, Hi-C CRAM (10 GB) | 4 | 16 s | 54 s |
| `idxstats`, Hi-C CRAM (10 GB) | 4 | 10 s | 50 s |
| `flagstat`, PacBio CRAM (3.9 GB) | 4 | 3.4 s, 14 MB | 11 s, 556 MB |
| `fastq -1 R1.fq.gz -2 R2.fq.gz`, raw Hi-C CRAM (3.7 GB) | 16 | 27 s | 78 s |
| `view` to SAM, PacBio CRAM (8.8M reads) | 4 | 461 s | 488 s |
| CRAM 3.1 written from a Hi-C CRAM (433M reads) | 16 | 296 s, 0.55 GB | 333 s, 1.66 GB |
| BAM written from a Hi-C CRAM (4.4 GB; 9.19 GB of BAM) | 8 | 147 s, 0.32 GB | 167 s, 0.50 GB |
| `index`, sorted Hi-C BAM (70 GB) | 4 | 114 s, 116 MB | 128 s, 60 MB |
| `index -c`, the same BAM | 4 | 144 s, 130 MB | 130 s, 56 MB |
| `fastq`, raw HiFi BAM (9 GB) | 8 | 35.9 s, 356 MB | 116 s, 7 MB |

The data are whole Tree of Life (ToL) files on compute nodes, with the same threads for both
tools. [docs/performance.md](docs/performance.md) has each run's conditions (cold or cached files,
single runs or medians); the scripts are in `dev/`. Outputs match samtools 1.20's byte for byte
(without either tool's `@PG`) on the test suite, whole ToL files and 651 of 801 hts-specs test runs
([docs/validation.md](docs/validation.md)).

## Limitations

- Reading CRAM: every codec but lzma.
- Writing CRAM: rANS Nx16, the name tokeniser and gzip (bzip2 too at high levels), not fqzcomp or
  arith (samtools' "small" and "archive" profiles). A Hi-C CRAM came out 3% smaller than samtools',
  HiFi reads 39% bigger (rANS on their bases, where samtools uses gzip).
- No reference lookup by `@SQ M5` (htslib's `REF_PATH`, `REF_CACHE`): give `-T`.
- Input is a file: standard input (`-`) is not read.
- `contacts` and `blocks` need CRAM.
- `idxstats` reads the whole file, not the index.
- `.csi` and `.tbi` indexes have htslib's content but not its compressed bytes (the `.bai` is
  byte-identical).
- Some malformed input that samtools only warns about stops mmst with an error.

## More

- **Running fastest.** `mmst help performance`: threads in batch jobs, references, compressed
  output, network file systems. On local disks, `MMST_MIN_SKIP=65536` also skips short unread parts
  of a CRAM (default 1 MiB).
- **How it works.** [docs/how-it-works.md](docs/how-it-works.md): which CRAM data series mmst
  decodes and which it skips on disk, and every format, codec and encoding it supports.
- **All documentation:** [docs/README.md](docs/README.md).

## Citation and related tools

mmst has no paper: cite the repository and the version used.

- [samtools and htslib](https://www.htslib.org): mmst matches samtools 1.20's output. Danecek et
  al. (2021), Twelve years of SAMtools and BCFtools, *GigaScience* 10:giab008,
  [doi:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008).
- CRAM 3.1: Bonfield (2022), *Bioinformatics* 38:1497,
  [doi:10.1093/bioinformatics/btac010](https://doi.org/10.1093/bioinformatics/btac010). The
  specifications and test files: [hts-specs](https://github.com/samtools/hts-specs).
- [mm-io](https://github.com/ARU-life-sciences/mmio): the provenance record, run log and BGZF
  writer shared by the mm* tools.
- [zflate](https://crates.io/crates/zflate) (a Rust port of libdeflate) and
  [zlib-rs](https://github.com/trifectatechfoundation/zlib-rs) inflate BGZF and gzip blocks.
- [mmat](https://github.com/ARU-life-sciences/mmat) writes CRAMs in query order, which mmst reads.

## Licence

MIT ([LICENSE](LICENSE)). Binaries include [libdeflate](https://github.com/ebiggers/libdeflate)
(MIT), built from C.
