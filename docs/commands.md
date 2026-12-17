# mmst's commands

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

## Provenance and run log

**Provenance.** As the other mm* tools do (through [mm-io](https://github.com/ARU-life-sciences/mmio)), mmst records how each output was made. SAM, BAM and CRAM headers get an `@PG` line for mmst, where samtools puts its own, and an `@CO mm {...}` line with the full record: version, git commit, command line, and each input with a fingerprint. Tables (`flagstat`, `idxstats`, `depth`, `contacts`, `blocks`) start with a `#mm {...}` line when written to a file, never in a pipe. FASTQ and `.crai` get none. `--no-provenance` or `MM_NO_PROVENANCE=1` turns it off (`view` also takes samtools' `--no-PG`); output is then byte-identical to samtools with `--no-PG`.

**Run log.** Also as the other mm* tools, mmst says on standard error what it is doing: a start line (command, threads, inputs and their sizes), steps (`wrote 521 records to aln.cram (36.5 kB)`), progress through the input for runs longer than 2 seconds (redrawn on a terminal, a line every 30 s in a file such as an LSF log), and a summary with wall time, CPU time, cores used and peak memory, the figure to size a job's memory from. A failed run prints the summary, then the error. Every command takes `-v` or `-vv` (more detail), `--quiet` (warnings and errors only; `-q` stays samtools' MAPQ filter) and `--log FILE` (everything, with times, after the provenance record); `MM_LOG=quiet` sets the level for a whole pipeline. Standard output is the same whatever the log does.
