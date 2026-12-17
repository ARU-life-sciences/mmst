# Performance

Every run behind the README's Performance table, with its conditions. The scripts are in `dev/`.

## Reading CRAM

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

On 18 other Hi-C CRAMs read cold, `flagstat` ran at a median 750 MB/s against samtools' 185 MB/s. The two SAM and FASTQ runs were piped through `md5sum`, which probably limits both tools. Single-threaded `view` of 400,000 Hi-C records takes 0.55 s, against samtools' 1.07 s.

## Writing CRAM

Writing CRAM 3.1 (`view -o`, samtools `view -C --output-fmt-option version=3.1`), whole ToL CRAMs, 16 threads:

| | mmst | samtools |
|---|---|---|
| Hi-C CRAM (433M reads) | 296 s, 0.55 GB memory, 9.39 GB file | 333 s, 1.66 GB, 9.10 GB |
| PacBio CRAM (8.8M reads) | 139 s, 3.69 GB file | 166 s, 3.60 GB |

samtools decodes both mmst files identically to the originals. mmst uses about a third more CPU time than samtools on Hi-C, and about the same on PacBio.

## Writing BAM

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

## CRAMs in query order

CRAMs in query order, written by mmat (multi-reference slices throughout), `view` to SAM, 6 threads:

| | mmst | samtools |
|---|---|---|
| Pieris pair (271k alignments, 0.3 Gb reference) | 1.1 s, 0.73 GB memory | 1.7 s, 0.67 GB |
| Pieris napi pair (578k alignments) | 2.1 s, 1.32 GB | 2.9 s, 1.12 GB |
| bat pair (1.2M alignments, 2.2 Gb reference) | 8.8 s, 3.38 GB | 8.1 s, 3.16 GB |

0.2.6 took 807 s on the first: it reloaded whole chromosomes for nearly every read.

## Indexing a BAM

Indexing a BAM, the same threads for each tool (samtools 1.20 built natively; single runs on busy job nodes, the HiFi BAM's the median of two; each samtools run came first, so its file was less cached):

| | mmst | 0.3.0 | samtools |
|---|---|---|---|
| `index`, sorted Hi-C BAM (70 GB), 4 threads | 114 s, 116 MB memory | 103 s, 0.90 GB | 128 s, 60 MB |
| `index -c`, the same | 144 s, 130 MB | 143 s, 0.50 GB | 130 s, 56 MB |
| `index`, raw HiFi BAM (9 GB), 8 threads | 13.3 s, 0.18 GB | 11.6 s, 0.61 GB | 16.1 s, 6 MB |

Up to 0.3.0 mmst's BAM reader inflated 4 MB batches of blocks and handed each on whole, 12 to 14 MB of records, and commands keep a few per thread in flight; it now reads batches of 128 KB (BM-01). On busy nodes that took 3 to 20% more time than 0.3.0's batches on cached files, and 5 to 30% on a cold `flagstat` of the 70 GB BAM (100 to 131 s against 91 to 106 s, four runs); on a quiet machine, less. Fewer batches in flight, or bigger ones, were no faster; 32 per thread rather than 8 recovered about half the time with 2.5 times the memory.

## Reading BAM

BAM `flagstat` and `fastq` (to `/dev/null`), 8 threads, files cached, the median of six runs alternating with 0.3.0 (samtools three) on a busy job node (`dev/bam-time.sh`; load 130 to 150):

| | mmst | 0.3.0 | samtools |
|---|---|---|---|
| `flagstat`, raw HiFi BAM (9 GB; 41 GB inflated) | 12.8 s, 165 MB | 11.4 s, 0.66 GB | 16.7 s, 6 MB |
| `flagstat`, Hi-C BAM, two chromosomes (about 12 GB) | 18.6 s, 117 MB | 16.7 s, 0.62 GB | 21.4 s, 6 MB |
| `fastq`, the HiFi BAM | 35.9 s, 356 MB | 43.4 s, 3.47 GB | 116 s, 7 MB |
| `fastq`, the Hi-C BAM | 35.6 s, 190 MB | 36.6 s, 1.94 GB | 124 s, 6 MB |

The three tools' outputs were the same bytes. mmst's `flagstat` used about the same CPU time as samtools' on HiFi and a tenth more on Hi-C. 0.2.1 took 1.9 times samtools' time on the HiFi BAM and 2.8 times on Hi-C; 0.2.3 inflated with zflate rather than zlib-rs, 28% and 13% less time.
