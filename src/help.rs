//! Help text for the command line: an overview, one page per command and a
//! page on speed. Each command's options are listed in [`spec`], which the
//! parser checks arguments against.

pub const OVERVIEW: &str = concat!(
    "mmst ",
    env!("CARGO_PKG_VERSION"),
    ": my minimal SAM/BAM/CRAM toolkit

Reads CRAM (3.0, 3.1), BAM and SAM (plain or gzip); writes SAM, BAM, FASTQ
and CRAM. Where samtools has the same command, the output is byte-identical to
samtools 1.20's, apart from the provenance record (below). Each command
decodes only the fields it needs, and skips on disk the parts of a CRAM file
it does not need.

Usage: mmst COMMAND FILE [options]

Commands:
  view       records as SAM, or converted to CRAM or BAM with -o (samtools view)
  flagstat   counts by flag                                  (samtools flagstat)
  idxstats   mapped and unmapped reads per reference         (samtools idxstats)
  depth      aligned bases and mean depth in windows, as BED
  fastq      reads as FASTQ, optionally gzipped and split    (samtools fastq)
  index      BAM (.bai, .csi) and CRAM (.crai) indexes       (samtools index)
  tabix      index and query BGZF-compressed VCF, BED, GFF   (tabix)
  contacts   Hi-C contacts from aligned pairs or chimeric reads
  blocks     codec and size of each kind of block in a CRAM file

Examples:
  mmst flagstat aln.cram
  mmst view aln.cram chr2:1,000,000-1,100,000 -T ref.fa | less -S
  mmst fastq reads.bam -o reads.fq.gz
  mmst view aln.bam -T ref.fa -o aln.cram --write-index

Provenance (as all mm* tools): SAM and CRAM headers get an @PG line for mmst
and an '@CO mm {...}' line with the full record (version, git commit, command
line, inputs with fingerprints); tables written to a file (not a pipe) start
with '#mm {...}'. FASTQ and indexes get none. --no-provenance, or
MM_NO_PROVENANCE=1, leaves it out; view also takes samtools' --no-PG.

Run log (as all mm* tools), on standard error: a start line (command,
threads, inputs and their sizes), steps, progress through the input, and a
summary with wall time, CPU time and peak memory. Every command takes:
  -v, -vv       also details; also debug lines
  --quiet       warnings and errors only (-q is samtools' MAPQ filter)
  --log FILE    everything, with times, into FILE (after the provenance record)
MM_LOG=quiet|verbose|debug sets the level when there is no flag, and
MM_PROGRESS=never turns progress off.

More:
  mmst help COMMAND        options, output and examples (or: mmst COMMAND --help)
  mmst help performance    how to make mmst run fastest
  mmst --version"
);

const VIEW: &str = "mmst view: records as SAM, or converted to CRAM or BAM

Usage:
  mmst view FILE [REGION...] [options]          SAM on standard output
  mmst view FILE -o OUT.cram [options]          a CRAM file
  mmst view FILE -o OUT.bam [options]           a BAM file

FILE is CRAM, BAM or SAM (plain or gzip). SAM lines are those samtools view
prints; without -h or -H, only records.

Regions (with an index: FILE.cram.crai, or FILE.bam.csi or FILE.bam.bai as
samtools looks for them; make one with 'mmst index'):
  chr             a whole sequence
  chr:FROM-TO     1-based and inclusive; commas and k/M/G allowed
                  (chr1:1,000,000-2,000,000, chr1:1.5M-2M)
  chr:FROM        from FROM to the end
  chr:-TO         from the start to TO
  {name}:FROM-TO  for names with ':' in them
  '*'             unmapped reads without a position (quote it in the shell)
  .               the whole file
Records overlapping each region are printed, region by region, in file order,
so a record in two regions is printed twice. As samtools, a region that is
invalid or names no sequence is skipped with a warning.

Options:
  -T REF.fa       reference FASTA (plain or BGZF with a .fai, or gzip). CRAM
                  stores the bases of mapped reads as differences from the
                  reference, so they cannot be printed without it (unless the
                  file embeds it); mmst stops with an error rather than print
                  '=' for them. Also needed to write CRAM with mapped reads.
  -h              print the header too (as samtools; help is --help here)
  -H              print the header only
  -c              print only the number of records kept (to OUT with -o)
  -f FLAGS        keep records with all of FLAGS set (decimal, or hex with 0x)
  -F FLAGS        drop records with any of FLAGS set
  -q MAPQ         keep records with mapping quality at least MAPQ
  -n N            stop after N records
  -j N            threads (default: all cores)
  --no-PG, --no-provenance
                  no @PG or '@CO mm' line for mmst in the header (it goes
                  into pipes too, as samtools' @PG does)
  --provenance-full
                  fingerprint whole input files in the record (default: the
                  size and the first and last MiB)

Writing CRAM:
  -o OUT.cram     write CRAM instead of SAM (regions, -f, -F, -q and -n
                  still apply)
  --write-index   also write OUT.cram.crai (-o OUT.cram##idx##NAME names it
                  NAME, as in samtools)
  --cram-version V
                  3.1 (default, as samtools 1.22 and later) or 3.0, for
                  older readers
  -l LEVEL        1-9 (default 5): the gzip level tried alongside rANS; from
                  7 (CRAM 3.0: from 5), bzip2 is tried too (a few percent
                  smaller, slower)
  Records decode exactly as written, tags in their order, in containers of
  10,000 records or 5 million bases, whichever comes first (samtools'
  defaults). A whole CRAM file keeps its containers, and a whole SAM file
  has one per 4 MB of text; -f, -F and -q leave them smaller. The codecs
  for each kind of data are chosen on the first container and reused, so
  the file is the same whatever the number of threads.

Writing BAM:
  -o OUT.bam      write BAM (-f, -F, -q, -n, -H and regions still apply)
  --write-index   also write OUT.bam.csi, as samtools does; a .bai with
                  -o OUT.bam##idx##OUT.bam.bai. The records must be sorted by
                  position (mmst stops at the first out of order)
  -b              BAM; without -o, to standard output
  -u              uncompressed BAM, for a pipe into another tool
  -1              BAM at level 1: about twice as fast, 5-13% bigger
  -l LEVEL        libdeflate's level, 0-12 (default 7, which is what
                  samtools' default becomes in htslib, so the file is the
                  same size as samtools')
  -C              CRAM, as -o OUT.cram
  -O FMT[,level=N], --output-fmt FMT[,level=N]
                  sam, bam or cram; for BAM, N is a zlib level (0-9), as in
                  samtools
  The format is chosen as samtools view chooses it: -O, then -b or -C (the
  last given), then the extension of the -o file (.bam, .cram or .sam, in
  any case); other names get SAM, or BAM with -u or -1 (FASTQ and FASTA
  names, which samtools writes as such, are errors). The records are
  those samtools view -b writes, byte for byte, in blocks laid out as
  samtools lays them out, with the provenance record in the header as for
  SAM and CRAM. Blocks are compressed on all threads (-j), and the file is
  the same whatever the number of threads, and so is the index, which is
  samtools': the one 'samtools index' and 'mmst index' make of the file.

Examples:
  mmst view aln.cram -T ref.fa | head -5        the first records
  mmst view aln.cram -H                         the header
  mmst view aln.cram chr1:1-500000 -T ref.fa -q 20 -F 0x904
                                                primary mapped reads with MAPQ
                                                at least 20 in a region
  mmst view aln.cram '*' | wc -l                unplaced unmapped reads
  mmst view aln.bam chr2:1-100000 -c -F 0x904   primary mapped reads in a region
  mmst view aln.bam -T ref.fa -o aln.cram --write-index
                                                BAM to indexed CRAM 3.1
  mmst view hifi.bam -o hifi.cram               unaligned reads: no reference
  mmst view new.cram -T ref.fa -o old.cram --cram-version 3.0
  mmst view aln.cram -T ref.fa -o aln.bam       CRAM to BAM, as samtools view -b
  mmst view aln.cram -T ref.fa -o aln.bam##idx##aln.bam.bai --write-index
                                                CRAM to BAM with a .bai
  mmst view aln.bam chr2:1-5000000 -o part.bam  a region of an indexed BAM, as BAM
  mmst view aln.cram chr2 chr5:1-1M -T ref.fa -o part.cram --write-index
                                                regions of a CRAM, as indexed CRAM
  mmst view aln.cram chr1 -T ref.fa -u | samtools sort -o chr1.bam
                                                uncompressed BAM into a pipe

Speed: printing SAM is usually limited by what reads it; use a region or -n
to look at part of a file. See 'mmst help performance'.";

const FLAGSTAT: &str = "mmst flagstat: counts by flag, as samtools flagstat

Usage: mmst flagstat FILE [-j N]

Prints the lines samtools flagstat prints, with QC-passed and QC-failed
counts. Only flags, reference IDs, mapping qualities and mate references are
decoded, so from a CRAM file mmst reads a few percent of the bytes (about 4%
of a Hi-C CRAM).

Options:
  -j N    threads (default: all cores)
  --no-provenance     no '#mm' first line (written only when the output is a file)
  --provenance-full   fingerprint whole input files in it

Examples:
  mmst flagstat aln.cram
  mmst flagstat aln.bam -j 8
  for f in *.cram; do echo \"$f $(mmst flagstat $f | head -1)\"; done";

const IDXSTATS: &str = "mmst idxstats: reads per reference, as samtools idxstats

Usage: mmst idxstats FILE [-j N]

Columns: reference name, length, mapped reads, unmapped reads; a last line,
'*', counts reads without a reference. mmst counts by reading the file, so no
index is needed (samtools needs one), and only flags and reference IDs are
decoded.

Options:
  -j N    threads (default: all cores)
  --no-provenance     no '#mm' first line (written only when the output is a file)
  --provenance-full   fingerprint whole input files in it

Examples:
  mmst idxstats aln.cram
  mmst idxstats aln.cram | sort -k3,3nr | head    sequences with most mapped reads";

const DEPTH: &str = "mmst depth: aligned bases and mean depth in windows (BED)

Usage: mmst depth FILE [-w WINDOW] [-Q MAPQ] [-F FLAGS] [-j N]

Columns: reference, window start (0-based), window end, aligned bases, mean
depth (aligned bases / window length). Aligned bases are reference bases
under M, = and X operations, as samtools bedcov -j counts them: deletions
and skipped regions do not count. No reference is needed, and bases and
qualities are never decoded.

Options:
  -w WINDOW   window size in bp (default 10000)
  -Q MAPQ     minimum mapping quality (default 0)
  -F FLAGS    skip reads with any of FLAGS (default 0x704: unmapped,
              secondary, QC-failed, duplicate)
  -j N        threads (default: all cores)
  --no-provenance     no '#mm' first line (written only when the output is a file)
  --provenance-full   fingerprint whole input files in it

Examples:
  mmst depth aln.cram -w 100000 > depth.bed
  mmst depth aln.cram -Q 10 -F 0xF04 | awk '$5 < 5'
                                windows under 5x, without supplementary
                                alignments or reads with MAPQ under 10";

const FASTQ: &str = "mmst fastq: reads as FASTQ, as samtools fastq

Usage:
  mmst fastq FILE [-o OUT] [options]                 all reads to one output
  mmst fastq FILE -1 R1 -2 R2 [-0 OTHER] [options]   reads 1 and 2 apart

Reads aligned to the reverse strand are reverse-complemented, and their
qualities reversed, so reads come out as sequenced. Secondary and
supplementary records are skipped (-F 0x900), so each read appears once.

Options:
  -T REF.fa   reference, needed for mapped reads in CRAM (their bases are
              stored as differences from it)
  -o OUT      output file (default, or '-': standard output)
  -1 R1       read 1 (flag 0x40) to R1
  -2 R2       read 2 (flag 0x80) to R2
  -0 OTHER    with -1/-2: the other reads (neither flag, or both) to OTHER;
              without -0 they are dropped, as samtools does
  -n          no /1 or /2 on read names
  -N          with -1/-2: add /1 and /2 (left off by default there, as
              samtools does)
  -F FLAGS    skip records with any of FLAGS (default 0x900)
  -l LEVEL    compression level of .gz/.bgz outputs, libdeflate's 0-12 (default 1,
              as samtools fastq)
  -j N        threads (default: all cores)

Outputs whose names end in .gz or .bgz are written as BGZF (any gzip reader
reads it, and it can be indexed), compressed on all threads: much faster than
piping into gzip.

Examples:
  mmst fastq hifi.bam -o hifi.fq.gz                    raw HiFi BAM to gzipped FASTQ
  mmst fastq hic.cram -T ref.fa -1 R1.fq.gz -2 R2.fq.gz
                                                       pairs back into two files
  mmst fastq aln.cram -T ref.fa -F 0x904 | head -8     primary mapped reads only
  mmst fastq reads.cram -n | wc -l";

const INDEX: &str = "mmst index: the index of a BAM (.bai, .csi) or CRAM (.crai) file, as samtools index

Usage:
  mmst index FILE.cram [-o OUT.crai] [-j N]
  mmst index FILE.bam [-c] [-m INT] [-o OUT] [-j N]

Writes FILE.cram.crai (or OUT.crai), the same file samtools index writes. It
lists each slice's reference span and where it is in the file, so that
'mmst view FILE.cram REGION' (and samtools) read only the containers a region
needs. The CRAM file should be sorted by coordinate.

For BAM it writes FILE.bam.bai, or with -c FILE.bam.csi: the files samtools
index 1.20 writes (the .bai byte for byte; the .csi with the same content,
compressed by another deflate). The BAM file must be sorted by coordinate;
as samtools, mmst stops at the first record out of order. A .bai holds
positions up to 512 Mb (2^29); longer sequences need a .csi. The file is
read and parsed on all threads.

Options:
  -o OUT       where to write the index (default FILE.cram.crai, FILE.bam.bai
               or FILE.bam.csi); 'mmst index IN.bam OUT.bai' also works
  -b           BAM: a .bai (the default)
  -c           BAM: a .csi
  -m INT       BAM: a .csi whose smallest bins are 2^INT bases (default 14)
  -j N         threads (default: all cores)

Examples:
  mmst index aln.cram
  mmst index aln.cram && mmst view aln.cram chrX:1-1000000 -T ref.fa | wc -l
  mmst index aln.bam && mmst view aln.bam chrX:1-1000000 | wc -l
  mmst index big_genome.bam -c";

const TABIX: &str = "mmst tabix: index and query BGZF-compressed text, as tabix

Usage:
  mmst tabix FILE.gz [-p PRESET] [options]       index: FILE.gz.tbi (or .csi)
  mmst tabix FILE.gz REGION... [-h]              the lines of each region
  mmst tabix FILE.gz -l                          the sequences in the index

FILE.gz is text sorted by sequence and position (VCF, BED, GFF, GTF, SAM or
any tab-separated table), compressed with bgzip; plain gzip cannot be
indexed. The index is the one tabix 1.20 writes (the same content,
compressed by another deflate), and lines are printed as tabix prints them.
As tabix, lines that do not parse are skipped with a warning when indexing,
and lines out of order stop it.

Indexing:
  -p PRESET       gff (default), bed, sam, vcf or gaf; without -p and the
                  options below, chosen by name (.gff.gz, .bed.gz, .sam.gz,
                  .vcf.gz, .gaf.gz) or by a ##fileformat=VCF first line
  -s COL          sequence name column (1-based)
  -b COL          start column
  -e COL          end column (0: none, the end is the start)
  -0              starts are 0-based, as BED
  -c CHAR         lines starting with CHAR are headers (default #)
  -S N            skip the first N lines
  -C              write FILE.gz.csi instead (for sequences over 512 Mb)
  -m INT          a .csi whose smallest bins are 2^INT bases (default 14)
  -f              overwrite an index that is newer than the file

Regions (chr, chr:FROM-TO, chr:FROM, as for view; '.' is the whole file):
  -h              print the header lines first
  -H              print only the header lines
  -R FILE         also the regions in FILE (BED if named .bed, .bed.gz or
                  .bed.bgz; else chr, chr POS or chr FROM TO, 1-based), first
  -T FILE         only lines overlapping the regions in FILE
  --separate-regions
                  print '#REGION' before each region's lines
  -l              list the sequences, in index order

  -j N            threads for inflating while indexing (default: all cores)

Examples:
  mmst tabix calls.vcf.gz && mmst tabix calls.vcf.gz chr1:1-1000000 | wc -l
  mmst tabix genes.gff3.gz -p gff -f
  mmst tabix peaks.bed.gz -C
  mmst tabix calls.vcf.gz -h chrX:2,000,000-2,100,000";

const CONTACTS: &str = "mmst contacts: Hi-C contacts from an aligned CRAM

Usage: mmst contacts FILE.cram [-q MAPQ] [--keep-dup] [--no-chimeric] [--summary] [-j N]

Output (TSV): ref1 pos1 ref2 pos2, one line per contact; positions are the
1-based leftmost aligned base of each end. Counts go to standard error.

Contacts come from read pairs (primary records with both mates mapped,
counted once, from read 1) and from chimeric reads (each SA:Z alignment of an
unpaired primary record gives one contact with it). ToL Hi-C CRAMs written
between 2022 and mid-2025 hold read 1 only, so in those, chimeric reads are
the only contacts. Only flags, positions, mapping qualities, mate fields and
the SA and MQ tags are decoded.

Options:
  -q MAPQ        minimum mapping quality of both ends (default 10; the mate's
                 is taken from its MQ:i tag when present)
  --keep-dup     keep reads flagged as duplicates
  --no-chimeric  pairs only
  --summary      counts only, no contacts
  -j N           threads (default: all cores)
  --no-provenance     no '#mm' first line (written only when the output is a file)
  --provenance-full   fingerprint whole input files in it

Examples:
  mmst contacts hic.cram > contacts.tsv
  mmst contacts hic.cram --summary
  mmst contacts hic.cram -q 30 | awk '$1 != $3' | wc -l    trans contacts, MAPQ 30";

const BLOCKS: &str = "mmst blocks: what a CRAM file is made of

Usage: mmst blocks FILE.cram [-c N]

One line per block type, content ID and codec: the number of blocks, and
their compressed and uncompressed bytes. Types: 1 compression header, 2 slice
header, 4 external data (one content ID per data series or tag; the IDs
depend on the program that wrote the file), 5 core bit stream.

Options:
  -c N    read only the first N containers
  --no-provenance     no '#mm' first line (written only when the output is a file)
  --provenance-full   fingerprint whole input files in it

Examples:
  mmst blocks aln.cram -c 10 | sort -k5,5nr | head      biggest parts of the first 10 containers
  mmst blocks aln.cram | awk 'NR > 1 {c += $5; r += $6} END {print r / c}'
                                                        overall compression ratio";

const PERFORMANCE: &str = "mmst help performance: making mmst run fastest

Ask for less.
  Commands decode only what they print. flagstat, idxstats, depth and contacts
  never need bases or qualities, which are most of a CRAM file, and skip them
  on disk: they read a few percent of the file. view and fastq decode
  everything. To look at part of a file, use a region (with an index) or -n
  rather than decoding all of it.

CRAM is the fastest input.
  BAM and SAM store whole records one after another, so every byte is read and
  decompressed whatever the command; CRAM stores each field apart. For a file
  you will read many times, converting it once pays off:
    mmst view in.bam -T ref.fa -o out.cram --write-index

Threads (-j).
  By default mmst uses every core it may run on. In a batch job, set -j to the
  cores requested (or set RAYON_NUM_THREADS), or mmst competes with other jobs
  on the node. More threads help until reading the file is the limit: from a
  cold network file system, one reader manages about 0.7-1 GB/s.

Reference (-T).
  Give it only when needed: to print the bases of mapped reads in CRAM (view,
  fastq) and to write CRAM with mapped reads. Index it (samtools faidx; bgzip
  it first if compressed): mmst then reads only the regions it needs. A FASTA
  compressed with plain gzip is read whole into memory first, which is slow
  for large genomes. A CRAM not sorted by position (in read-name or query
  order, as mmat writes) needs whole sequences: mmst keeps each one it loads,
  so memory grows up to the size of the reference, as with samtools.

Output.
  Write compressed FASTQ directly (-o reads.fq.gz): it is compressed on all
  threads, where '| gzip' uses one. -l 1 is fastest; -l 6 and up are smaller
  and slower. Text through a pipe tops out at about 1.3 GB/s, and a slow
  program at the other end sets the pace.

Writing CRAM.
  The default level (-l 5) balances size and speed; -l 7 to 9 also try bzip2,
  a few percent smaller and slower. On whole ToL CRAMs with 16 threads, mmst
  writes CRAM 3.1 faster than samtools: Hi-C 296 s against 333 s, PacBio 139 s
  against 166 s.

Network file systems.
  Skipped parts of a CRAM file are jumped over only when they are at least
  1 MiB long; shorter ones are read through, because seeking on Lustre or NFS
  is slow. On local disks a lower threshold can help: MMST_MIN_SKIP=65536.";

/// The page for a command or topic.
pub fn page(name: &str) -> Option<&'static str> {
    Some(match name {
        "view" => VIEW,
        "flagstat" => FLAGSTAT,
        "idxstats" => IDXSTATS,
        "depth" => DEPTH,
        "fastq" => FASTQ,
        "index" => INDEX,
        "contacts" => CONTACTS,
        "blocks" => BLOCKS,
        "tabix" => TABIX,
        "performance" | "speed" => PERFORMANCE,
        _ => return None,
    })
}

/// Options every command takes: the run log's, and --no-provenance (for fastq and index, which
/// write no record, it leaves the record out of the --log file).
pub const COMMON: &[(&str, bool)] = &[
    ("-v", false),
    ("-vv", false),
    ("--verbose", false),
    ("--quiet", false),
    ("--log", true),
    ("--no-provenance", false),
];

/// The run log's options, shown under every command's help page.
pub const RUN_LOG_OPTIONS: &str = "Run log (on standard error; see mmst --help):
  -v, -vv       also details; also debug lines
  --quiet       warnings and errors only, and the summary of a run that fails
  --log FILE    everything, with times, into FILE";

/// A command's options: (name, takes a value).
pub fn spec(cmd: &str) -> Option<&'static [(&'static str, bool)]> {
    Some(match cmd {
        "view" => &[
            ("-T", true),
            ("-h", false),
            ("-H", false),
            ("-c", false),
            ("-f", true),
            ("-F", true),
            ("-q", true),
            ("-n", true),
            ("-o", true),
            ("--write-index", false),
            ("--cram-version", true),
            ("-l", true),
            ("-b", false),
            ("-C", false),
            ("-u", false),
            ("-1", false),
            ("-O", true),
            ("--output-fmt", true),
            ("-j", true),
            ("--no-PG", false),
            ("--no-provenance", false),
            ("--provenance-full", false),
        ],
        "flagstat" | "idxstats" => &[("-j", true), ("--no-provenance", false), ("--provenance-full", false)],
        "depth" => &[("-w", true), ("-Q", true), ("-F", true), ("-j", true), ("--no-provenance", false), ("--provenance-full", false)],
        "fastq" => &[
            ("-T", true),
            ("-o", true),
            ("-1", true),
            ("-2", true),
            ("-0", true),
            ("-n", false),
            ("-N", false),
            ("-F", true),
            ("-l", true),
            ("-j", true),
        ],
        "index" => &[("-o", true), ("-b", false), ("-c", false), ("-m", true), ("-j", true)],
        "contacts" => &[
            ("-q", true),
            ("--keep-dup", false),
            ("--no-chimeric", false),
            ("--summary", false),
            ("-j", true),
            ("--no-provenance", false), ("--provenance-full", false),
        ],
        "blocks" => &[("-c", true), ("--no-provenance", false), ("--provenance-full", false)],
        "tabix" => &[
            ("-p", true), ("--preset", true),
            ("-s", true), ("--sequence", true),
            ("-b", true), ("--begin", true),
            ("-e", true), ("--end", true),
            ("-S", true), ("--skip-lines", true),
            ("-c", true), ("--comment", true),
            ("-0", false), ("--zero-based", false),
            ("-C", false), ("--csi", false),
            ("-m", true), ("--min-shift", true),
            ("-f", false), ("--force", false),
            ("-l", false), ("--list-chroms", false),
            ("-h", false), ("--print-header", false),
            ("-H", false), ("--only-header", false),
            ("-R", true), ("--regions", true),
            ("-T", true), ("--targets", true),
            ("--separate-regions", false),
            ("-j", true),
        ],
        _ => return None,
    })
}
