# mmst

A minimal SAM/BAM/CRAM toolkit in pure Rust: decode only the fields you need.

Version 0.1 reads CRAM 3.0. It handles raw, gzip and rANS 4x8 blocks and every CRAM 3.0 encoding. A record walk decodes only the requested data series. It also decodes any series that cannot be skipped: those in the shared core bit-stream, and those sharing an external block with a requested series. Blocks nothing reads are never decompressed. Read names, bases and qualities are skipped this way when they are not asked for.

It was built for Hi-C contacts in [cdet](../cdet). On the 13 GB Arabidopsis Tree of Life Hi-C CRAM (459M records), `mmst contacts` reads every record in 36 s with 16 threads and under 100 MB of memory.

```
mmst view FILE.cram [-n N]        flag, ref, pos, mapq, mate ref, mate pos, tlen, SA, MQ (TSV)
mmst contacts FILE.cram [-q 10] [-j 16] [--keep-dup] [--no-chimeric] [--summary]
mmst blocks FILE.cram [-c N]      compression method and bytes per block content id
```

Contacts come from read pairs: primary records, counted once from read 1. Read-1-only files (Tree of Life readmapping 2022 to mid-2025, `bwa-mem2 -p` with two FASTQs) have no pairs, so for those the contacts come from chimeric `SA:Z` alignments.

## Testing

`view` output was compared with `samtools view` on four 40-container subsets of Tree of Life Hi-C CRAMs, one from each pipeline generation (Arima; read-1-only readmapping; 2026 interleaved with attached mates). Flag, reference, position, MAPQ, mate reference, mate position, `SA:Z` and `MQ:i` match for all 1.59M records. TLEN matches for detached mates. For attached mates CRAM does not store it, and mmst does not compute it.

## Not yet

rANS-Nx16, arithmetic coding, tok3 and fqzcomp (CRAM 3.1); bzip2 and lzma blocks; sequence and quality reconstruction (needs the reference); BAM.
