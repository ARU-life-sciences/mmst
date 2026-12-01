# Changelog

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
