# How mmst reads CRAM, and what it supports

## Decoding only the fields asked for

CRAM is columnar: each field (flags, positions, mapping quality, names, bases, qualities, tags) is its own data series, usually in its own compressed block. mmst decodes the series asked for, plus those it cannot skip (series in the shared core bit stream, and series sharing a block with a wanted one, as htslib's `cram_dependent_data_series`). Blocks nothing reads are never decompressed, and for files they are not even read from disk: `mmst flagstat` reads about 4% of a Hi-C CRAM.

Asked for everything, mmst gives the records samtools gives, byte for byte: names, CIGAR, bases rebuilt from the reference, qualities, tags, regenerated MD/NM and template lengths.

## Formats, codecs and references

| | |
|---|---|
| Formats | reading CRAM 3.0 and 3.1 (every samtools profile: fast, normal, small, archive), BAM, SAM; writing CRAM 3.1 (rANS Nx16, name tokeniser, gzip) and 3.0, and BAM |
| Block codecs | raw, gzip, bzip2, rANS 4x8, rANS Nx16, arith, fqzcomp, tok3 (not lzma) |
| Encodings | all CRAM 3.0 encodings |
| Fields | everything in SAM, plus MD/NM regenerated as htslib does |
| References | FASTA (plain or BGZF with `.fai`, or in memory), embedded references, or your own `Reference` |

Reading is pure Rust: zflate (a port of libdeflate) for BGZF and CRAM gzip blocks, zlib-rs for other gzip, and libbz2-rs-sys. Writing BGZF (BAM, `fastq`'s `.gz` outputs, `.crai`, `.csi`, `.tbi`) uses libdeflate, built from C, through the mm* tools' shared writer in mm-io; CRAM's gzip blocks are compressed with zlib-rs. Writing fqzcomp or arith (samtools' "small" and "archive" profiles) is not supported.
