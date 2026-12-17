# The mmst library

The README's Library section has two short examples: reading records, and converting a file to CRAM.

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
