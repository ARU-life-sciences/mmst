# mmst

A minimal SAM/BAM/CRAM toolkit in pure Rust that decodes only the fields you need.

CRAM is columnar: each field (flags, positions, mapping quality, names, bases, qualities, tags) is its own data series, usually in its own compressed block. mmst decodes the series you ask for, plus those it cannot skip. Those are the series in the shared core bit-stream, and series sharing a block with a wanted one (the same rule as htslib's `cram_dependent_data_series`). Blocks nothing reads are never decompressed. Reading positions and mates from a Hi-C CRAM therefore never touches names or qualities.

```sh
cargo add mmst        # the library: mmst = "0.1"
cargo install mmst    # the mmst command
```

## Supports

| | |
|---|---|
| Formats | CRAM 3.0 and 3.1 |
| Encodings | all CRAM 3.0 encodings |
| Block codecs | raw, gzip, bzip2, rANS 4x8 (order 0/1), rANS Nx16 (all flag combinations) |
| Fields | flags, reference, position, MAPQ, mate fields (detached and attached mates), tags by name, bases of unmapped reads |

Backends are pure Rust: zlib-rs and libbz2-rs-sys.

Not yet supported:
- the CRAM 3.1 arithmetic coder (samtools' "archive" profile), lzma, tok3 and fqzcomp. Their blocks are only an error if a wanted series is in them, and names and qualities are skipped anyway;
- reconstructing the bases of mapped reads, which needs the reference;
- BAM.

## Library

```rust,no_run
use mmst::{Want, cram::decode_slice};

let mut r = mmst::open_cram("sample.cram")?;
let want = Want { mapq: true, mate: true, tags: vec![*b"SA"], ..Default::default() };
while let Some(c) = r.next_container()? {
    let (ch, slices) = c.parse()?;
    for s in &slices {
        for rec in decode_slice(&ch, s, &want)? {
            let chrom = r.header.refs.get(rec.ref_id.max(0) as usize).map(|x| x.0.as_str());
            println!("{chrom:?} {} {} {:?}", rec.pos, rec.mapq, rec.tag(b"SA"));
        }
    }
}
# Ok::<(), mmst::Error>(())
```

For speed, `par::for_each_container` decodes and processes containers on rayon's pool, with a reader thread ahead, and returns results in file order. `par::for_each_container_unordered` drops the ordering and the batch barriers, for when order does not matter. `hic::contacts` streams Hi-C contacts:
- **paired files:** read pairs (primary, mapped, counted once from read 1), filtered on duplicates and MAPQ (including the mate's `MQ:i`);
- **read-1-only files:** chimeric `SA:Z` alignments.

## Command line

```sh
mmst view FILE.cram [-n N]        # flag, ref, pos, mapq, mate ref, mate pos, tlen, SA, MQ (TSV)
mmst contacts FILE.cram [-q 10] [-j 16] [--keep-dup] [--no-chimeric] [--summary]
mmst blocks FILE.cram [-c N]      # compression method and bytes per block content id
```

## Validation and speed

**Agreement with samtools:** `view` output matches `samtools view` on Tree of Life Hi-C CRAMs from every pipeline generation (Arima; read-1-only readmapping; 2026 interleaved with attached mates).
- Flag, reference, position, MAPQ, mate fields, `SA:Z` and `MQ:i` all agree on 1.59M records.
- Template length also agrees, except for attached mates: CRAM does not store it for them, and mmst does not compute it.
- CRAM 3.1 files written by samtools in the normal and small profiles decode identically to samtools.
- rANS Nx16 passes noodles' test vectors.

**Speed:** `mmst contacts` reads the 13 GB *Arabidopsis* Hi-C CRAM (459M records) in 16 s on 16 threads, using under 200 MB.

License: MIT.
