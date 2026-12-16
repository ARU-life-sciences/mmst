//! mmst command line: `view` (SAM), `contacts`, `blocks`.

use mmst::cram::Want;
use mmst::hic::{ContactOptions, contacts};
use std::collections::BTreeMap;
use mmio::log::{step, Unit};
use std::io::{BufWriter, Write};
use std::process::exit;

mod help;

fn die(msg: &str) -> ! {
    eprintln!("mmst: {msg}");
    exit(1)
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let first = args.first().map(String::as_str);
    match first {
        None | Some("-h" | "--help") => {
            println!("{}", help::OVERVIEW);
            return;
        }
        Some("-V" | "--version") => {
            println!("mmst {}", env!("CARGO_PKG_VERSION"));
            return;
        }
        Some("help") => {
            match args.get(1) {
                None => println!("{}", help::OVERVIEW),
                Some(t) => match help::page(t) {
                    Some(p) if help::spec(t).is_some() => println!("{p}\n\n{}", help::RUN_LOG_OPTIONS),
                    Some(p) => println!("{p}"),
                    None => die(&format!("no help on '{t}'; commands: view flagstat idxstats depth fastq index contacts blocks; or: mmst help performance")),
                },
            }
            return;
        }
        _ => {}
    }
    let cmd = args[0].as_str();
    let Some(spec) = help::spec(cmd) else {
        die(&format!("unknown command '{cmd}' (mmst --help lists the commands)"));
    };
    let page = help::page(cmd).expect("every command has a page");
    // view's -h is samtools' "with header"; elsewhere it is help
    if args.iter().any(|a| a == "--help" || (a == "-h" && cmd != "view")) {
        println!("{page}\n\n{}", help::RUN_LOG_OPTIONS);
        return;
    }
    // options against the command's list; the rest is FILE and regions
    let mut given: Vec<(&str, Option<&str>)> = Vec::new();
    let mut positional: Vec<&str> = Vec::new();
    let mut i = 1;
    while i < args.len() {
        let a = args[i].as_str();
        if a.starts_with('-') && a != "-" {
            let Some(&(name, value)) = spec.iter().chain(help::COMMON).find(|(n, _)| *n == a) else {
                die(&format!("{cmd}: unknown option {a} (mmst {cmd} --help lists them)"));
            };
            let v = if value {
                i += 1;
                Some(args.get(i).map(String::as_str).unwrap_or_else(|| die(&format!("{cmd}: {name} needs a value"))))
            } else {
                None
            };
            given.push((name, v));
        } else {
            positional.push(a);
        }
        i += 1;
    }
    let Some(&file) = positional.first() else {
        eprintln!("{page}");
        exit(1);
    };
    if cmd != "view" && positional.len() > 1 {
        die(&format!("{cmd}: one FILE only (got {})", positional[1..].join(" ")));
    }
    let regions: Vec<String> = positional[1..].iter().map(|s| s.to_string()).collect();
    let opt = |k: &str| given.iter().rev().find(|(n, _)| *n == k).and_then(|(_, v)| *v);
    let flag = |k: &str| given.iter().any(|(n, _)| *n == k);
    if let Some(j) = opt("-j") {
        let n: usize = j.parse().unwrap_or_else(|_| die("bad -j"));
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build_global()
            .unwrap_or_else(|e| die(&e.to_string()));
    }
    // The provenance record (mmio), made before any output is created, so the inputs are
    // fingerprinted as read. FASTQ and .crai have no place for it, so fastq and index write none.
    let mut prov = mmio::provenance!()
        .args(std::env::args_os().skip(1))
        .off(flag("--no-provenance") || flag("--no-PG") || matches!(cmd, "fastq" | "index"))
        .full(flag("--provenance-full"))
        .input(file);
    if let Some(t) = opt("-T") {
        prov = prov.input(t);
    }
    let prov = &prov;
    // Every option is checked before the run log starts, so a usage error prints only itself.
    let job: Box<dyn FnOnce() -> mmst::Result<()> + '_> = match cmd {
        "view" => {
            // '-o -' is standard output, as in samtools
            let out = opt("-o").filter(|&o| o != "-");
            let format = view_format(&given, out).unwrap_or_else(|e| die(&e));
            if flag("--write-index") {
                match (format, out) {
                    (Format::Cram, Some(_)) => {}
                    // the hook for a BAI/CSI builder is in write_bam
                    (Format::Bam, Some(_)) => die("--write-index: mmst does not write BAM indexes (.bai, .csi) yet; run 'samtools index' on the BAM"),
                    _ => die("--write-index needs a CRAM or BAM output file (-o OUT.cram)"),
                }
            }
            // the last of -l, -u and -1; else a level from -O FMT,level=N (for BAM a zlib
            // level, as in samtools, which htslib maps to libdeflate's)
            let level = given
                .iter()
                .rev()
                .find_map(|&(n, v)| match n {
                    "-l" => Some(v.and_then(|l| l.parse().ok()).unwrap_or_else(|| die("bad -l"))),
                    "-u" => Some(0),
                    "-1" => Some(1),
                    _ => None,
                })
                .or_else(|| {
                    let l = fmt_level(&given).unwrap_or_else(|e| die(&e));
                    if format == Format::Bam { l.map(mmst::bam::write::level_from_zlib) } else { l }
                });
            let o = ViewOpts {
                reference: opt("-T").map(String::from),
                header: flag("-h"),
                header_only: flag("-H"),
                limit: opt("-n")
                    .map(|n| n.parse().unwrap_or_else(|_| die("bad -n")))
                    .unwrap_or(u64::MAX),
                regions,
                out: out.map(String::from),
                format,
                write_index: flag("--write-index"),
                level,
                minor: match opt("--cram-version") {
                    None | Some("3.1") => 1,
                    Some("3.0") => 0,
                    Some(v) => die(&format!("--cram-version {v}: 3.1 or 3.0")),
                },
                require: opt("-f").map(parse_flags).unwrap_or(0),
                exclude: opt("-F").map(parse_flags).unwrap_or(0),
                min_mapq: opt("-q")
                    .map(|n| n.parse().unwrap_or_else(|_| die("bad -q")))
                    .unwrap_or(0),
            };
            Box::new(move || view(file, &o, prov))
        }
        "contacts" => {
            let o = ContactOptions {
                min_mapq: opt("-q")
                    .map(|q| q.parse().unwrap_or_else(|_| die("bad -q")))
                    .unwrap_or(10),
                keep_duplicates: flag("--keep-dup"),
                chimeric: !flag("--no-chimeric"),
                ..Default::default()
            };
            let summary = flag("--summary");
            Box::new(move || run_contacts(file, o, summary, prov))
        }
        "flagstat" => Box::new(move || flagstat(file, prov)),
        "idxstats" => Box::new(move || idxstats(file, prov)),
        "depth" => {
            let window = opt("-w")
                .map(|n| n.parse().unwrap_or_else(|_| die("bad -w")))
                .unwrap_or(10_000);
            let min_mapq = opt("-Q")
                .map(|n| n.parse().unwrap_or_else(|_| die("bad -Q")))
                .unwrap_or(0);
            let exclude = opt("-F").map(parse_flags).unwrap_or(0x704);
            Box::new(move || depth(file, window, min_mapq, exclude, prov))
        }
        "fastq" => {
            let o = FastqOpts {
                reference: opt("-T"),
                // as samtools: /1 /2 unless -n, but not when reads 1 and 2
                // go to their own files, unless -N
                suffix: flag("-N") || (!flag("-n") && opt("-1").is_none() && opt("-2").is_none()),
                exclude: opt("-F").map(parse_flags).unwrap_or(0x900),
                out: opt("-o"),
                read1: opt("-1"),
                read2: opt("-2"),
                other: opt("-0"),
                // as samtools fastq (-c 1); libdeflate's level 1 is as small as zlib's 3
                level: opt("-l")
                    .map(|n| n.parse().unwrap_or_else(|_| die("bad -l")))
                    .unwrap_or(1),
            };
            Box::new(move || fastq(file, &o))
        }
        "index" => {
            let out = opt("-o")
                .map(String::from)
                .unwrap_or_else(|| format!("{file}.crai"));
            Box::new(move || {
                let c = mmst::index::build(file)?;
                c.write(&out).map_err(naming(&out))?;
                step!("wrote {} index lines to {out}", c.0.len());
                Ok(())
            })
        }
        "blocks" => {
            let limit = opt("-c")
                .map(|n| n.parse().unwrap_or(usize::MAX))
                .unwrap_or(usize::MAX);
            Box::new(move || blocks(file, limit, prov))
        }
        _ => unreachable!("commands are checked above"),
    };
    // The run log (mmio): the start line, steps, progress and the summary, on stderr; -v/-vv,
    // --quiet (-q is samtools' MAPQ filter) or MM_LOG set the level; --log FILE gets everything.
    let verbose: u8 = given
        .iter()
        .map(|(n, _)| match *n {
            "-v" | "--verbose" => 1,
            "-vv" => 2,
            _ => 0,
        })
        .sum();
    // data on stdout: no redrawn progress line on the terminal it goes to
    let to_stdout = match cmd {
        "view" => opt("-o").is_none_or(|o| o == "-"),
        "fastq" => ["-o", "-1", "-2", "-0"].iter().all(|o| opt(o).is_none()),
        _ => false,
    };
    let mut cfg = mmio::log::config!()
        .command(cmd)
        .level(mmio::log::Level::from_flags(verbose, flag("--quiet")))
        .log_file(opt("--log").map(std::path::Path::new))
        .threads(rayon::current_num_threads())
        .data_to_stdout(to_stdout)
        .input(file);
    if let Some(t) = opt("-T") {
        cfg = cfg.input(t);
    }
    // the --log file starts with the provenance record: the output's, or (fastq, index) its own
    cfg = if prov.is_on() {
        cfg.provenance(prov)
    } else {
        cfg.no_provenance(flag("--no-provenance") || flag("--no-PG"))
    };
    let run = mmio::log::init(cfg).unwrap_or_else(|e| die(&e.to_string()));
    match job() {
        // | head: not an error (the summary still shows)
        Err(mmst::Error::Io(e)) if e.kind() == std::io::ErrorKind::BrokenPipe => run.exit(0),
        Err(e) => run.fail(e),
        Ok(()) => {}
    }
}

/// An error in the use of a command found once it runs (an unknown region, say).
fn usage_error(msg: String) -> mmst::Error {
    mmst::Error::Io(std::io::Error::new(std::io::ErrorKind::InvalidInput, msg))
}

struct ViewOpts {
    regions: Vec<String>,
    /// write CRAM here instead of SAM to stdout
    out: Option<String>,
    /// what to write (SAM, BAM or CRAM), to `out` or standard output
    format: Format,
    write_index: bool,
    /// -l (or -u, -1); each format has its own default
    level: Option<u32>,
    /// CRAM minor version written (3.1 or 3.0)
    minor: u8,
    require: u16,
    exclude: u16,
    min_mapq: u8,
    reference: Option<String>,
    header: bool,
    header_only: bool,
    limit: u64,
}

/// Converts any input to CRAM, encoding containers on all threads (to standard output without
/// `out`).
fn write_cram(file: &str, out: Option<&str>, o: &ViewOpts, prov: &mmio::Provenance) -> mmst::Result<()> {
    let mut r = Input::open(file)?;
    // a CRAM file always gets the record (unless it is off)
    if prov.is_on() {
        r.header.text = with_provenance(&r.header.text, prov);
    }
    let header = r.header.clone();
    let fasta = open_ref(o.reference.as_deref())?;
    let reference = fasta.as_ref().map(|f| f as &dyn mmst::Reference);
    let prefix = std::path::Path::new(file)
        .file_name()
        .map(|f| f.to_string_lossy().into_owned())
        .unwrap_or_default();
    let ctx = mmst::Context {
        header: Some(&header),
        reference,
        name_prefix: &prefix,
        require_reference: true,
        ..Default::default()
    };
    let wo = mmst::write::Options {
        minor: o.minor,
        level: o.level.unwrap_or(5),
    };
    let (out_file, out): (Box<dyn Write>, &str) = match out {
        Some(p) => (Box::new(BufWriter::with_capacity(4 << 20, create(p)?)), p),
        None => (Box::new(BufWriter::with_capacity(4 << 20, std::io::stdout())), "standard output"),
    };
    step!("writing {out} (CRAM 3.{})", o.minor);
    let (n, index) = if o.limit < u64::MAX {
        convert_first(&mut r, &ctx, out_file, &wo, |rec| o.keep(rec), o.limit)?
    } else {
        mmst::write::convert_with(&mut r, &ctx, out_file, &wo, |rec| o.keep(rec))?
    };
    r.finish();
    wrote(n, out, o.out.is_some());
    if o.write_index {
        let crai = format!("{out}.crai");
        index.write(&crai).map_err(naming(&crai))?;
        step!("wrote {out}.crai");
    }
    Ok(())
}

/// `view -o OUT.cram -n N`: the first N records `keep` passes, in file order (CL-01; up to 0.2.4
/// `-n` was ignored with `-o`). `convert_with` encodes containers before it knows how many records
/// came before them, so this reads chunks in batches, decodes and filters each batch on all
/// threads, takes records in order up to N, and encodes the containers they make on all threads.
/// Containers are the input's, as `convert_with`'s, so the output is the same for any number
/// of threads.
fn convert_first<S: mmst::Source>(
    input: &mut S,
    ctx: &mmst::Context,
    out: impl Write,
    o: &mmst::write::Options,
    keep: impl Fn(&mmst::Record) -> bool + Sync,
    limit: u64,
) -> mmst::Result<(u64, mmst::index::Crai)> {
    use rayon::prelude::*;
    let header = input.header().clone();
    let want = Want::all();
    let mut w = mmst::write::Writer::with_options(out, &header, o)?;
    // the first container teaches the encoder which codecs suit each block
    let mut enc = mmst::write::Encoder::new(*o);
    let mut learned = false;
    let mut n = 0u64;
    let batch = 2 * rayon::current_num_threads();
    let mut chunks = Vec::with_capacity(batch);
    while n < limit {
        chunks.clear();
        while chunks.len() < batch {
            match input.next_chunk(&want)? {
                Some(c) => chunks.push(c),
                None => break,
            }
        }
        let last = chunks.len() < batch;
        let groups = chunks
            .par_iter()
            .map(|c| {
                let mut recs = mmst::Records::new();
                S::decode(c, &want, ctx, &mut recs)?;
                Ok(recs.iter().filter(|r| keep(r)).cloned().collect::<Vec<_>>())
            })
            .collect::<mmst::Result<Vec<_>>>()?;
        let mut take = Vec::new();
        for mut g in groups {
            if n >= limit {
                break;
            }
            g.truncate((limit - n).min(g.len() as u64) as usize);
            n += g.len() as u64;
            if !g.is_empty() {
                take.push(g);
            }
        }
        let mut rest = &take[..];
        if !learned && let Some((first, more)) = take.split_first() {
            w.write(enc.learn(first, &header, ctx.reference)?)?;
            learned = true;
            rest = more;
        }
        let encoded = rest
            .par_iter()
            .map(|g| enc.encode(g, &header, ctx.reference))
            .collect::<mmst::Result<Vec<_>>>()?;
        for e in encoded {
            w.write(e)?;
        }
        if last {
            break;
        }
    }
    Ok((n, w.finish()?))
}

/// The run log's last step of a conversion: the records written, and the file's size.
fn wrote(n: u64, out: &str, file: bool) {
    if file {
        let size = std::fs::metadata(out).map(|m| m.len()).unwrap_or(0);
        step!("wrote {} records to {out} ({})", mmio::log::fmt::count(n), mmio::log::fmt::bytes(size));
    } else {
        step!("wrote {} records to {out}", mmio::log::fmt::count(n));
    }
}

/// What `view` writes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Format {
    Sam,
    Bam,
    Cram,
}

/// The format named by -O/--output-fmt (`sam`, `bam` or `cram`, in any case, perhaps with
/// `,level=N`), if given.
fn named_format(given: &[(&str, Option<&str>)]) -> Result<Option<Format>, String> {
    let Some(v) = given.iter().rev().find(|(n, _)| matches!(*n, "-O" | "--output-fmt")).and_then(|(_, v)| *v) else {
        return Ok(None);
    };
    let name = v.split(',').next().unwrap_or("");
    Ok(Some(match name.to_ascii_lowercase().as_str() {
        "sam" => Format::Sam,
        "bam" => Format::Bam,
        "cram" => Format::Cram,
        _ => return Err(format!("-O {v}: mmst view writes sam, bam or cram")),
    }))
}

/// The level in -O/--output-fmt FMT,level=N, if any (the only option mmst takes there).
fn fmt_level(given: &[(&str, Option<&str>)]) -> Result<Option<u32>, String> {
    let Some(v) = given.iter().rev().find(|(n, _)| matches!(*n, "-O" | "--output-fmt")).and_then(|(_, v)| *v) else {
        return Ok(None);
    };
    let mut level = None;
    for o in v.split(',').skip(1) {
        match o.strip_prefix("level=").map(str::parse::<u32>) {
            Some(Ok(l)) => level = Some(l),
            _ => return Err(format!("-O {v}: the only option mmst takes there is level=N")),
        }
    }
    Ok(level)
}

/// samtools view's choice of output format (sam_view.c and hts.c, 1.20): -O/--output-fmt first;
/// then -b or -C, the last given; then the extension of the -o file (.bam, .cram, .sam, in any
/// case); other names are SAM, but with -u or -1 they are BAM, as is standard output.
fn view_format(given: &[(&str, Option<&str>)], out: Option<&str>) -> Result<Format, String> {
    if let Some(f) = named_format(given)? {
        return Ok(f);
    }
    match given.iter().rev().find(|(n, _)| matches!(*n, "-b" | "-C")) {
        Some(("-b", _)) => return Ok(Format::Bam),
        Some(_) => return Ok(Format::Cram),
        None => {}
    }
    let ext = out.and_then(|o| {
        let base = o.rsplit('/').next().unwrap_or(o).to_ascii_lowercase();
        let (stem, ext) = base.rsplit_once('.')?;
        Some(match ext {
            "gz" | "bgz" => format!("{}.{ext}", stem.rsplit_once('.')?.1),
            _ => ext.to_string(),
        })
    });
    match ext.as_deref() {
        Some("bam") => Ok(Format::Bam),
        Some("cram") => Ok(Format::Cram),
        Some("sam") => Ok(Format::Sam),
        Some("sam.gz" | "sam.bgz") => Err("-o: mmst does not write gzipped SAM; write BAM (-o OUT.bam), or pipe SAM into bgzip".into()),
        // samtools view writes FASTQ or FASTA for these names
        Some("fastq" | "fq" | "fastq.gz" | "fq.gz" | "fasta" | "fa" | "fasta.gz" | "fa.gz" | "fastq.bgz" | "fq.bgz" | "fasta.bgz" | "fa.bgz") => {
            Err("-o: mmst view does not write FASTQ or FASTA; use 'mmst fastq', or name a SAM, BAM or CRAM file".into())
        }
        _ if given.iter().any(|(n, _)| matches!(*n, "-u" | "-1")) => Ok(Format::Bam),
        _ => Ok(Format::Sam),
    }
}

/// Converts any input to BAM, as samtools view -b: records decoded, encoded and compressed on
/// all threads, and written in order (so the file is the same for any number of threads); BAM
/// input is copied record by record. To standard output without `out`.
fn write_bam(file: &str, out: Option<&str>, o: &ViewOpts, prov: &mmio::Provenance) -> mmst::Result<()> {
    use mmst::bam::write::{Batch, DEFAULT_LEVEL, Options, Placed, write_records};
    let mut r = Input::open(file)?;
    // a BAM file gets the record, as a CRAM file does (unless it is off)
    if prov.is_on() {
        r.header.text = with_provenance(&r.header.text, prov);
    }
    let header = r.header.clone();
    let fasta = open_ref(o.reference.as_deref())?;
    let prefix = std::path::Path::new(file)
        .file_name()
        .map(|f| f.to_string_lossy().into_owned())
        .unwrap_or_default();
    let ctx = mmst::Context {
        header: Some(&header),
        reference: fasta.as_ref().map(|f| f as &dyn mmst::Reference),
        name_prefix: &prefix,
        require_reference: true,
        ..Default::default()
    };
    let level = o.level.unwrap_or(DEFAULT_LEVEL);
    let (sink, label): (Box<dyn Write + Send>, &str) = match out {
        Some(p) => (Box::new(BufWriter::with_capacity(4 << 20, create(p)?)), p),
        None => (Box::new(BufWriter::with_capacity(4 << 20, std::io::stdout())), "standard output"),
    };
    step!("writing {label} (BAM, level {level})");
    let bo = Options { level, threads: rayon::current_num_threads(), offsets: o.write_index };
    // a BAM header samtools does not change, it writes as it read it: NUL padding and all
    let text = match &r.inner {
        mmst::AnyReader::Bam(b) if !prov.is_on() => b.header_bytes(),
        _ => header.text.as_bytes(),
    };
    let mut w = mmst::bam::Writer::with_text(sink, &header, text, &bo).map_err(|e| naming(label)(e))?;
    // --write-index: a BAI/CSI builder takes each record's placement here, in file order (see
    // mmst::bam::write: hts_idx_push(ref_id, beg, end, stop, mapped), after amending the end of
    // the record before to `start`), and the last ones from drain_placed after finish
    let mut index = |_: &[Placed]| {};
    let n = if o.header_only {
        0
    } else if !o.regions.is_empty() {
        let mmst::AnyReader::Cram(cr) = &mut r.inner else {
            return Err(usage_error("regions need a CRAM file and its .crai index".into()));
        };
        let crai = mmst::index::Crai::read(format!("{file}.crai"))?;
        let (mut n, mut batch, mut res, mut placed) = (0u64, Batch::new(), Ok(()), Vec::new());
        for reg in &o.regions {
            let Some(region) = mmst::index::Region::parse(reg, &header) else {
                return Err(usage_error(format!("unknown region {reg}")));
            };
            mmst::index::query(cr, &crai, &region, &Want::all(), &ctx, |recs| {
                batch.clear();
                for rec in recs.iter().filter(|r| o.keep(r)).take((o.limit - n) as usize) {
                    if let Err(e) = batch.push(rec, &header) {
                        res = Err(e);
                        return false;
                    }
                }
                n += batch.len() as u64;
                res = w.write_batch(&batch);
                placed.clear();
                w.drain_placed(&mut placed);
                index(&placed);
                res.is_ok() && n < o.limit
            })?;
            std::mem::replace(&mut res, Ok(()))?;
            if n >= o.limit {
                break;
            }
        }
        n
    } else {
        let filter = Want { mapq: true, ..Default::default() };
        write_records(&mut r, &ctx, &mut w, &filter, o.limit, |rec| o.keep(rec), &mut index)?
    };
    r.finish();
    w.finish().map_err(|e| naming(label)(e))?;
    let mut placed = Vec::new();
    w.drain_placed(&mut placed);
    index(&placed);
    wrote(n, label, out.is_some());
    Ok(())
}

impl ViewOpts {
    /// samtools view's -f, -F and -q
    fn keep(&self, r: &mmst::Record) -> bool {
        r.flag & self.require == self.require
            && r.flag & self.exclude == 0
            && r.mapq >= self.min_mapq
    }
}

fn open_ref(path: Option<&str>) -> mmst::Result<Option<mmst::Fasta>> {
    path.map(|p| mmst::Fasta::open(p).map_err(naming(p))).transpose()
}

/// An I/O error from opening or creating `path`, with the path in its message.
fn naming(path: &str) -> impl Fn(mmst::Error) -> mmst::Error + '_ {
    move |e| match e {
        mmst::Error::Io(e) => mmst::Error::Io(std::io::Error::new(e.kind(), format!("{path}: {e}"))),
        e => e,
    }
}

/// Creates the output file `path`, naming it in an error.
fn create(path: &str) -> mmst::Result<std::fs::File> {
    std::fs::File::create(path).map_err(|e| naming(path)(e.into()))
}

/// Starts a table with the provenance line (`#mm {json}`), when it is on and stdout is a file:
/// mmio's rule for tables, so pipes and the terminal see what samtools prints.
fn stamp(w: &mut impl Write, prov: &mmio::Provenance) -> std::io::Result<()> {
    if prov.wanted(None) {
        prov.write_table(w)?;
    }
    Ok(())
}

/// SAM header `text` with mmst's provenance, where samtools puts its own @PG: the @PG line right
/// after the last @PG line (at the end when there is none), chained to it, and the `@CO mm`
/// line with the full record at the end.
fn with_provenance(text: &str, prov: &mmio::Provenance) -> String {
    let mut t = text.to_string();
    if !t.is_empty() && !t.ends_with('\n') {
        t.push('\n');
    }
    let mut after_pg = None;
    let mut at = 0;
    for line in t.split_inclusive('\n') {
        at += line.len();
        if line.starts_with("@PG\t") {
            after_pg = Some(at);
        }
    }
    let at = after_pg.unwrap_or(t.len());
    t.insert_str(at, &prov.sam_pg_lines(text));
    t.push_str(&prov.sam_co_line());
    t
}

/// The input as the commands read it: its header (the CRAM writer takes the header it writes
/// from its input, so provenance is added here), with progress through the file in the run log.
/// CRAM and BAM count the file's bytes read or skipped; SAM the bytes of its lines, of a known
/// total only when it is not gzip-compressed.
struct Input {
    inner: mmst::AnyReader,
    header: mmst::SamHeader,
    progress: mmio::log::Progress,
    at: u64,
}

impl Input {
    fn open(file: &str) -> mmst::Result<Self> {
        use mmst::Source;
        let inner = open_any(file)?;
        let header = inner.header().clone();
        let size = std::fs::metadata(file).map_err(|e| naming(file)(e.into()))?.len();
        let gz = || {
            let mut magic = [0u8; 2];
            use std::io::Read;
            std::fs::File::open(file).and_then(|mut f| f.read_exact(&mut magic)).is_ok() && magic == [0x1f, 0x8b]
        };
        let total = match inner {
            mmst::AnyReader::Sam(_) if gz() => None,
            _ => Some(size),
        };
        let progress = mmio::log::progress("reading", total, Unit::Bytes);
        Ok(Input { inner, header, progress, at: 0 })
    }

    /// Ends the progress line (at -v: "reading done: … in …").
    fn finish(self) {
        self.progress.finish();
    }
}

impl mmst::Source for Input {
    type Chunk = mmst::source::AnyChunk;
    fn header(&self) -> &mmst::SamHeader {
        &self.header
    }
    fn next_chunk(&mut self, want: &Want) -> mmst::Result<Option<Self::Chunk>> {
        let chunk = self.inner.next_chunk(want)?;
        let at = match (&mut self.inner, &chunk) {
            (mmst::AnyReader::Cram(r), _) => r.position()?,
            (mmst::AnyReader::Bam(r), _) => r.position()?,
            (mmst::AnyReader::Sam(_), Some(mmst::source::AnyChunk::Sam(c))) => self.at + c.lines.len() as u64,
            _ => self.at,
        };
        self.progress.add(at.saturating_sub(self.at));
        self.at = self.at.max(at);
        Ok(chunk)
    }
    fn decode(chunk: &Self::Chunk, want: &Want, ctx: &mmst::Context, out: &mut mmst::Records) -> mmst::Result<()> {
        mmst::AnyReader::decode(chunk, want, ctx, out)
    }
}

fn view(file: &str, o: &ViewOpts, prov: &mmio::Provenance) -> mmst::Result<()> {
    match o.format {
        Format::Cram => return write_cram(file, o.out.as_deref(), o, prov),
        Format::Bam => return write_bam(file, o.out.as_deref(), o, prov),
        Format::Sam => {}
    }
    let mut r = Input::open(file)?;
    let header = r.header.clone();
    // SAM to standard output, or to the -o file
    let mut w: BufWriter<Box<dyn Write>> = match &o.out {
        Some(p) => BufWriter::with_capacity(1 << 20, Box::new(create(p)?)),
        None => BufWriter::with_capacity(1 << 20, Box::new(std::io::stdout().lock())),
    };
    if o.header || o.header_only {
        // mmst's @PG goes into pipes too, as samtools' does (--no-PG leaves it out)
        if prov.is_on() {
            w.write_all(with_provenance(&header.text, prov).as_bytes())?;
        } else {
            w.write_all(header.text.as_bytes())?;
        }
        if o.header_only {
            return Ok(w.flush()?);
        }
    }
    let fasta = open_ref(o.reference.as_deref())?;
    let prefix = std::path::Path::new(file)
        .file_name()
        .map(|f| f.to_string_lossy().into_owned())
        .unwrap_or_default();
    let ctx = mmst::Context {
        header: Some(&header),
        reference: fasta.as_ref().map(|f| f as &dyn mmst::Reference),
        name_prefix: &prefix,
        require_reference: true,
        ..Default::default()
    };
    let want = Want::all();
    if !o.regions.is_empty() {
        let mmst::AnyReader::Cram(r) = &mut r.inner else {
            return Err(usage_error("regions need a CRAM file and its .crai index".into()));
        };
        let crai = mmst::index::Crai::read(format!("{file}.crai"))?;
        let mut n = 0u64;
        for reg in &o.regions {
            let Some(region) = mmst::index::Region::parse(reg, &header) else {
                return Err(usage_error(format!("unknown region {reg}")));
            };
            let mut out = Vec::new();
            let mut res = Ok(());
            mmst::index::query(r, &crai, &region, &want, &ctx, |recs| {
                out.clear();
                for rec in recs.iter().filter(|r| o.keep(r)) {
                    if n >= o.limit {
                        break;
                    }
                    mmst::sam::format_record(&mut out, rec, &header);
                    n += 1;
                }
                res = w.write_all(&out);
                res.is_ok() && n < o.limit
            })?;
            res?;
        }
        return Ok(w.flush()?);
    }
    let mut n = 0u64;
    let mut err = None;
    mmst::par::for_each_container_with(
        &mut r,
        2 * rayon::current_num_threads(),
        &want,
        &ctx,
        |_, recs| {
            let mut out = Vec::with_capacity(recs.len() * 400);
            let mut k = 0u64;
            for rec in recs.iter().filter(|r| o.keep(r)) {
                mmst::sam::format_record(&mut out, rec, &header);
                k += 1;
            }
            Ok((out, k))
        },
        |(out, k)| {
            let keep = if n + k > o.limit {
                // cut after the (limit - n)-th line: none for -n 0 (which printed a record's
                // first byte up to 0.2.4, CL-01)
                let need = o.limit - n;
                let mut lines = 0;
                let cut = out.iter().position(|&b| {
                    lines += (b == b'\n') as u64;
                    lines == need
                });
                if need == 0 { &out[..0] } else { &out[..cut.map_or(out.len(), |i| i + 1)] }
            } else {
                &out[..]
            };
            if let Err(e) = w.write_all(keep) {
                err = Some(e);
                return false;
            }
            n += k;
            n < o.limit
        },
    )?;
    r.finish();
    if let Some(e) = err {
        if e.kind() != std::io::ErrorKind::BrokenPipe {
            return Err(e.into());
        }
        return Ok(());
    }
    match w.flush() {
        Err(e) if e.kind() == std::io::ErrorKind::BrokenPipe => Ok(()),
        r => Ok(r?),
    }
}

/// Opens a CRAM; MMST_MIN_SKIP (bytes) tunes skipping of unneeded blocks.
fn open(file: &str) -> mmst::Result<mmst::Reader<std::io::BufReader<std::fs::File>>> {
    let r = mmst::open_cram(file).map_err(naming(file))?;
    Ok(
        match std::env::var("MMST_MIN_SKIP")
            .ok()
            .and_then(|v| v.parse().ok())
        {
            Some(n) => r.min_skip(n),
            None => r,
        },
    )
}

/// Opens a CRAM, BAM or SAM file.
fn open_any(file: &str) -> mmst::Result<mmst::AnyReader> {
    Ok(match mmst::open(file).map_err(naming(file))? {
        mmst::AnyReader::Cram(_) => mmst::AnyReader::Cram(open(file)?),
        other => other,
    })
}

fn parse_flags(s: &str) -> u16 {
    let v = if let Some(h) = s.strip_prefix("0x").or_else(|| s.strip_prefix("0X")) {
        u16::from_str_radix(h, 16)
    } else {
        s.parse()
    };
    v.unwrap_or_else(|_| die(&format!("bad flags {s}")))
}

/// Runs `per` over every container's records in parallel (any order) and
/// folds the results.
fn fold<T: Send + Default>(
    file: &str,
    want: &Want,
    reference: Option<&str>,
    per: impl Fn(&[mmst::Record], &mmst::SamHeader) -> T + Sync,
    merge: impl Fn(&mut T, T) + Sync,
) -> mmst::Result<(T, mmst::SamHeader)> {
    let mut r = Input::open(file)?;
    let header = r.header.clone();
    let fasta = open_ref(reference)?;
    let ctx = mmst::Context {
        header: Some(&header),
        reference: fasta.as_ref().map(|f| f as &dyn mmst::Reference),
        name_prefix: "",
        ..Default::default()
    };
    let acc = std::sync::Mutex::new(T::default());
    mmst::par::for_each_container_unordered_with(
        &mut r,
        want,
        &ctx,
        |_, recs| Ok(per(recs, &header)),
        |t| {
            merge(&mut acc.lock().expect("lock"), t);
            true
        },
    )?;
    r.finish();
    Ok((acc.into_inner().expect("lock"), header))
}

fn flagstat(file: &str, prov: &mmio::Provenance) -> mmst::Result<()> {
    let (s, _) = fold(
        file,
        &mmst::stats::Flagstat::want(),
        None,
        |recs, _| {
            let mut s = mmst::stats::Flagstat::default();
            recs.iter().for_each(|r| s.add(r));
            s
        },
        |a, b| a.merge(&b),
    )?;
    let mut w = std::io::stdout().lock();
    stamp(&mut w, prov)?;
    s.write(&mut w)?;
    Ok(())
}

fn idxstats(file: &str, prov: &mmio::Provenance) -> mmst::Result<()> {
    let (s, h) = fold(
        file,
        &mmst::stats::Idxstats::want(),
        None,
        |recs, h| {
            let mut s = mmst::stats::Idxstats::new(h.refs.len());
            recs.iter().for_each(|r| s.add(r));
            Some(s)
        },
        |a: &mut Option<mmst::stats::Idxstats>, b| match (a.as_mut(), b) {
            (Some(x), Some(y)) => x.merge(&y),
            (None, y) => *a = y,
            _ => {}
        },
    )?;
    let s = s.unwrap_or_else(|| mmst::stats::Idxstats::new(h.refs.len()));
    let mut w = std::io::stdout().lock();
    stamp(&mut w, prov)?;
    s.write(&mut w, &h)?;
    Ok(())
}

fn depth(file: &str, window: u64, min_mapq: u8, exclude: u16, prov: &mmio::Provenance) -> mmst::Result<()> {
    use mmst::Source;
    let r = open_any(file)?;
    let d = mmst::stats::WindowDepth::new(r.header(), window);
    drop(r);
    let (_, h) = fold(
        file,
        &mmst::stats::WindowDepth::want(),
        None,
        |recs, _| {
            for r in recs {
                if r.flag & exclude == 0 && r.mapq >= min_mapq {
                    d.add(r);
                }
            }
        },
        |_, _| {},
    )?;
    let mut w = BufWriter::with_capacity(1 << 20, std::io::stdout().lock());
    stamp(&mut w, prov)?;
    d.write_bed(&mut w, &h)?;
    Ok(w.flush()?)
}

struct FastqOpts<'a> {
    reference: Option<&'a str>,
    suffix: bool,
    exclude: u16,
    /// all reads (-o), or, with -1/-2: read 1, read 2, and others (-0)
    out: Option<&'a str>,
    read1: Option<&'a str>,
    read2: Option<&'a str>,
    other: Option<&'a str>,
    level: u32,
}

/// One output: stdout, a plain file, or a BGZF-compressed file (.gz/.bgz).
struct Out {
    w: Box<dyn Write>,
    bgzf: bool,
}

impl Out {
    fn open(path: Option<&str>) -> mmst::Result<Self> {
        Ok(match path {
            None | Some("-") => Out {
                w: Box::new(BufWriter::with_capacity(1 << 20, std::io::stdout())),
                bgzf: false,
            },
            Some(p) => Out {
                w: Box::new(BufWriter::with_capacity(1 << 20, create(p)?)),
                bgzf: p.ends_with(".gz") || p.ends_with(".bgz"),
            },
        })
    }

    fn finish(mut self) -> mmst::Result<()> {
        if self.bgzf {
            self.w.write_all(mmst::bgzf::EOF)?;
        }
        Ok(self.w.flush()?)
    }
}

fn fastq(file: &str, o: &FastqOpts) -> mmst::Result<()> {
    let mut r = Input::open(file)?;
    let header = r.header.clone();
    let fasta = open_ref(o.reference)?;
    let prefix = std::path::Path::new(file)
        .file_name()
        .map(|f| f.to_string_lossy().into_owned())
        .unwrap_or_default();
    let ctx = mmst::Context {
        header: Some(&header),
        reference: fasta.as_ref().map(|f| f as &dyn mmst::Reference),
        name_prefix: &prefix,
        require_reference: true,
        ..Default::default()
    };
    let split = o.read1.is_some() || o.read2.is_some();
    // slot 0: -o (or stdout), or -0 when split; 1 and 2: read 1 and read 2
    let mut outs: Vec<Option<Out>> = if split {
        vec![
            o.other.map(|p| Out::open(Some(p))).transpose()?,
            o.read1.map(|p| Out::open(Some(p))).transpose()?,
            o.read2.map(|p| Out::open(Some(p))).transpose()?,
        ]
    } else {
        vec![Some(Out::open(o.out)?), None, None]
    };
    let gz: Vec<bool> = outs
        .iter()
        .map(|x| x.as_ref().is_some_and(|x| x.bgzf))
        .collect();
    let open: Vec<bool> = outs.iter().map(Option::is_some).collect();
    let fmt = FastqFormat { split, open: &open, gz: &gz, suffix: o.suffix, level: o.level };
    // Neighbouring records with the same name are one group, as in samtools (see fastq_pick).
    // Workers write each container's whole groups; its first and last groups, which may
    // continue into the next or previous container, go to the sink unwritten.
    let mut carry: Vec<mmst::Record> = Vec::new();
    let mut err = None;
    mmst::par::for_each_container_with(
        &mut r,
        4 * rayon::current_num_threads(),
        &mmst::stats::fastq_want(),
        &ctx,
        |_, recs| {
            let owned = |g: &[&mmst::Record]| g.iter().map(|&r| r.clone()).collect::<Vec<_>>();
            let mut part = FastqPart::default();
            let (mut group, mut first) = (Vec::new(), true);
            for r in recs.iter().filter(|r| r.flag & o.exclude == 0) {
                if group.first().is_some_and(|g: &&mmst::Record| g.name != r.name) {
                    if first {
                        part.head = owned(&group);
                        first = false;
                    } else {
                        fmt.group(&mut part.text, &group);
                    }
                    group.clear();
                }
                group.push(r);
            }
            if first {
                part.head = owned(&group);
            } else if !group.is_empty() {
                fmt.compress(&mut part.text); // here, on the worker threads
                part.tail = Some(owned(&group));
            }
            Ok(part)
        },
        |part| {
            let res = (|| -> std::io::Result<()> {
                if part.head.is_empty() {
                    return Ok(());
                }
                if carry.first().is_some_and(|c| c.name == part.head[0].name) {
                    carry.extend(part.head);
                } else {
                    fmt.write(&mut outs, &carry)?;
                    carry = part.head;
                }
                if let Some(tail) = part.tail {
                    fmt.write(&mut outs, &carry)?;
                    for (k, t) in part.text.iter().enumerate() {
                        if let Some(out) = outs[k].as_mut() {
                            out.w.write_all(t)?;
                        }
                    }
                    carry = tail;
                }
                Ok(())
            })();
            if let Err(e) = res {
                err = Some(e);
                return false;
            }
            true
        },
    )?;
    r.finish();
    if let Some(e) = err {
        return Err(e.into());
    }
    fmt.write(&mut outs, &carry)?;
    for out in outs.into_iter().flatten() {
        out.finish()?;
    }
    Ok(())
}

/// A container's FASTQ: its first group of records, the text of the groups after it but the
/// last (compressed for .gz outputs), and its last group, if there are two or more.
#[derive(Default)]
struct FastqPart {
    head: Vec<mmst::Record>,
    text: [Vec<u8>; 3],
    tail: Option<Vec<mmst::Record>>,
}

/// How `mmst fastq` writes: output slot 0 (everything, or -0 when split), 1 (-1) and 2 (-2).
#[derive(Clone, Copy)]
struct FastqFormat<'a> {
    split: bool,
    open: &'a [bool],
    gz: &'a [bool],
    suffix: bool,
    level: u32,
}

impl FastqFormat<'_> {
    /// Appends the records samtools keeps from a group of neighbouring records with one name.
    fn group(&self, text: &mut [Vec<u8>; 3], group: &[&mmst::Record]) {
        for r in fastq_pick(group).into_iter().flatten() {
            let k = if self.split { read_part(r) } else { 0 };
            if self.open[k] {
                mmst::stats::format_fastq(&mut text[k], r, self.suffix);
            }
        }
    }

    fn compress(&self, text: &mut [Vec<u8>; 3]) {
        for k in 0..3 {
            if self.gz[k] && !text[k].is_empty() {
                let mut c = Vec::with_capacity(text[k].len() / 3);
                mmst::bgzf::compress(&text[k], self.level, &mut c);
                text[k] = c;
            }
        }
    }

    /// Writes one group (from the sink, in file order).
    fn write(&self, outs: &mut [Option<Out>], group: &[mmst::Record]) -> std::io::Result<()> {
        if group.is_empty() {
            return Ok(());
        }
        let mut text: [Vec<u8>; 3] = Default::default();
        self.group(&mut text, &group.iter().collect::<Vec<_>>());
        self.compress(&mut text);
        for (k, t) in text.iter().enumerate() {
            if let Some(out) = outs[k].as_mut() {
                out.w.write_all(t)?;
            }
        }
        Ok(())
    }
}

/// samtools' read part (bam_fastq.c, which_readpart): 1 for read 1 only, 2 for read 2 only,
/// 0 otherwise.
fn read_part(r: &mmst::Record) -> usize {
    match r.flag & 0xC0 {
        0x40 => 1,
        0x80 => 2,
        _ => 0,
    }
}

/// What samtools fastq keeps of neighbouring records with the same name (samtools 1.20
/// bam_fastq.c, bam2fq_mainloop and flush_rec): for each read part, the first copy with base
/// qualities, or else the first copy; written read 1, read 2, then the rest, whatever their
/// order in the file.
fn fastq_pick<'a>(group: &[&'a mmst::Record]) -> [Option<&'a mmst::Record>; 3] {
    let (mut best, mut score) = ([None; 3], [0u8; 3]);
    for &r in group {
        let part = read_part(r);
        // htslib looks at the first quality, where 0xff means none
        let s = match r.qual.first() {
            Some(&q) => 1 + u8::from(q != 0xff),
            None => 1 + u8::from(r.seq.is_empty()),
        };
        if score[part] < s {
            score[part] = s;
            best[part] = Some(r);
        }
    }
    [best[1], best[2], best[0]]
}

fn run_contacts(file: &str, o: ContactOptions, summary: bool, prov: &mmio::Provenance) -> mmst::Result<()> {
    let mut r = open(file)?;
    let names: Vec<String> = r.header.refs.iter().map(|x| x.0.clone()).collect();
    let mut w = BufWriter::new(std::io::stdout().lock());
    if !summary {
        stamp(&mut w, prov)?;
    }
    let mut n = 0u64;
    let st = contacts(&mut r, &o, |cs| {
        n += cs.len() as u64;
        if !summary {
            for c in cs {
                let _ = writeln!(
                    w,
                    "{}\t{}\t{}\t{}",
                    names[c.r1 as usize], c.p1, names[c.r2 as usize], c.p2
                );
            }
        }
    })?;
    w.flush()?;
    step!(
        "{} containers, {} records, {} primary ({} paired), {} duplicates, {} below MAPQ, {} pair + {} chimeric contacts",
        st.containers,
        st.records,
        st.primary,
        st.paired,
        st.duplicates,
        st.low_mapq,
        st.pair_contacts,
        st.chimeric_contacts,
    );
    Ok(())
}

fn blocks(file: &str, limit: usize, prov: &mmio::Provenance) -> mmst::Result<()> {
    let mut r = open(file)?;
    let total = std::fs::metadata(file)?.len();
    let progress = mmio::log::progress("reading", Some(total), Unit::Bytes);
    let mut at = 0;
    // content id -> (method -> (blocks, compressed bytes, raw bytes))
    let mut m: BTreeMap<(u8, i32), BTreeMap<&'static str, (u64, u64, u64)>> = BTreeMap::new();
    let mut seen = 0;
    while let Some(c) = r.next_container()? {
        if seen >= limit {
            break;
        }
        seen += 1;
        let now = r.position()?;
        progress.add(now.saturating_sub(at));
        at = now;
        let mut cur = mmst::io::Cursor::new(&c.data);
        while !cur.is_empty() {
            let b = mmst::block::read_block(&mut cur, true)?;
            let e = m
                .entry((b.content_type, b.content_id))
                .or_default()
                .entry(mmst::block::method_name(b.method))
                .or_default();
            e.0 += 1;
            e.1 += b.data.len() as u64;
            e.2 += b.raw_size as u64;
        }
    }
    progress.finish();
    let mut w = BufWriter::new(std::io::stdout().lock());
    stamp(&mut w, prov)?;
    writeln!(w, "type\tcontent_id\tmethod\tblocks\tbytes\traw_bytes")?;
    for ((t, id), ms) in m {
        for (meth, (n, b, rb)) in ms {
            writeln!(w, "{t}\t{id}\t{meth}\t{n}\t{b}\t{rb}")?;
        }
    }
    Ok(w.flush()?)
}
