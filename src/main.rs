//! mmst command line: `view` (SAM), `contacts`, `blocks`.

use mmst::cram::Want;
use mmst::hic::{ContactOptions, contacts};
use std::collections::BTreeMap;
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
        println!("{page}");
        return;
    }
    // options against the command's list; the rest is FILE and regions
    let mut given: Vec<(&str, Option<&str>)> = Vec::new();
    let mut positional: Vec<&str> = Vec::new();
    let mut i = 1;
    while i < args.len() {
        let a = args[i].as_str();
        if a.starts_with('-') && a != "-" {
            let Some(&(name, value)) = spec.iter().find(|(n, _)| *n == a) else {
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
    let res = match cmd {
        "view" => view(
            file,
            &ViewOpts {
                reference: opt("-T").map(String::from),
                header: flag("-h"),
                header_only: flag("-H"),
                limit: opt("-n")
                    .map(|n| n.parse().unwrap_or_else(|_| die("bad -n")))
                    .unwrap_or(u64::MAX),
                regions,
                out: opt("-o").map(String::from),
                write_index: flag("--write-index"),
                level: opt("-l")
                    .map(|n| n.parse().unwrap_or_else(|_| die("bad -l")))
                    .unwrap_or(5),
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
            },
            prov,
        ),
        "contacts" => run_contacts(
            file,
            ContactOptions {
                min_mapq: opt("-q")
                    .map(|q| q.parse().unwrap_or_else(|_| die("bad -q")))
                    .unwrap_or(10),
                keep_duplicates: flag("--keep-dup"),
                chimeric: !flag("--no-chimeric"),
                ..Default::default()
            },
            flag("--summary"),
            prov,
        ),
        "flagstat" => flagstat(file, prov),
        "idxstats" => idxstats(file, prov),
        "depth" => depth(
            file,
            opt("-w")
                .map(|n| n.parse().unwrap_or_else(|_| die("bad -w")))
                .unwrap_or(10_000),
            opt("-Q")
                .map(|n| n.parse().unwrap_or_else(|_| die("bad -Q")))
                .unwrap_or(0),
            opt("-F").map(parse_flags).unwrap_or(0x704),
            prov,
        ),
        "fastq" => fastq(
            file,
            &FastqOpts {
                reference: opt("-T"),
                // as samtools: /1 /2 unless -n, but not when reads 1 and 2
                // go to their own files, unless -N
                suffix: flag("-N") || (!flag("-n") && opt("-1").is_none() && opt("-2").is_none()),
                exclude: opt("-F").map(parse_flags).unwrap_or(0x900),
                out: opt("-o"),
                read1: opt("-1"),
                read2: opt("-2"),
                other: opt("-0"),
                level: opt("-l")
                    .map(|n| n.parse().unwrap_or_else(|_| die("bad -l")))
                    .unwrap_or(3),
            },
        ),
        "index" => {
            let t0 = std::time::Instant::now();
            mmst::index::build(file).and_then(|c| {
                c.write(
                    opt("-o")
                        .map(String::from)
                        .unwrap_or_else(|| format!("{file}.crai")),
                )?;
                eprintln!(
                    "mmst: {} index lines in {:.1}s",
                    c.0.len(),
                    t0.elapsed().as_secs_f64()
                );
                Ok(())
            })
        }
        "blocks" => blocks(
            file,
            opt("-c")
                .map(|n| n.parse().unwrap_or(usize::MAX))
                .unwrap_or(usize::MAX),
            prov,
        ),
        _ => unreachable!("commands are checked above"),
    };
    match res {
        Err(mmst::Error::Io(e)) if e.kind() == std::io::ErrorKind::BrokenPipe => {}
        Err(e) => die(&e.to_string()),
        Ok(()) => {}
    }
}

struct ViewOpts {
    regions: Vec<String>,
    /// write CRAM here instead of SAM to stdout
    out: Option<String>,
    write_index: bool,
    level: u32,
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

/// Converts any input to CRAM, encoding containers on all threads.
fn write_cram(file: &str, out: &str, o: &ViewOpts, prov: &mmio::Provenance) -> mmst::Result<()> {
    use mmst::Source;
    let t0 = std::time::Instant::now();
    let r = open_any(file)?;
    let mut header = r.header().clone();
    // a CRAM file always gets the record (unless it is off)
    if prov.is_on() {
        header.text = with_provenance(&header.text, prov);
    }
    let mut r = Headed { inner: r, header: header.clone() };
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
        level: o.level,
    };
    let out_file = BufWriter::with_capacity(4 << 20, std::fs::File::create(out)?);
    let (n, index) = mmst::write::convert_with(&mut r, &ctx, out_file, &wo, |rec| o.keep(rec))?;
    if o.write_index {
        index.write(format!("{out}.crai"))?;
    }
    eprintln!(
        "mmst: wrote {n} records to {out} in {:.1}s",
        t0.elapsed().as_secs_f64()
    );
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
    path.map(mmst::Fasta::open).transpose()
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

/// A reader whose header is replaced (with provenance added): the CRAM writer takes the header
/// it writes from its input.
struct Headed<S> {
    inner: S,
    header: mmst::SamHeader,
}

impl<S: mmst::Source> mmst::Source for Headed<S> {
    type Chunk = S::Chunk;
    fn header(&self) -> &mmst::SamHeader {
        &self.header
    }
    fn next_chunk(&mut self, want: &Want) -> mmst::Result<Option<Self::Chunk>> {
        self.inner.next_chunk(want)
    }
    fn decode(chunk: &Self::Chunk, want: &Want, ctx: &mmst::Context, out: &mut mmst::Records) -> mmst::Result<()> {
        S::decode(chunk, want, ctx, out)
    }
}

fn view(file: &str, o: &ViewOpts, prov: &mmio::Provenance) -> mmst::Result<()> {
    use mmst::Source;
    if let Some(out) = &o.out {
        if !out.ends_with(".cram") {
            die("-o writes CRAM (OUT.cram); SAM goes to stdout");
        }
        return write_cram(file, out, o, prov);
    }
    let mut r = open_any(file)?;
    let header = r.header().clone();
    let mut w = BufWriter::with_capacity(1 << 20, std::io::stdout().lock());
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
        let mmst::AnyReader::Cram(r) = &mut r else {
            die("regions need a CRAM file and its .crai index");
        };
        let crai = mmst::index::Crai::read(format!("{file}.crai"))?;
        let mut n = 0u64;
        for reg in &o.regions {
            let Some(region) = mmst::index::Region::parse(reg, &header) else {
                die(&format!("unknown region {reg}"));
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
                // cut at the limit-th line
                let mut lines = 0;
                let cut = out.iter().position(|&b| {
                    lines += (b == b'\n') as u64;
                    lines == o.limit - n
                });
                &out[..cut.map_or(out.len(), |i| i + 1)]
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
    let r = mmst::open_cram(file)?;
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
    Ok(match mmst::open(file)? {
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
    use mmst::Source;
    let mut r = open_any(file)?;
    let header = r.header().clone();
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
                w: Box::new(BufWriter::with_capacity(1 << 20, std::fs::File::create(p)?)),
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
    use mmst::Source;
    let mut r = open_any(file)?;
    let header = r.header().clone();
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
    let t0 = std::time::Instant::now();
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
    eprintln!(
        "mmst: {} containers, {} records, {} primary ({} paired), {} duplicates, {} below MAPQ, {} pair + {} chimeric contacts in {:.1}s",
        st.containers,
        st.records,
        st.primary,
        st.paired,
        st.duplicates,
        st.low_mapq,
        st.pair_contacts,
        st.chimeric_contacts,
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}

fn blocks(file: &str, limit: usize, prov: &mmio::Provenance) -> mmst::Result<()> {
    let mut r = open(file)?;
    // content id -> (method -> (blocks, compressed bytes, raw bytes))
    let mut m: BTreeMap<(u8, i32), BTreeMap<&'static str, (u64, u64, u64)>> = BTreeMap::new();
    let mut seen = 0;
    while let Some(c) = r.next_container()? {
        if seen >= limit {
            break;
        }
        seen += 1;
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
