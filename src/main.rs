//! mmst command line: `view` (selected fields as TSV), `contacts`, `blocks`.

use mmst::cram::{Want, decode_slice};
use mmst::hic::{ContactOptions, contacts, tag_int};
use std::collections::BTreeMap;
use std::io::{BufWriter, Write};
use std::process::exit;

const USAGE: &str = "mmst 0.1: minimal SAM/BAM/CRAM toolkit

usage:
  mmst view FILE.cram [-n N]           flag, ref, pos, mapq, mate ref, mate pos, tlen, SA, MQ (TSV)
  mmst contacts FILE.cram [-q MAPQ] [-j THREADS] [--keep-dup] [--no-chimeric] [--summary]
                                       Hi-C contacts: ref1 pos1 ref2 pos2 (TSV)
  mmst blocks FILE.cram [-c N]         compression method and bytes per block content id";

fn die(msg: &str) -> ! {
    eprintln!("mmst: {msg}");
    exit(1)
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() || args[0] == "-h" || args[0] == "--help" {
        println!("{USAGE}");
        return;
    }
    let cmd = args[0].as_str();
    let file = args.get(1).unwrap_or_else(|| die("missing FILE"));
    let opt = |k: &str| args.iter().position(|a| a == k).and_then(|i| args.get(i + 1)).map(|s| s.as_str());
    let flag = |k: &str| args.iter().any(|a| a == k);
    if let Some(j) = opt("-j") {
        let n: usize = j.parse().unwrap_or_else(|_| die("bad -j"));
        rayon::ThreadPoolBuilder::new().num_threads(n).build_global().unwrap_or_else(|e| die(&e.to_string()));
    }
    let res = match cmd {
        "view" => view(file, opt("-n").map(|n| n.parse().unwrap_or(u64::MAX)).unwrap_or(u64::MAX)),
        "contacts" => run_contacts(
            file,
            ContactOptions {
                min_mapq: opt("-q").map(|q| q.parse().unwrap_or_else(|_| die("bad -q"))).unwrap_or(10),
                keep_duplicates: flag("--keep-dup"),
                chimeric: !flag("--no-chimeric"),
                ..Default::default()
            },
            flag("--summary"),
        ),
        "blocks" => blocks(file, opt("-c").map(|n| n.parse().unwrap_or(usize::MAX)).unwrap_or(usize::MAX)),
        _ => die(&format!("unknown command {cmd}\n{USAGE}")),
    };
    if let Err(e) = res {
        die(&e.to_string());
    }
}

fn view(file: &str, limit: u64) -> mmst::Result<()> {
    let mut r = mmst::open_cram(file)?;
    let names: Vec<String> = r.header.refs.iter().map(|x| x.0.clone()).collect();
    let name = |i: i32| if i >= 0 { names.get(i as usize).map(|s| s.as_str()).unwrap_or("?") } else { "*" };
    let want = Want { mapq: true, mate: true, tags: vec![*b"SA", *b"MQ"], ..Default::default() };
    let mut w = BufWriter::new(std::io::stdout().lock());
    let mut n = 0u64;
    'outer: while let Some(c) = r.next_container()? {
        if c.n_records <= 0 {
            continue;
        }
        let (ch, slices) = c.parse()?;
        for s in &slices {
            for rec in decode_slice(&ch, s, &want)? {
                let sa = rec.tag(b"SA").map(|v| String::from_utf8_lossy(v).trim_end_matches('\0').to_string());
                let mq = rec.tags.iter().find(|t| &t.0 == b"MQ").and_then(|t| tag_int(t.1, &t.2));
                writeln!(
                    w,
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    rec.flag,
                    name(rec.ref_id),
                    rec.pos,
                    rec.mapq,
                    name(rec.mate_ref),
                    rec.mate_pos,
                    rec.tlen,
                    sa.as_deref().unwrap_or("-"),
                    mq.map(|q| q.to_string()).unwrap_or_else(|| "-".into())
                )?;
                n += 1;
                if n >= limit {
                    break 'outer;
                }
            }
        }
    }
    Ok(())
}

fn run_contacts(file: &str, o: ContactOptions, summary: bool) -> mmst::Result<()> {
    let mut r = mmst::open_cram(file)?;
    let names: Vec<String> = r.header.refs.iter().map(|x| x.0.clone()).collect();
    let t0 = std::time::Instant::now();
    let mut w = BufWriter::new(std::io::stdout().lock());
    let mut n = 0u64;
    let st = contacts(&mut r, &o, |cs| {
        n += cs.len() as u64;
        if !summary {
            for c in cs {
                let _ = writeln!(w, "{}\t{}\t{}\t{}", names[c.r1 as usize], c.p1, names[c.r2 as usize], c.p2);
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

fn blocks(file: &str, limit: usize) -> mmst::Result<()> {
    let mut r = mmst::open_cram(file)?;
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
            let e = m.entry((b.content_type, b.content_id)).or_default().entry(mmst::block::method_name(b.method)).or_default();
            e.0 += 1;
            e.1 += b.data.len() as u64;
            e.2 += b.raw_size as u64;
        }
    }
    println!("type\tcontent_id\tmethod\tblocks\tbytes\traw_bytes");
    for ((t, id), ms) in m {
        for (meth, (n, b, rb)) in ms {
            println!("{t}\t{id}\t{meth}\t{n}\t{b}\t{rb}");
        }
    }
    Ok(())
}
