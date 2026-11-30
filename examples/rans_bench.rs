//! Decode throughput of every rANS / gzip block in the first N containers.
use std::time::Instant;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let n: usize = a[2].parse().unwrap();
    let mut r = mmst::open_cram(&a[1]).unwrap();
    let mut blocks: Vec<(u8, i32, Vec<u8>, usize)> = Vec::new();
    for _ in 0..n {
        let Some(c) = r.next_container().unwrap() else { break };
        let mut cur = mmst::io::Cursor::new(&c.data);
        while !cur.is_empty() {
            let b = mmst::block::read_block(&mut cur, true).unwrap();
            if b.method == 4 || b.method == 1 {
                blocks.push((b.method, b.content_id, b.data.to_vec(), b.raw_size));
            }
        }
    }
    for m in [4u8, 1] {
        let sel: Vec<_> = blocks.iter().filter(|b| b.0 == m).collect();
        let raw: usize = sel.iter().map(|b| b.3).sum();
        let t = Instant::now();
        for b in &sel {
            let rb = mmst::block::RawBlock { method: b.0, content_type: 4, content_id: b.1, raw_size: b.3, data: &b.2 };
            std::hint::black_box(rb.decode().unwrap());
        }
        let s = t.elapsed().as_secs_f64();
        println!("{}: {} blocks, {:.0} MB raw, {:.2}s, {:.0} MB/s", mmst::block::method_name(m), sel.len(), raw as f64 / 1e6, s, raw as f64 / 1e6 / s);
    }
    // packed decoders must match the reference byte for byte
    let mut bad = 0;
    for b in blocks.iter().filter(|b| b.0 == 4) {
        if mmst::rans::decode_4x8(&b.2).unwrap() != mmst::rans::decode_4x8_reference(&b.2).unwrap() {
            bad += 1;
        }
    }
    println!("packed vs reference: {bad} of {} rANS blocks differ", blocks.iter().filter(|b| b.0 == 4).count());
    // per order for rANS
    for ord in [0u8, 1] {
        let sel: Vec<_> = blocks.iter().filter(|b| b.0 == 4 && b.2.first() == Some(&ord)).collect();
        let raw: usize = sel.iter().map(|b| b.3).sum();
        let t = Instant::now();
        for b in &sel { std::hint::black_box(mmst::rans::decode_4x8(&b.2).unwrap()); }
        let s = t.elapsed().as_secs_f64();
        println!("rans4x8 order {ord}: {} blocks, {:.0} MB raw, {:.0} MB/s", sel.len(), raw as f64 / 1e6, raw as f64 / 1e6 / s.max(1e-9));
    }
}
