//! BGZF size and speed per compression level on a file (single thread).
use std::io::Read;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mut data = Vec::new();
    std::fs::File::open(&a[1]).unwrap().read_to_end(&mut data).unwrap();
    for level in [1, 2, 3, 4, 5, 6] {
        let t = std::time::Instant::now();
        let mut out = Vec::new();
        mmst::bgzf::compress(&data, level, &mut out);
        let s = t.elapsed().as_secs_f64();
        println!("level {level}: ratio {:.3}, {:.0} MB/s", out.len() as f64 / data.len() as f64, data.len() as f64 / s / 1e6);
    }
}
