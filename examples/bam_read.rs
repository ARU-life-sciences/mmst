//! Times BAM reading in parts, to see what limits it.
//!
//!     cargo run --release --example bam_read -- chunks FILE.bam
//!     cargo run --release --example bam_read -- inflate FILE.bam
//!
//! `chunks` reads the file with `bam::Reader` (records cut, not decoded);
//! `inflate` loads the file and inflates every block on all threads, which
//! is as fast as this inflater can go.

use rayon::prelude::*;
use std::time::Instant;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    let (mode, path) = (args[1].as_str(), &args[2]);
    let t = Instant::now();
    let bytes: usize = match mode {
        "chunks" => {
            let f = std::io::BufReader::with_capacity(1 << 20, std::fs::File::open(path)?);
            let mut r = mmst::bam::Reader::new(f)?;
            let mut n = 0;
            while let Some(c) = r.next_chunk()? {
                n += c.0.len();
            }
            n
        }
        "inflate" => {
            let data = std::fs::read(path)?;
            let loaded = t.elapsed().as_secs_f64();
            let mut blocks = Vec::new();
            let mut at = 0;
            while at + 18 <= data.len() {
                let n = u16::from_le_bytes([data[at + 16], data[at + 17]]) as usize + 1;
                blocks.push(&data[at..at + n]);
                at += n;
            }
            let t2 = Instant::now();
            let n = blocks
                .par_iter()
                .map_init(
                    || (flate2::Decompress::new(false), vec![0u8; 1 << 16]),
                    |(d, out), b| {
                        d.reset(false);
                        d.decompress(&b[18..b.len() - 8], out, flate2::FlushDecompress::Finish).expect("inflate");
                        d.total_out() as usize
                    },
                )
                .sum();
            eprintln!("loaded in {loaded:.1} s; inflated in {:.1} s", t2.elapsed().as_secs_f64());
            n
        }
        _ => return Err("mode is chunks or inflate".into()),
    };
    let s = t.elapsed().as_secs_f64();
    println!("{mode}\t{bytes}\t{s:.1} s\t{:.2} GB/s", bytes as f64 / s / 1e9);
    Ok(())
}
