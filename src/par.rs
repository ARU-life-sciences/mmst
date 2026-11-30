//! Parallel record processing: a reader thread stays a couple of batches
//! of containers ahead, containers are decoded and processed on rayon's
//! pool, and results come back in file order.

use crate::cram::{Container, Reader, Record, Want, decode_slice};
use crate::error::Result;
use rayon::prelude::*;
use std::io::Read;

/// Decodes `want` from every container and runs `per` on each container's
/// records (in parallel); `sink` gets the results in file order and returns
/// `false` to stop early (the rest of the file is then not read).
pub fn for_each_container<R, T, F, S>(
    reader: &mut Reader<R>,
    batch: usize,
    want: &Want,
    per: F,
    mut sink: S,
) -> Result<()>
where
    R: Read + Send,
    T: Send,
    F: Fn(&Container, Vec<Record>) -> Result<T> + Sync,
    S: FnMut(T) -> bool,
{
    let bsz = batch.max(1);
    let (tx, rx) = std::sync::mpsc::sync_channel::<Result<Vec<Container>>>(2);
    std::thread::scope(|sc| {
        sc.spawn(move || {
            loop {
                let mut b = Vec::with_capacity(bsz);
                let mut end = false;
                while b.len() < bsz {
                    match reader.next_container() {
                        Ok(Some(c)) => b.push(c),
                        Ok(None) => {
                            end = true;
                            break;
                        }
                        Err(e) => {
                            let _ = tx.send(Err(e));
                            return;
                        }
                    }
                }
                if !b.is_empty() && tx.send(Ok(b)).is_err() {
                    return;
                }
                if end {
                    return;
                }
            }
        });
        for msg in rx {
            let b = msg?;
            let res: Vec<Result<T>> = b
                .par_iter()
                .map(|c| {
                    let mut recs = Vec::new();
                    if c.n_records > 0 {
                        let (ch, slices) = c.parse()?;
                        for s in &slices {
                            recs.extend(decode_slice(&ch, s, want)?);
                        }
                    }
                    per(c, recs)
                })
                .collect();
            for r in res {
                if !sink(r?) {
                    return Ok(());
                }
            }
        }
        Ok(())
    })
}
