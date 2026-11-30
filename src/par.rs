//! Parallel record processing: a reader thread stays a couple of batches
//! of containers ahead, containers are decoded and processed on rayon's
//! pool, and results come back in file order.

use crate::cram::{Container, Reader, Record, Want, decode_slice};
use crate::error::Result;
use rayon::prelude::*;
use std::io::Read;

/// Like [`for_each_container`] but in no particular order and without
/// batch barriers: a reader thread feeds single containers to whichever
/// thread is free (rayon `par_bridge`), so no core waits on the slowest
/// container of a batch. `sink` runs on the worker threads; it returns
/// `false` to stop early (containers already in flight still finish).
pub fn for_each_container_unordered<R, T, F, S>(reader: &mut Reader<R>, want: &Want, per: F, sink: S) -> Result<()>
where
    R: Read + Send,
    T: Send,
    F: Fn(&Container, Vec<Record>) -> Result<T> + Sync,
    S: Fn(T) -> bool + Sync,
{
    use std::sync::atomic::{AtomicBool, Ordering};
    let stop = AtomicBool::new(false);
    let cap = 4 * rayon::current_num_threads().max(1);
    let (tx, rx) = std::sync::mpsc::sync_channel::<Result<Container>>(cap);
    std::thread::scope(|sc| {
        let stop_r = &stop;
        sc.spawn(move || {
            while !stop_r.load(Ordering::Relaxed) {
                match reader.next_container() {
                    Ok(Some(c)) => {
                        if tx.send(Ok(c)).is_err() {
                            return;
                        }
                    }
                    Ok(None) => return,
                    Err(e) => {
                        let _ = tx.send(Err(e));
                        return;
                    }
                }
            }
        });
        let res = rx.into_iter().par_bridge().try_for_each(|msg| -> Result<()> {
            if stop.load(Ordering::Relaxed) {
                return Ok(());
            }
            let c = msg?;
            let mut recs = Vec::new();
            if c.n_records > 0 {
                let (ch, slices) = c.parse()?;
                for s in &slices {
                    recs.extend(decode_slice(&ch, s, want)?);
                }
            }
            if !sink(per(&c, recs)?) {
                stop.store(true, Ordering::Relaxed);
            }
            Ok(())
        });
        stop.store(true, Ordering::Relaxed);
        res
    })
}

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
