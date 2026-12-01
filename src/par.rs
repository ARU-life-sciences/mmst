//! Parallel record processing: a reader thread stays a couple of batches
//! of containers ahead, containers are decoded and processed on rayon's
//! pool, and results come back in file order.

use crate::cram::{Container, Context, Reader, Record, Records, Want, decode_slice_into};
use std::cell::RefCell;

thread_local! {
    static BUF: RefCell<Records> = RefCell::new(Records::new());
}

/// Decodes a container into this thread's record buffer and runs `per` on it.
fn with_records<T>(c: &Container, want: &Want, ctx: &Context, per: impl FnOnce(&[Record]) -> Result<T>) -> Result<T> {
    BUF.with(|b| {
        let mut b = b.borrow_mut();
        b.clear();
        if c.n_records > 0 {
            let (ch, slices) = c.parse()?;
            for s in &slices {
                decode_slice_into(&ch, s, want, ctx, &mut b)?;
            }
        }
        per(&b)
    })
}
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
    F: Fn(&Container, &[Record]) -> Result<T> + Sync,
    S: Fn(T) -> bool + Sync,
{
    for_each_container_unordered_with(reader, want, &Context::default(), per, sink)
}

/// [`for_each_container_unordered`] with a header and reference for decoding.
pub fn for_each_container_unordered_with<R, T, F, S>(
    reader: &mut Reader<R>,
    want: &Want,
    ctx: &Context,
    per: F,
    sink: S,
) -> Result<()>
where
    R: Read + Send,
    T: Send,
    F: Fn(&Container, &[Record]) -> Result<T> + Sync,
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
                match reader.next_container_for(want) {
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
            let t = with_records(&c, want, ctx, |recs| per(&c, recs))?;
            if !sink(t) {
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
    sink: S,
) -> Result<()>
where
    R: Read + Send,
    T: Send,
    F: Fn(&Container, &[Record]) -> Result<T> + Sync,
    S: FnMut(T) -> bool,
{
    for_each_container_with(reader, batch, want, &Context::default(), per, sink)
}

/// [`for_each_container`] with a header and reference for decoding.
///
/// Containers go to whichever thread is free, and results are put back in
/// file order before `sink` sees them, so no thread waits for the slowest
/// container of a batch. At most `window` containers (at least two) are in
/// flight between reading and `sink`, which bounds memory.
pub fn for_each_container_with<R, T, F, S>(
    reader: &mut Reader<R>,
    window: usize,
    want: &Want,
    ctx: &Context,
    per: F,
    mut sink: S,
) -> Result<()>
where
    R: Read + Send,
    T: Send,
    F: Fn(&Container, &[Record]) -> Result<T> + Sync,
    S: FnMut(T) -> bool,
{
    use std::sync::mpsc::{channel, sync_channel};
    let window = window.max(2);
    // a permit per container in flight; `sink` hands each back
    let (permit_tx, permit_rx) = sync_channel::<()>(window);
    for _ in 0..window {
        permit_tx.send(()).expect("permits");
    }
    let (work_tx, work_rx) = sync_channel::<(usize, Result<Container>)>(window);
    let (done_tx, done_rx) = channel::<(usize, Result<T>)>();
    let per = &per;
    // `move`: returning early drops the permit sender, which stops the reader
    std::thread::scope(move |sc| {
        sc.spawn(move || {
            for i in 0.. {
                if permit_rx.recv().is_err() {
                    return;
                }
                let msg = match reader.next_container_for(want) {
                    Ok(Some(c)) => Ok(c),
                    Ok(None) => return,
                    Err(e) => Err(e),
                };
                let stop = msg.is_err();
                if work_tx.send((i, msg)).is_err() || stop {
                    return;
                }
            }
        });
        sc.spawn(move || {
            work_rx.into_iter().par_bridge().for_each_with(done_tx, |tx, (i, c)| {
                let r = c.and_then(|c| with_records(&c, want, ctx, |recs| per(&c, recs)));
                let _ = tx.send((i, r));
            });
        });
        let mut next = 0usize;
        let mut pending = std::collections::BTreeMap::new();
        for (i, r) in done_rx {
            pending.insert(i, r);
            while let Some(r) = pending.remove(&next) {
                next += 1;
                if !sink(r?) {
                    return Ok(());
                }
                // the reader may have finished; a closed channel is fine
                let _ = permit_tx.send(());
            }
        }
        Ok(())
    })
}
