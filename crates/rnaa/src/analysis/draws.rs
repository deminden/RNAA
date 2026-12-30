//! Bootstrap samples of several runs at the same time.
use anyhow::Result;
use std::{
    path::Path,
    sync::{Mutex, atomic::AtomicUsize, atomic::Ordering},
    time::Instant,
};

/// Threads that one run uses well.
pub(crate) const RUN_THREADS: usize = 8;

/// Runs at the same time, as far as threads and memory allow.
pub(crate) fn workers(threads: usize, bytes_each: u64, memory: u64, runs: usize) -> usize {
    (threads / RUN_THREADS)
        .min(usize::try_from(memory / bytes_each.max(1)).unwrap_or(usize::MAX))
        .clamp(1, runs.max(1))
}

/// Call `draw` with each item and its share of the threads. The first error ends it.
pub(crate) fn each<T: Sync>(
    items: &[T],
    threads: usize,
    workers: usize,
    name: impl Fn(&T) -> &str + Sync,
    draw: impl Fn(&T, usize) -> Result<()> + Sync,
) -> Result<()> {
    let started = Instant::now();
    let (next, done) = (AtomicUsize::new(0), AtomicUsize::new(0));
    let failed = Mutex::new(None);
    std::thread::scope(|scope| {
        for worker in 0..workers {
            let share = threads / workers + usize::from(worker < threads % workers);
            let (next, done, failed, name, draw) = (&next, &done, &failed, &name, &draw);
            scope.spawn(move || {
                while let Some(item) = items.get(next.fetch_add(1, Ordering::Relaxed)) {
                    if let Err(error) = draw(item, share.max(1)) {
                        next.store(items.len(), Ordering::Relaxed);
                        failed.lock().unwrap().get_or_insert(error);
                        return;
                    }
                    let done = done.fetch_add(1, Ordering::Relaxed) + 1;
                    rnaa_storage::activity::set(
                        "drawing bootstrap samples",
                        Some((done as u64, items.len() as u64)),
                    );
                    eprintln!(
                        "bootstrap samples\t{done}/{}\t{}\t{:.0} s",
                        items.len(),
                        name(item),
                        started.elapsed().as_secs_f64()
                    );
                }
            });
        }
    });
    failed.into_inner().unwrap().map_or(Ok(()), Err)
}

/// The most memory that a run needs for its samples.
pub(crate) fn bytes_each<'a>(
    classes: impl IntoIterator<Item = &'a Path>,
    samples: (u32, bool),
) -> Result<u64> {
    let mut most = 0;
    for path in classes {
        most = most.max(rnaa_ingest::quant::classes::RunClasses::draw_bytes(
            path, samples,
        )?);
    }
    Ok(most)
}
