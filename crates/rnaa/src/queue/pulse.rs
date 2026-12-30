//! The signs of life of a worker.
use super::files::{Queue, Worker};
use anyhow::Result;
use std::{
    path::PathBuf,
    sync::{Arc, Mutex, atomic::AtomicBool, atomic::Ordering},
    time::{Duration, Instant},
};

const HEARTBEAT: Duration = Duration::from_secs(30);

/// Writes the worker's file regularly, whatever else it does.
pub(super) struct Pulse {
    pub worker: Arc<Mutex<Worker>>,
    stop: Arc<AtomicBool>,
    thread: Option<std::thread::JoinHandle<()>>,
    queue: PathBuf,
}

impl Pulse {
    pub fn start(queue: &Queue, worker: Worker) -> Result<Self> {
        queue.heartbeat(&worker)?;
        let worker = Arc::new(Mutex::new(worker));
        let stop = Arc::new(AtomicBool::new(false));
        let (state, ended, root) = (Arc::clone(&worker), Arc::clone(&stop), queue.root.clone());
        let thread = std::thread::Builder::new()
            .name("rnaa-heartbeat".into())
            .spawn(move || {
                let queue = Queue { root };
                let mut last = Instant::now();
                while !ended.load(Ordering::Relaxed) {
                    std::thread::sleep(Duration::from_millis(200));
                    if last.elapsed() >= HEARTBEAT {
                        let now = state.lock().expect("worker state").clone();
                        if let Err(error) = queue.heartbeat(&now) {
                            tracing::warn!(%error, "the shared storage did not take a sign of life");
                        }
                        last = Instant::now();
                    }
                }
            })?;
        Ok(Self {
            worker,
            stop,
            thread: Some(thread),
            queue: queue.root.clone(),
        })
    }

    pub fn change(&self, change: impl FnOnce(&mut Worker)) {
        change(&mut self.worker.lock().expect("worker state"));
    }
}

impl Drop for Pulse {
    fn drop(&mut self) {
        self.stop.store(true, Ordering::Relaxed);
        if let Some(thread) = self.thread.take() {
            let _ = thread.join();
        }
        self.change(|worker| {
            worker.finished = true;
            worker.runs.clear();
        });
        let last = self.worker.lock().expect("worker state").clone();
        let queue = Queue {
            root: self.queue.clone(),
        };
        if let Err(error) = queue.heartbeat(&last) {
            tracing::warn!(%error, "the end of this worker could not be written");
        }
    }
}
