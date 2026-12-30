//! Letting single workers end: they give back what they have not begun.
use super::files::{Life, Queue, Worker, read_json};
use anyhow::{Result, bail};
use serde::{Deserialize, Serialize};
use std::path::Path;

/// The content of `workers/ID.drain`.
#[derive(Clone, Copy, Default, Serialize, Deserialize)]
pub(super) struct Request {
    /// Downloads go back too if less than this part of them is here.
    #[serde(default)]
    pub now_if_under: f64,
}

/// What a worker was asked, by a file or by a signal.
pub(super) fn requested(queue: &Queue, worker: &str) -> Option<Request> {
    let file = queue.drain_file(worker);
    if file.exists() {
        return Some(read_json(&file).unwrap_or_default());
    }
    rnaa_storage::signals::drain_requested().then(Request::default)
}

/// A worker is named by its identifier, its node or its batch job.
fn is_meant(worker: &Worker, name: &str) -> bool {
    let node = worker.node.split('.').next();
    [&worker.id, &worker.node].contains(&&name.to_owned())
        || worker.job.as_deref() == Some(name)
        || node == Some(name)
}

pub(super) fn run(directory: &Path, names: &[String], share: Option<f64>) -> Result<()> {
    let request = Request {
        now_if_under: share.unwrap_or_default(),
    };
    if !(0.0..=1.0).contains(&request.now_if_under) {
        bail!("--now-if-under takes a part between 0 and 1, such as 0.3");
    }
    let (queue, _) = Queue::open(directory)?;
    let workers: Vec<_> = queue
        .workers(queue.now()?)?
        .into_iter()
        .filter(|(_, life)| *life != Life::Gone)
        .map(|(worker, _)| worker)
        .collect();
    for name in names {
        if !workers.iter().any(|worker| is_meant(worker, name)) {
            let known: Vec<_> = workers.iter().map(|worker| worker.id.as_str()).collect();
            bail!(
                "no active worker is called {name}; there are: {}",
                known.join(", ")
            );
        }
    }
    let meant = |worker: &&Worker| names.iter().any(|name| is_meant(worker, name));
    let mut old = Vec::new();
    for worker in workers.iter().filter(meant) {
        if worker.can_drain {
            queue.write_json(&queue.drain_file(&worker.id), &request)?;
            println!("draining\t{}\t{} runs", worker.id, worker.runs.len());
        } else {
            old.push(format!("{} (RNAA {})", worker.id, worker.rnaa_version));
        }
    }
    if !old.is_empty() {
        bail!(
            "workers before 0.15.0 do not know this: {}. Cancel their jobs instead; they give all their runs back then",
            old.join(", ")
        );
    }
    Ok(())
}
