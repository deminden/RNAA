//! What a worker does now, and which one receives its files slowly.
use super::files::Worker;
use rnaa_runtime::usage::speed;
use rnaa_storage::RunState;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Written with the signs of life, so that it is up to half a minute old.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub(super) struct Live {
    /// While files arrived, in the last ten minutes.
    pub megabytes_per_second: f64,
    /// Seconds of these minutes in which files arrived, and all that were measured.
    pub receiving_seconds: f64,
    pub measured_seconds: f64,
    pub connections: usize,
    /// Runs by what they do.
    pub not_begun: usize,
    pub downloading: usize,
    pub ready: usize,
    pub counting: usize,
    /// Of those that the worker has.
    pub threads_used: usize,
    /// Part of its processor time that no program of this worker used in the last hour,
    /// and the seconds of it that were measured.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub unused_cpu_share: Option<f64>,
    pub processor_seconds: f64,
    pub free_disk_mb: u64,
    /// Reads of finished runs that are still there.
    pub finished_reads_mb: u64,
    /// Whether it takes no more runs as the disk has no room for them.
    pub short_of_disk: bool,
    /// Why no file arrives, if none does.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub waits_for: Option<String>,
    /// The run whose bootstrap samples it draws.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub drawing: Option<String>,
}

impl Live {
    pub fn add(&mut self, state: Option<RunState>) {
        *match state {
            None | Some(RunState::Resolved | RunState::DownloadFailed) => &mut self.not_begun,
            Some(RunState::Downloading) => &mut self.downloading,
            Some(
                RunState::ExtractRunning | RunState::PreprocessRunning | RunState::QuantRunning,
            ) => &mut self.counting,
            Some(_) => &mut self.ready,
        } += 1;
    }
}

/// Processor time that the counting workers did not use in the last hour, and how many
/// workers know it.
pub(super) fn unused(workers: &[Worker]) -> Option<(f64, usize)> {
    let (mut free, mut all, mut known) = (0.0, 0.0, 0);
    for worker in workers {
        if let Some(live) = &worker.live
            && let Some(share) = live.unused_cpu_share
        {
            let time = worker.limits.cpu_threads as f64 * live.processor_seconds;
            free += share * time;
            all += time;
            known += 1;
        }
    }
    (all > 0.0).then_some((free / all, known))
}

/// A speed over less time says little.
const ENOUGH_SECONDS: f64 = 20.0;
const SLOWER: f64 = 5.0;

/// A worker that receives its files much slower than the others.
#[derive(Debug, PartialEq, Serialize)]
pub(super) struct Slow {
    worker: String,
    node: String,
    megabytes_per_second: f64,
    /// The median of the others.
    others: f64,
}

/// What all workers together wait for now, and those with a slow network.
pub(super) fn look(workers: &[Worker]) -> (BTreeMap<String, usize>, Vec<Slow>) {
    let mut waiting = BTreeMap::new();
    let mut speeds = Vec::new();
    for worker in workers {
        let Some(live) = &worker.live else {
            continue;
        };
        if let Some(reason) = &live.waits_for {
            *waiting.entry(reason.clone()).or_default() += 1;
        }
        if live.receiving_seconds >= ENOUGH_SECONDS {
            speeds.push((live.megabytes_per_second, worker));
        }
    }
    speeds.sort_by(|a, b| a.0.total_cmp(&b.0));
    let slow = speeds
        .iter()
        .enumerate()
        .filter_map(|(place, (own, worker))| {
            let others: Vec<_> = speeds.iter().map(|(speed, _)| *speed).collect();
            let others = [&others[..place], &others[place + 1..]].concat();
            let middle = others.len() / 2;
            let median = match others.len() {
                0 => return None,
                length if length % 2 == 1 => others[middle],
                _ => f64::midpoint(others[middle - 1], others[middle]),
            };
            (own * SLOWER < median && worker.live.as_ref()?.downloading > 0).then(|| Slow {
                worker: worker.id.clone(),
                node: worker.node.clone(),
                megabytes_per_second: *own,
                others: median,
            })
        });
    (waiting, slow.collect())
}

impl std::fmt::Display for Slow {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{} fetches {}, others {}; consider another node, and `rnaa queue drain QUEUE {}` for this one",
            self.node,
            speed(self.megabytes_per_second),
            speed(self.others),
            self.worker
        )
    }
}

/// One line for each worker.
pub(super) fn print(workers: &[Worker]) {
    if workers.iter().all(|worker| worker.live.is_none()) {
        return;
    }
    println!(
        "worker\tspeed\treceiving\tconnections\tnot_begun\tdownloading\tready\tcounting\tthreads\tfree_disk\tof_finished_runs\twaits_for\tunused_cpu"
    );
    for worker in workers {
        if worker.only_draws {
            let run = worker
                .live
                .as_ref()
                .and_then(|live| live.drawing.as_deref());
            println!(
                "{}\tonly draws, now {}",
                worker.id,
                run.unwrap_or("nothing")
            );
            continue;
        }
        let Some(live) = &worker.live else {
            println!("{}\tRNAA {} does not tell", worker.id, worker.rnaa_version);
            continue;
        };
        let received = match live.measured_seconds {
            0.0 => ["-".into(), "-".into()],
            all => [
                speed(live.megabytes_per_second),
                format!("{:.0}% of the time", 100.0 * live.receiving_seconds / all),
            ],
        };
        println!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{} of {}\t{} GB\t{:.1} GB\t{}{}{}{}\t{}",
            worker.id,
            received.join("\t"),
            live.connections,
            live.not_begun,
            live.downloading,
            live.ready,
            live.counting,
            live.threads_used,
            worker.limits.cpu_threads,
            live.free_disk_mb / 1024,
            live.finished_reads_mb as f64 / 1024.0,
            live.waits_for.as_deref().unwrap_or("-"),
            if live.short_of_disk {
                " (no disk for more runs)"
            } else {
                ""
            },
            if live.drawing.is_some() {
                " (drawing)"
            } else {
                ""
            },
            if worker.draining { " (draining)" } else { "" },
            live.unused_cpu_share
                .map_or_else(|| "-".into(), |share| format!("{:.0}%", 100.0 * share)),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn worker(node: &str, megabytes_per_second: f64, receiving_seconds: f64) -> Worker {
        Worker {
            id: format!("{node}-1"),
            node: node.into(),
            live: Some(Live {
                megabytes_per_second,
                receiving_seconds,
                downloading: 1,
                waits_for: (receiving_seconds == 0.0).then(|| "counting".into()),
                ..Live::default()
            }),
            ..Worker::default()
        }
    }

    #[test]
    fn unused_processors_count_by_their_time() {
        let with = |threads, processor_seconds, share| {
            let mut worker = worker("a", 0.0, 0.0);
            worker.limits.cpu_threads = threads;
            let live = worker.live.as_mut().unwrap();
            live.processor_seconds = processor_seconds;
            live.unused_cpu_share = share;
            worker
        };
        let workers = [
            with(4, 3600.0, Some(0.25)),
            with(8, 1800.0, Some(0.75)),
            with(4, 0.0, None),
        ];
        assert_eq!(unused(&workers), Some((0.5, 2)));
        assert_eq!(unused(&workers[2..]), None);
    }

    #[test]
    fn a_worker_with_a_slow_network_is_named() {
        let mut workers = vec![
            worker("a", 36.0, 300.0),
            worker("sonic52", 4.6, 300.0),
            worker("b", 30.0, 100.0),
            worker("c", 40.0, 100.0),
            // Too little is known of this one, and nothing of the next.
            worker("d", 0.1, 5.0),
            worker("e", 0.0, 0.0),
            Worker::default(),
        ];
        let (waiting, slow) = look(&workers);
        assert_eq!(waiting, [("counting".into(), 1)].into());
        assert_eq!(slow.len(), 1);
        let text = slow[0].to_string();
        let start = "sonic52 fetches 4.6 MB/s, others 36 MB/s; consider another node";
        assert!(text.starts_with(start), "{text}");
        workers.truncate(2);
        assert_eq!(look(&workers).1.len(), 1);
        workers.remove(0);
        assert!(look(&workers).1.is_empty());
    }
}
