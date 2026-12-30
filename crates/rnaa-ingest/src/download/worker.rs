//! Download service lifetime, finite/forever queues and joined child workers.
use super::*;
use std::collections::HashSet;
use std::sync::{
    Mutex,
    atomic::{AtomicUsize, Ordering},
};
use tracing::error;
mod control;
mod handle;
pub(super) use control::Control;
pub use handle::{DownloadWorker, spawn_worker, spawn_worker_for};
#[cfg(test)]
mod tests;

pub fn run_worker(
    db: Database,
    paths: ProjectPaths,
    config: ProjectConfig,
    forever: bool,
) -> Result<()> {
    run_worker_controlled(db, paths, config, forever, None, &Control::default())
}

fn run_worker_controlled(
    db: Database,
    paths: ProjectPaths,
    config: ProjectConfig,
    forever: bool,
    pipeline: Option<Arc<Pipeline>>,
    control: &Control,
) -> Result<()> {
    config.download.validate()?;
    let mut deep_check = true;
    config.storage.active_size_limit()?;
    loop {
        control.check()?;
        reconcile_completed(&db, &config, deep_check, control)?;
        deep_check = false;
        db.recover_jobs()?;
        db.recover_generations()?;
        let mut runs = db.list_active_runs_for_progress()?;
        sort_runs(&mut runs, &config);
        let downloading = runs.iter().any(|run| run.state == RunState::Downloading);
        let runs = runs
            .into_iter()
            .filter(|run| DOWNLOAD_READY.contains(&run.state))
            .map(|run| run.run_accession)
            .collect::<Vec<_>>();
        if !runs.is_empty() {
            let failures = run_batch(&db, &paths, &config, runs, pipeline.clone(), control)?;
            if !forever {
                if let Some(error) = failures.first {
                    return Err(error.context(FailedRuns(failures.count)));
                }
                return wait_for_other_workers(&db, control);
            }
        } else if downloading {
            control.wait(Duration::from_millis(200))?;
            continue;
        } else if !forever {
            return Ok(());
        }
        control.wait(Duration::from_secs(30))?;
    }
}

fn wait_for_other_workers(db: &Database, control: &Control) -> Result<()> {
    // A second finite downloader may still own requested work.
    loop {
        let runs = db.list_active_runs_for_progress()?;
        if !runs.iter().any(|run| run.state == RunState::Downloading) {
            let failed = runs
                .iter()
                .filter(|run| run.state == RunState::DownloadFailed)
                .count();
            if failed > 0 {
                return Err(FailedRuns(failed).into());
            }
            return Ok(());
        }
        db.recover_jobs()?;
        control.wait(Duration::from_millis(200))?;
    }
}

/// Counts a worker until it ends, also after a panic.
struct Working(Arc<AtomicUsize>);
impl Drop for Working {
    fn drop(&mut self) {
        self.0.fetch_sub(1, Ordering::Release);
    }
}

/// The downloads of some runs failed, and nothing else did.
#[derive(Debug)]
pub struct FailedRuns(pub usize);

impl std::fmt::Display for FailedRuns {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "download failed for {} requested run(s)", self.0)
    }
}

impl std::error::Error for FailedRuns {}

#[derive(Default)]
struct Failures {
    count: usize,
    first: Option<anyhow::Error>,
}

/// Queue runs that were resolved since the batch began.
fn add_new_runs(
    db: &Database,
    config: &ProjectConfig,
    queue: &Mutex<Vec<String>>,
    seen: &Mutex<HashSet<String>>,
) -> Result<bool> {
    let mut runs = db.list_active_runs_for_progress()?;
    sort_runs(&mut runs, config);
    let mut seen = seen.lock().expect("seen runs poisoned");
    let new: Vec<_> = runs
        .into_iter()
        .filter(|run| run.state == RunState::Resolved)
        .map(|run| run.run_accession)
        .filter(|run| seen.insert(run.clone()))
        .collect();
    let found = !new.is_empty();
    let mut queue = queue.lock().expect("queue poisoned");
    queue.splice(0..0, new.into_iter().rev());
    Ok(found)
}

/// Join the whole batch before reporting failures or checking for more work.
fn run_batch(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    mut runs: Vec<String>,
    pipeline: Option<Arc<Pipeline>>,
    control: &Control,
) -> Result<Failures> {
    let workers = if pipeline.is_some() {
        config.download.concurrency.max(config.download.most_files)
    } else {
        config.download.concurrency.min(runs.len())
    };
    let seen = Arc::new(Mutex::new(runs.iter().cloned().collect::<HashSet<_>>()));
    let fetching = Arc::new(AtomicUsize::new(0));
    // Workers take runs from the end.
    runs.reverse();
    let queue = Arc::new(Mutex::new(runs));
    let failures = Arc::new(Mutex::new(Failures::default()));
    let project = Arc::new((db.clone(), paths.clone(), config.clone()));
    let shared = Arc::new(Shared::new(config, pipeline));
    let working = Arc::new(AtomicUsize::new(workers));
    let mut batch = DownloadWorker::new(control.clone());
    for _ in 0..workers {
        let queue = Arc::clone(&queue);
        let project = Arc::clone(&project);
        let failures = Arc::clone(&failures);
        let shared = Arc::clone(&shared);
        let (seen, fetching) = (Arc::clone(&seen), Arc::clone(&fetching));
        let working = Working(Arc::clone(&working));
        batch.spawn("rnaa-download", move |control| {
            let _working = working;
            let (db, paths, config) = &*project;
            loop {
                if control.is_stopped() {
                    break;
                }
                // Only an owned run that needs fresh writes checks active
                // storage. An empty queue and verified reuse never wait.
                let more = shared.pipeline.as_ref().is_none_or(|pipeline| {
                    fetching.load(Ordering::Acquire) < pipeline.files(&config.download)
                });
                let run = more
                    .then(|| queue.lock().expect("queue poisoned").pop())
                    .flatten();
                let Some(run) = run else {
                    // Runs that were resolved meanwhile join the work, as long as
                    // some download of this command goes on.
                    let idle = fetching.load(Ordering::Acquire) == 0;
                    if shared.pipeline.is_none()
                        || !add_new_runs(db, config, &queue, &seen)? && idle
                    {
                        break;
                    }
                    let _ = control.wait(Duration::from_millis(500));
                    continue;
                };
                fetching.fetch_add(1, Ordering::AcqRel);
                let _fetching = Working(Arc::clone(&fetching));
                let attempt = || {
                    let _room = match &shared.pipeline {
                        Some(pipeline) => pipeline.wait(db, paths, config, &run, control)?,
                        None => None,
                    };
                    process_run_controlled(db, paths, config, &run, control, &shared)
                };
                if let Err(err) = attempt() {
                    error!("download failed for {run}: {err:#}");
                    let mut failures = failures.lock().expect("download failures poisoned");
                    failures.count += 1;
                    failures.first.get_or_insert_with(|| err.context(run));
                }
            }
            Ok(())
        })?;
    }

    let files = {
        let (shared, config) = (Arc::clone(&shared), config.download.clone());
        move || match &shared.pipeline {
            Some(pipeline) => pipeline.files(&config),
            None => config.concurrency,
        }
    };
    let mut recorder = super::live::Recorder::new(paths);
    batch.spawn("rnaa-download-speed", move |control| {
        rnaa_runtime::usage::sample_network(|| {
            std::thread::sleep(Duration::from_millis(200));
            recorder.update(files());
            working.load(Ordering::Acquire) == 0 || control.is_stopped()
        });
        Ok(())
    })?;
    batch.finish()?;
    tracing::debug!("download batch joined");
    control.check()?;
    let mut failures = failures.lock().expect("download failures poisoned");
    Ok(std::mem::take(&mut *failures))
}
