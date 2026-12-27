//! Download service lifetime, finite/forever queues and joined child workers.
use super::*;
use std::sync::Mutex;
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
                    return Err(error.context(format!(
                        "download failed for {} requested run(s)",
                        failures.count
                    )));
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
                bail!("download failed for {failed} requested run(s)");
            }
            return Ok(());
        }
        db.recover_jobs()?;
        control.wait(Duration::from_millis(200))?;
    }
}

/// Counts a worker until it ends, also after a panic.
struct Working(Arc<std::sync::atomic::AtomicUsize>);
impl Drop for Working {
    fn drop(&mut self) {
        self.0.fetch_sub(1, std::sync::atomic::Ordering::Release);
    }
}

#[derive(Default)]
struct Failures {
    count: usize,
    first: Option<anyhow::Error>,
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
    let workers = config.download.concurrency.min(runs.len());
    // Workers take runs from the end.
    runs.reverse();
    let queue = Arc::new(Mutex::new(runs));
    let failures = Arc::new(Mutex::new(Failures::default()));
    let project = Arc::new((db.clone(), paths.clone(), config.clone()));
    let shared = Arc::new(Shared::new(config, pipeline));
    let working = Arc::new(std::sync::atomic::AtomicUsize::new(workers));
    let mut batch = DownloadWorker::new(control.clone());
    for _ in 0..workers {
        let queue = Arc::clone(&queue);
        let project = Arc::clone(&project);
        let failures = Arc::clone(&failures);
        let shared = Arc::clone(&shared);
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
                let run = {
                    let mut queue = queue.lock().expect("queue poisoned");
                    queue.pop()
                };
                let Some(run) = run else { break };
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

    batch.spawn("rnaa-download-speed", move |control| {
        rnaa_runtime::usage::sample_network(|| {
            std::thread::sleep(Duration::from_millis(200));
            working.load(std::sync::atomic::Ordering::Acquire) == 0 || control.is_stopped()
        });
        Ok(())
    })?;
    batch.finish()?;
    tracing::debug!("download batch joined");
    control.check()?;
    let mut failures = failures.lock().expect("download failures poisoned");
    Ok(std::mem::take(&mut *failures))
}
