//! Download service lifetime, finite/forever queues and joined child workers.
use super::*;
use std::sync::{
    Arc, Mutex,
    atomic::{AtomicUsize, Ordering},
};
use tracing::error;
mod control;
mod handle;
use control::Batch;
pub(super) use control::Control;
pub use handle::DownloadWorker;
#[cfg(test)]
mod tests;

/// How the download queue runs: parallel transfers, whether it waits for new
/// work when empty, and the preferred source.
struct Queue {
    concurrency: usize,
    forever: bool,
    prefer: Option<DownloadPreference>,
}

impl ReqwestDownloader {
    pub fn run_worker(
        &self,
        db: Database,
        paths: ProjectPaths,
        config: ProjectConfig,
        concurrency: usize,
        forever: bool,
        prefer: Option<DownloadPreference>,
    ) -> Result<()> {
        self.run_worker_controlled(
            db,
            paths,
            config,
            Queue {
                concurrency,
                forever,
                prefer,
            },
            &Control::default(),
        )
    }

    fn run_worker_controlled(
        &self,
        db: Database,
        paths: ProjectPaths,
        mut config: ProjectConfig,
        queue: Queue,
        control: &Control,
    ) -> Result<()> {
        let Queue {
            concurrency,
            forever,
            prefer,
        } = queue;
        if let Some(preference) = prefer {
            config.download.prefer = preference;
        }
        config.download.concurrency = concurrency;
        config.download.validate()?;
        if concurrency == 0 {
            bail!("download concurrency must be positive");
        }
        let mut deep_check = true;
        let concurrency = concurrency.max(1);
        storage::limit(&config)?;
        loop {
            control.check()?;
            self.reconcile_completed(&db, &config, deep_check, control)?;
            deep_check = false;
            db.recover_jobs()?;
            db.recover_generations()?;
            let runs = db.list_active_runs_in_states(&[
                RunState::Resolved,
                RunState::DownloadFailed,
                RunState::VerifyFailed,
                RunState::Downloaded,
            ])?;
            if runs.is_empty() {
                if !db
                    .list_active_runs_in_states(&[RunState::Downloading])?
                    .is_empty()
                {
                    control.wait(Duration::from_millis(200))?;
                    continue;
                }
                if forever {
                    control.wait(Duration::from_secs(30))?;
                    continue;
                }
                break;
            }

            let queue = Arc::new(Mutex::new(runs));
            let failures = Arc::new(AtomicUsize::new(0));
            let first_error = Arc::new(Mutex::new(None::<String>));
            let mut batch = Batch::new(control.clone());
            for _ in 0..concurrency {
                let queue = Arc::clone(&queue);
                let db = db.clone();
                let paths = paths.clone();
                let mut config = config.clone();
                if let Some(prefer) = prefer {
                    config.download.prefer = prefer;
                }
                let downloader = self.clone();
                let failures = Arc::clone(&failures);
                let first_error = Arc::clone(&first_error);
                let control = control.clone();
                batch.spawn(move || {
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
                        if let Err(err) =
                            downloader.process_run_controlled(&db, &paths, &config, &run, &control)
                        {
                            error!("download failed for {}: {err:#}", run.run_accession);
                            failures.fetch_add(1, Ordering::Relaxed);
                            let mut first = first_error.lock().expect("failure detail poisoned");
                            if first.is_none() {
                                *first = Some(format!("{}: {err:#}", run.run_accession));
                            }
                        }
                    }
                })?;
            }

            batch.finish()?;
            control.check()?;

            if !forever {
                let failed = failures.load(Ordering::Relaxed);
                if failed > 0 {
                    let detail = first_error.lock().expect("failure detail poisoned");
                    bail!(
                        "download failed for {failed} requested run(s): {}",
                        detail
                            .as_deref()
                            .unwrap_or("inspect run errors with `rnaa status --json`")
                    );
                }
                // A second finite downloader may be finishing other claims. Do
                // not announce completion while it still owns requested work.
                while !db
                    .list_active_runs_in_states(&[RunState::Downloading])?
                    .is_empty()
                {
                    db.recover_jobs()?;
                    control.wait(Duration::from_millis(200))?;
                }
                let failed = db
                    .list_active_runs_in_states(&[
                        RunState::DownloadFailed,
                        RunState::VerifyFailed,
                    ])?
                    .len();
                if failed > 0 {
                    bail!("download failed for {failed} requested run(s)");
                }
                break;
            }
            control.wait(Duration::from_secs(30))?;
        }
        Ok(())
    }
}
