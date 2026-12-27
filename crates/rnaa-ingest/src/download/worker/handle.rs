//! Download services and batches retain their threads through joined shutdown.
use super::*;
use control::Stopped;
use std::panic::{AssertUnwindSafe, catch_unwind, resume_unwind};

#[derive(Debug)]
pub(super) struct WorkerPanicked;

impl std::fmt::Display for WorkerPanicked {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str("download thread panicked")
    }
}
impl std::error::Error for WorkerPanicked {}

#[must_use = "retain the handle until the downloader is joined"]
pub struct DownloadWorker {
    control: Control,
    handles: Vec<thread::JoinHandle<Result<()>>>,
}

/// Start a finite downloader. Dropping the handle cancels only its own
/// attempts and joins every worker; foreign download producers stay alive.
pub fn spawn_worker(
    db: Database,
    paths: ProjectPaths,
    mut config: ProjectConfig,
    concurrency: usize,
) -> Result<DownloadWorker> {
    config.download.concurrency = concurrency;
    spawn(db, paths, config, None)
}

/// Start a downloader that shares its disk limit with the quantification of the
/// same command.
pub fn spawn_worker_for(
    db: Database,
    paths: ProjectPaths,
    config: ProjectConfig,
    pipeline: Arc<Pipeline>,
) -> Result<DownloadWorker> {
    spawn(db, paths, config, Some(pipeline))
}

fn spawn(
    db: Database,
    paths: ProjectPaths,
    config: ProjectConfig,
    pipeline: Option<Arc<Pipeline>>,
) -> Result<DownloadWorker> {
    let mut worker = DownloadWorker::new(Control::default());
    worker.spawn("rnaa-download-service", move |control| {
        run_worker_controlled(db, paths, config, false, pipeline, control)
    })?;
    Ok(worker)
}

impl DownloadWorker {
    pub(super) fn new(control: Control) -> Self {
        Self {
            control,
            handles: Vec::new(),
        }
    }

    pub(super) fn spawn(
        &mut self,
        name: &str,
        work: impl FnOnce(&Control) -> Result<()> + Send + 'static,
    ) -> Result<()> {
        let control = self.control.clone();
        self.handles
            .push(thread::Builder::new().name(name.into()).spawn(move || {
                catch_unwind(AssertUnwindSafe(|| work(&control))).unwrap_or_else(|panic| {
                    if let Err(error) = control.stop() {
                        warn!(%error, "cannot cancel download siblings after panic");
                    }
                    resume_unwind(panic)
                })
            })?);
        Ok(())
    }

    pub fn is_finished(&self) -> bool {
        self.handles.iter().all(thread::JoinHandle::is_finished)
    }
    pub fn cancel(&self) -> Result<()> {
        self.control.stop()
    }
    fn join(&mut self) -> Result<()> {
        let mut failure = None;
        while let Some(handle) = self.handles.pop() {
            match handle.join() {
                Ok(Ok(())) => {}
                Ok(Err(error)) => {
                    failure.get_or_insert(error);
                }
                Err(_) => {
                    failure = Some(WorkerPanicked.into());
                    if let Err(error) = self.cancel() {
                        warn!(%error, "cannot cancel sibling download workers");
                    }
                }
            }
        }
        failure.map_or(Ok(()), Err)
    }
    pub fn finish(mut self) -> Result<()> {
        self.join()
    }
}

impl Drop for DownloadWorker {
    fn drop(&mut self) {
        if self.handles.is_empty() {
            return;
        }
        if let Err(error) = self.cancel() {
            warn!(%error, "cannot cancel download workers during shutdown");
        }
        if let Err(error) = self.join()
            && !error.is::<Stopped>()
        {
            warn!(%error, "download worker ended during shutdown");
        }
    }
}
