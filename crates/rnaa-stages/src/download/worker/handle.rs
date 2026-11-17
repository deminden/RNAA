//! A pipeline owns its download thread until normal completion or joined shutdown.
use super::*;
use control::Stopped;

#[must_use = "retain the handle until the downloader is joined"]
pub struct DownloadWorker {
    control: Control,
    handle: Option<thread::JoinHandle<Result<()>>>,
}

impl ReqwestDownloader {
    /// Start a finite downloader. Dropping the handle cancels only its own
    /// attempts and joins every worker; foreign download producers stay alive.
    pub fn spawn_worker(
        &self,
        db: Database,
        paths: ProjectPaths,
        config: ProjectConfig,
        concurrency: usize,
    ) -> Result<DownloadWorker> {
        let control = Control::default();
        let owned = control.clone();
        let downloader = self.clone();
        let handle = thread::Builder::new()
            .name("rnaa-download-service".into())
            .spawn(move || {
                downloader.run_worker_controlled(
                    db,
                    paths,
                    config,
                    Queue {
                        concurrency,
                        forever: false,
                        prefer: None,
                    },
                    &owned,
                )
            })?;
        Ok(DownloadWorker {
            control,
            handle: Some(handle),
        })
    }
}

impl DownloadWorker {
    pub fn is_finished(&self) -> bool {
        self.handle
            .as_ref()
            .is_none_or(|handle| handle.is_finished())
    }
    pub fn cancel(&self) -> Result<()> {
        self.control.stop()
    }
    fn join(&mut self) -> Result<()> {
        if let Some(handle) = self.handle.take() {
            handle
                .join()
                .map_err(|_| anyhow::anyhow!("download worker thread panicked"))??;
        }
        Ok(())
    }
    pub fn finish(mut self) -> Result<()> {
        self.join()
    }
}

impl Drop for DownloadWorker {
    fn drop(&mut self) {
        if self.handle.is_none() {
            return;
        }
        if let Err(error) = self.control.stop() {
            warn!(%error,"cannot cancel pipeline download worker");
        }
        if let Err(error) = self.join()
            && !error.is::<Stopped>()
        {
            warn!(%error,"pipeline download worker ended during shutdown");
        }
    }
}
