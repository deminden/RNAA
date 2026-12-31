//! Worker threads and what each of them runs.
use anyhow::Result;
use rnaa_storage::Database;
use rnaa_storage::jobs::JobStage;
use std::collections::HashSet;
use std::sync::mpsc;
use std::thread;
use std::time::Duration;

pub(super) struct RunningTask {
    pub(super) stage: JobStage,
    pub(super) handle: thread::JoinHandle<Result<()>>,
    pub(super) threads_used: usize,
    pub(super) db: Database,
    pub(super) attempt_id: String,
    pub(super) reconcile_run: Option<String>,
}

pub(super) struct Workers {
    pub(super) tasks: Vec<RunningTask>,
    completed: mpsc::Receiver<thread::ThreadId>,
    notify: mpsc::Sender<thread::ThreadId>,
    ready: HashSet<thread::ThreadId>,
}

impl Default for Workers {
    fn default() -> Self {
        let (notify, completed) = mpsc::channel();
        Self {
            tasks: Vec::new(),
            completed,
            notify,
            ready: HashSet::new(),
        }
    }
}

pub(super) struct NotifyOnExit(mpsc::Sender<thread::ThreadId>);

impl Drop for NotifyOnExit {
    fn drop(&mut self) {
        let _ = self.0.send(thread::current().id());
    }
}

impl Workers {
    pub(super) fn spawn(
        &self,
        work: impl FnOnce() -> Result<()> + Send + 'static,
    ) -> thread::JoinHandle<Result<()>> {
        let notify = self.notify.clone();
        thread::spawn(move || {
            let _completion = NotifyOnExit(notify);
            work()
        })
    }

    pub(super) fn wait(&mut self, limit: Duration) {
        if let Ok(worker) = self.completed.recv_timeout(limit) {
            self.ready.insert(worker);
        }
    }

    pub(super) fn take_ready(&mut self) -> HashSet<thread::ThreadId> {
        self.ready.extend(self.completed.try_iter());
        std::mem::take(&mut self.ready)
    }

    pub(super) fn reap(&mut self) -> Result<Vec<(String, String)>> {
        let ready = self.take_ready();
        let mut completed = Vec::new();
        let mut counted = false;
        for stage in WORKER_STAGES {
            for task in self.tasks.extract_if(.., |task| {
                task.stage == stage
                    && (ready.contains(&task.handle.thread().id()) || task.handle.is_finished())
            }) {
                task.handle
                    .join()
                    .map_err(|_| anyhow::anyhow!("worker thread panicked"))??;
                counted |= stage == JobStage::Quant;
                if let Some(run) = task.reconcile_run {
                    completed.push((run, task.attempt_id));
                }
            }
        }
        if counted {
            // The next run would not use all that this one freed.
            rnaa_storage::process_memory::give_back();
        }
        Ok(completed)
    }
}

pub(super) const WORKER_STAGES: [JobStage; 4] = [
    JobStage::ExtractSource,
    JobStage::Extract,
    JobStage::Preprocess,
    JobStage::Quant,
];

pub(super) const BLOCKED_STAGES: u8 = (1 << WORKER_STAGES.len()) - 1;

pub(super) fn stage_flag(stage: JobStage) -> u8 {
    1 << WORKER_STAGES
        .iter()
        .position(|&worker| worker == stage)
        .expect("unsupported quant scheduler stage")
}

impl Drop for Workers {
    fn drop(&mut self) {
        // An error in the driver must not detach remaining workers. Request
        // cancellation first for every sibling, then retain their ownership and
        // resource lifetimes until all actual work has stopped.
        for task in &self.tasks {
            if let Err(error) = task
                .db
                .cancel_job_because(&task.attempt_id, "because its command ended early")
            {
                tracing::warn!(attempt=%task.attempt_id,%error,"cannot request worker cancellation during scheduler shutdown");
            }
        }
        for task in self.tasks.drain(..) {
            match task.handle.join() {
                Ok(Ok(())) => {}
                Ok(Err(error)) => {
                    tracing::warn!(attempt=%task.attempt_id,%error,"worker ended during scheduler shutdown")
                }
                Err(_) => {
                    tracing::warn!(attempt=%task.attempt_id,"worker panicked during scheduler shutdown")
                }
            }
        }
    }
}
