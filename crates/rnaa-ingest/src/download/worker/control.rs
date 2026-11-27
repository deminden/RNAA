//! Invocation-local cancellation; durable fences apply only to registered attempts.
use super::*;
use std::{
    collections::HashMap,
    sync::{Arc, Condvar, Mutex, MutexGuard},
    thread::JoinHandle,
};

#[derive(Default)]
struct State {
    stopped: bool,
    cancellations: usize,
    attempts: HashMap<String, Database>,
}

#[cfg(test)]
type TestWait = dyn Fn(&Control, Duration) -> Result<()> + Send + Sync;

#[derive(Clone, Default)]
pub(crate) struct Control {
    shared: Arc<(Mutex<State>, Condvar)>,
    #[cfg(test)]
    test_wait: Option<Arc<TestWait>>,
}

#[derive(Debug)]
pub(super) struct Stopped;
impl std::fmt::Display for Stopped {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str("download worker shutdown requested")
    }
}
impl std::error::Error for Stopped {}

impl Control {
    #[cfg(test)]
    pub(super) fn with_test_wait(
        mut self,
        wait: impl Fn(&Control, Duration) -> Result<()> + Send + Sync + 'static,
    ) -> Self {
        self.test_wait = Some(Arc::new(wait));
        self
    }

    pub(crate) fn is_stopped(&self) -> bool {
        self.shared
            .0
            .lock()
            .unwrap_or_else(|p| p.into_inner())
            .stopped
    }

    pub(crate) fn check(&self) -> Result<()> {
        let state = self.shared.0.lock().unwrap_or_else(|p| p.into_inner());
        self.wait_for_cancellation(state)
    }

    pub(crate) fn wait(&self, duration: Duration) -> Result<()> {
        #[cfg(test)]
        if let Some(wait) = &self.test_wait {
            self.check()?;
            wait(self, duration)?;
            return self.check();
        }
        let state = self.shared.0.lock().unwrap_or_else(|p| p.into_inner());
        let (state, _) = self
            .shared
            .1
            .wait_timeout_while(state, duration, |state| {
                #[cfg(test)]
                if !state.stopped {
                    rnaa_runtime::test_wait::reached("download idle wait");
                }
                !state.stopped
            })
            .unwrap_or_else(|p| p.into_inner());
        self.wait_for_cancellation(state)
    }

    fn wait_for_cancellation(&self, state: MutexGuard<'_, State>) -> Result<()> {
        // Timeout/spurious wakeup cannot let an owned worker finish before
        // the in-flight durable cancellation updates have completed.
        let state = self
            .shared
            .1
            .wait_while(state, |state| {
                let pending = state.stopped && state.cancellations > 0;
                #[cfg(test)]
                if pending {
                    rnaa_runtime::test_wait::reached("download durable cancellation");
                }
                pending
            })
            .unwrap_or_else(|p| p.into_inner());
        if state.stopped {
            return Err(Stopped.into());
        }
        Ok(())
    }

    pub(crate) fn stop(&self) -> Result<()> {
        let attempts = {
            let mut state = self.shared.0.lock().unwrap_or_else(|p| p.into_inner());
            state.stopped = true;
            state.cancellations += 1;
            state.attempts.clone()
        };
        let _completion = CancellationRound(self.clone());
        #[cfg(test)]
        rnaa_runtime::test_wait::reached("download cancellation started");
        let mut errors = Vec::new();
        for (attempt, db) in attempts {
            if let Err(error) = db.cancel_job(&attempt) {
                errors.push(format!("{attempt}: {error:#}"));
            }
        }
        if !errors.is_empty() {
            bail!("download cancellation failed: {}", errors.join("; "));
        }
        Ok(())
    }

    pub(crate) fn register(&self, db: &Database, lease: &JobLease) -> Result<Registration> {
        let attempt = lease.attempt_id().to_owned();
        let stopped = {
            let mut state = self.shared.0.lock().unwrap_or_else(|p| p.into_inner());
            state.attempts.insert(attempt.clone(), db.clone());
            state.stopped
        };
        let registration = Registration {
            control: self.clone(),
            attempt,
        };
        // Stop can race a claim before registration. Either stop's snapshot
        // contains this owner, or this branch fences it before any work starts.
        if stopped {
            db.cancel_job(&registration.attempt)?;
        }
        Ok(registration)
    }
}

/// Wake waiters even when a cancellation fails or unwinds. No control mutex is
/// held during database I/O, registration, lease completion or worker joins.
struct CancellationRound(Control);
impl Drop for CancellationRound {
    fn drop(&mut self) {
        let mut state = self.0.shared.0.lock().unwrap_or_else(|p| p.into_inner());
        state.cancellations -= 1;
        drop(state);
        self.0.shared.1.notify_all();
    }
}

pub(crate) struct Registration {
    control: Control,
    attempt: String,
}
impl Drop for Registration {
    fn drop(&mut self) {
        self.control
            .shared
            .0
            .lock()
            .unwrap_or_else(|p| p.into_inner())
            .attempts
            .remove(&self.attempt);
    }
}

pub(super) struct Batch {
    control: Control,
    handles: Vec<JoinHandle<()>>,
}

#[derive(Debug)]
pub(super) struct WorkerPanicked;

impl std::fmt::Display for WorkerPanicked {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str("download thread panicked")
    }
}
impl std::error::Error for WorkerPanicked {}

impl Batch {
    pub(super) fn new(control: Control) -> Self {
        Self {
            control,
            handles: Vec::new(),
        }
    }
    pub(super) fn spawn(&mut self, work: impl FnOnce() + Send + 'static) -> Result<()> {
        let control = self.control.clone();
        self.handles
            .push(
                thread::Builder::new()
                    .name("rnaa-download".into())
                    .spawn(move || {
                        if let Err(panic) =
                            std::panic::catch_unwind(std::panic::AssertUnwindSafe(work))
                        {
                            if let Err(error) = control.stop() {
                                warn!(%error,"cannot cancel download siblings after panic");
                            }
                            std::panic::resume_unwind(panic);
                        }
                    })?,
            );
        Ok(())
    }
    fn join_all(&mut self) -> Result<()> {
        let mut panicked = false;
        while let Some(handle) = self.handles.pop() {
            if handle.join().is_err() {
                panicked = true;
                if let Err(error) = self.control.stop() {
                    warn!(%error,"cannot cancel sibling download workers");
                }
            }
        }
        if panicked {
            return Err(WorkerPanicked.into());
        }
        Ok(())
    }
    pub(super) fn finish(mut self) -> Result<()> {
        self.join_all()
    }
}
impl Drop for Batch {
    fn drop(&mut self) {
        if self.handles.is_empty() {
            return;
        }
        if let Err(error) = self.control.stop() {
            warn!(%error,"cannot cancel download batch during shutdown");
        }
        if let Err(error) = self.join_all() {
            warn!(%error,"download batch ended during shutdown");
        }
    }
}
