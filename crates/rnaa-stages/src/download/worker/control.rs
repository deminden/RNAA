//! Invocation-local cancellation; durable fences apply only to registered attempts.
use super::*;
use std::{
    collections::HashMap,
    sync::{Arc, Condvar, Mutex},
    thread::JoinHandle,
};

#[derive(Default)]
struct State {
    stopped: bool,
    attempts: HashMap<String, Database>,
}

#[derive(Clone, Default)]
pub(crate) struct Control {
    shared: Arc<(Mutex<State>, Condvar)>,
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
    pub(crate) fn is_stopped(&self) -> bool {
        self.shared
            .0
            .lock()
            .unwrap_or_else(|p| p.into_inner())
            .stopped
    }

    pub(crate) fn check(&self) -> Result<()> {
        if self.is_stopped() {
            return Err(Stopped.into());
        }
        Ok(())
    }

    pub(crate) fn wait(&self, duration: Duration) -> Result<()> {
        let state = self.shared.0.lock().unwrap_or_else(|p| p.into_inner());
        let (state, _) = self
            .shared
            .1
            .wait_timeout_while(state, duration, |state| !state.stopped)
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
            state.attempts.clone()
        };
        self.shared.1.notify_all();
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
            bail!("download thread panicked");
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
