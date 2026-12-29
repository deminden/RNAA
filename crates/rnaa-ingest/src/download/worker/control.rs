//! Invocation-local cancellation; durable fences apply only to registered attempts.
use super::*;
use rnaa_runtime::FenceProbe;
use std::{
    collections::HashMap,
    sync::{
        Arc, Condvar, Mutex, MutexGuard,
        atomic::{AtomicBool, Ordering},
    },
};

#[derive(Default)]
struct State {
    cancellations: usize,
    attempts: HashMap<String, Database>,
}

#[derive(Default)]
struct Shared {
    stopped: AtomicBool,
    state: Mutex<State>,
    changed: Condvar,
}

#[cfg(test)]
type TestWait = dyn Fn(&Control, Duration) -> Result<()> + Send + Sync;

#[derive(Clone, Default)]
pub(crate) struct Control {
    shared: Arc<Shared>,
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
        self.shared.stopped.load(Ordering::Acquire)
    }

    fn lock_state(&self) -> MutexGuard<'_, State> {
        self.shared.state.lock().unwrap_or_else(|p| p.into_inner())
    }

    pub(crate) fn check(&self) -> Result<()> {
        if self.is_stopped() {
            return self.wait_for_cancellation(self.lock_state());
        }
        Ok(())
    }

    pub(crate) fn wait(&self, duration: Duration) -> Result<()> {
        #[cfg(test)]
        if let Some(wait) = &self.test_wait {
            self.check()?;
            wait(self, duration)?;
            return self.check();
        }
        let (state, _) = self
            .shared
            .changed
            .wait_timeout_while(self.lock_state(), duration, |_| {
                let active = !self.is_stopped();
                #[cfg(test)]
                if active {
                    rnaa_runtime::test_wait::reached("download idle wait");
                }
                active
            })
            .unwrap_or_else(|p| p.into_inner());
        self.wait_for_cancellation(state)
    }

    fn wait_for_cancellation(&self, state: MutexGuard<'_, State>) -> Result<()> {
        // Timeout/spurious wakeup cannot let an owned worker finish before
        // the in-flight durable cancellation updates have completed.
        let _state = self
            .shared
            .changed
            .wait_while(state, |state| {
                let pending = state.cancellations > 0;
                #[cfg(test)]
                if pending {
                    rnaa_runtime::test_wait::reached("download durable cancellation");
                }
                pending
            })
            .unwrap_or_else(|p| p.into_inner());
        if self.is_stopped() {
            return Err(Stopped.into());
        }
        Ok(())
    }

    pub(crate) fn stop(&self) -> Result<()> {
        let attempts = {
            let mut state = self.lock_state();
            state.cancellations += 1;
            self.shared.stopped.store(true, Ordering::Release);
            state.attempts.clone()
        };
        let _completion = CancellationRound(self.clone());
        #[cfg(test)]
        rnaa_runtime::test_wait::reached("download cancellation started");
        let mut errors = Vec::new();
        for (attempt, db) in attempts {
            if let Err(error) = db.cancel_job_because(&attempt, "because its command ended early") {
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
            let mut state = self.lock_state();
            state.attempts.insert(attempt.clone(), db.clone());
            self.is_stopped()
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

impl FenceProbe for Control {
    fn probe(&self, _: bool) -> Result<()> {
        self.check()
    }

    fn has_current_success(&self) -> bool {
        !self.is_stopped()
    }
}

/// Wake waiters even when a cancellation fails or unwinds. No control mutex is
/// held during database I/O, registration, lease completion or worker joins.
struct CancellationRound(Control);
impl Drop for CancellationRound {
    fn drop(&mut self) {
        let mut state = self.0.lock_state();
        state.cancellations -= 1;
        drop(state);
        self.0.shared.changed.notify_all();
    }
}

pub(crate) struct Registration {
    control: Control,
    attempt: String,
}
impl Drop for Registration {
    fn drop(&mut self) {
        self.control.lock_state().attempts.remove(&self.attempt);
    }
}
