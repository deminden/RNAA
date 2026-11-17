//! Rate limiting for cooperative cancellation probes.
//!
//! RNAA's cancellation probe asks the job catalog whether the current job
//! still owns its lease. That is a few system calls and an SQL query, which is
//! fine a few times per second and ruinous once per transcript row. The
//! throttle makes any caller cheap: a probe that succeeded within the interval
//! is not repeated. Failed probes are never cached, so cancellation and lost
//! ownership are reported on the first probe after they happen.
//!
//! Throttling never weakens publication: every catalog write transaction
//! re-validates job ownership inside the transaction itself. Job state changes
//! made inside this process (cancellation, completion) call [`invalidate_all`],
//! so they are seen by the very next probe; changes made by another process are
//! seen within one interval.

use anyhow::Result;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{Duration, Instant};

/// Default minimum time between two successful probes.
pub const DEFAULT_PROBE_INTERVAL: Duration = Duration::from_millis(50);

static EPOCH: AtomicU64 = AtomicU64::new(0);

/// Make every throttle in this process probe on its next check.
pub fn invalidate_all() {
    EPOCH.fetch_add(1, Ordering::AcqRel);
}

#[derive(Debug)]
pub struct ProbeThrottle {
    origin: Instant,
    interval_ns: u64,
    /// Nanoseconds after `origin` at which the last successful probe started,
    /// plus one; zero means no probe has succeeded yet.
    last_ok: AtomicU64,
    /// Value of the process epoch when `last_ok` was recorded.
    epoch: AtomicU64,
}

impl ProbeThrottle {
    pub fn new(interval: Duration) -> Self {
        Self {
            origin: Instant::now(),
            interval_ns: u64::try_from(interval.as_nanos()).unwrap_or(u64::MAX),
            last_ok: AtomicU64::new(0),
            epoch: AtomicU64::new(0),
        }
    }

    /// The default interval, overridable with `RNAA_CANCEL_PROBE_MS`.
    pub fn from_env() -> Self {
        let interval = std::env::var("RNAA_CANCEL_PROBE_MS")
            .ok()
            .and_then(|value| value.parse::<u64>().ok())
            .map(Duration::from_millis)
            .unwrap_or(DEFAULT_PROBE_INTERVAL);
        Self::new(interval)
    }

    pub fn interval(&self) -> Duration {
        Duration::from_nanos(self.interval_ns)
    }

    fn now(&self) -> u64 {
        u64::try_from(self.origin.elapsed().as_nanos())
            .unwrap_or(u64::MAX - 1)
            .saturating_add(1)
    }

    /// Run `probe` unless a probe succeeded less than one interval ago.
    pub fn check(&self, probe: impl FnOnce() -> Result<()>) -> Result<()> {
        let started = self.now();
        let epoch = EPOCH.load(Ordering::Acquire);
        let last = self.last_ok.load(Ordering::Acquire);
        if last != 0
            && self.epoch.load(Ordering::Acquire) == epoch
            && started.saturating_sub(last) < self.interval_ns
        {
            return Ok(());
        }
        self.check_now(probe)
    }

    /// Run `probe` unconditionally and record its success.
    pub fn check_now(&self, probe: impl FnOnce() -> Result<()>) -> Result<()> {
        let started = self.now();
        let epoch = EPOCH.load(Ordering::Acquire);
        probe()?;
        self.epoch.store(epoch, Ordering::Release);
        self.last_ok.store(started, Ordering::Release);
        Ok(())
    }

    /// Make the next `check` probe regardless of the interval.
    pub fn expire(&self) {
        self.last_ok.store(0, Ordering::Release);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cell::Cell;

    #[test]
    fn successful_probes_are_reused_within_the_interval_and_failures_never() {
        let throttle = ProbeThrottle::new(Duration::from_secs(3600));
        let calls = Cell::new(0);
        for _ in 0..1000 {
            throttle
                .check(|| {
                    calls.set(calls.get() + 1);
                    Ok(())
                })
                .unwrap();
        }
        // Concurrent tests may invalidate the process epoch once or twice.
        assert!(calls.get() < 10, "probed {} times", calls.get());
        throttle.expire();
        calls.set(0);
        let failing = || -> Result<()> {
            calls.set(calls.get() + 1);
            anyhow::bail!("cancelled")
        };
        assert!(throttle.check(failing).is_err());
        assert!(throttle.check(failing).is_err());
        assert_eq!(calls.get(), 2, "a failed probe is never cached");
    }

    #[test]
    fn invalidation_forces_the_next_probe() {
        let throttle = ProbeThrottle::new(Duration::from_secs(3600));
        let calls = Cell::new(0);
        let probe = || -> Result<()> {
            calls.set(calls.get() + 1);
            Ok(())
        };
        throttle.check(probe).unwrap();
        throttle.check(probe).unwrap();
        invalidate_all();
        throttle.check(probe).unwrap();
        assert!(calls.get() >= 2);
    }

    #[test]
    fn a_zero_interval_probes_every_time() {
        let throttle = ProbeThrottle::new(Duration::ZERO);
        let calls = Cell::new(0);
        for _ in 0..10 {
            throttle
                .check(|| {
                    calls.set(calls.get() + 1);
                    Ok(())
                })
                .unwrap();
        }
        assert_eq!(calls.get(), 10);
    }
}
