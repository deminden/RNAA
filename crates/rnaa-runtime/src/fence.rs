//! Cooperative cancellation for bounded computation, I/O and publication.
use crate::error::Condition;
#[cfg(any(test, feature = "test-support"))]
use crate::throttle::{DEFAULT_PROBE_INTERVAL, ProbeThrottle};
use anyhow::Result;
use std::any::Any;
use std::cell::Cell;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::time::{Duration, Instant};

const CLOCK_STRIDE: u64 = 256;
const CALL_SHARDS: usize = 16;

/// Count calls on separate cache lines. Parallel row loops check one shared
/// fence per row, and a single counter would bounce between their cores.
#[derive(Default)]
struct Calls([CallShard; CALL_SHARDS]);

#[derive(Default)]
#[repr(align(128))]
struct CallShard(AtomicU64);

impl Calls {
    /// Whether this call starts a new stride for the calling thread's shard.
    #[inline]
    fn starts_stride(&self) -> bool {
        self.0[SHARD.with(|shard| *shard)]
            .0
            .fetch_add(1, Ordering::Relaxed)
            .is_multiple_of(CLOCK_STRIDE)
    }
}

thread_local! {
    static PERIODIC_PROBE: Cell<Option<bool>> = const { Cell::new(None) };
    static SHARD: usize = {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        NEXT.fetch_add(1, Ordering::Relaxed) % CALL_SHARDS
    };
}

/// Reuse one fence across the work owned by a job, including its workers.
pub struct Fence<'a> {
    mode: Mode<'a>,
}

/// A cancellation source that manages its own polling cadence.
pub trait FenceProbe: Sync {
    fn probe(&self, force: bool) -> Result<()>;

    fn has_current_success(&self) -> bool {
        false
    }

    /// Owned sources can expose their type when comparing probe identities.
    fn as_any(&self) -> Option<&dyn Any> {
        None
    }

    /// Whether either probe can stand in for the other, including forced checks.
    fn same_source(&self, _other: &dyn FenceProbe) -> bool {
        false
    }
}

/// Build the error specific to an expired operation.
pub trait DeadlineReason: Sync {
    fn expired(&self) -> anyhow::Error;
}

impl DeadlineReason for &str {
    fn expired(&self) -> anyhow::Error {
        anyhow::Error::msg((*self).to_owned())
    }
}

impl DeadlineReason for (Condition, &str) {
    fn expired(&self) -> anyhow::Error {
        self.0.with_message(self.1)
    }
}

enum Mode<'a> {
    Never,
    #[cfg(any(test, feature = "test-support"))]
    Active(Active<'a>),
    Managed(Managed<'a>),
    Deadline(Deadline<'a>),
    Delegated(Delegated<'a>),
    Joined([&'a Fence<'a>; 2]),
}

struct Delegated<'a> {
    caller: Option<&'a Fence<'a>>,
    probe: Option<&'a dyn FenceProbe>,
}

impl Delegated<'_> {
    fn check(
        &self,
        force: bool,
        check_caller: impl FnOnce(&Fence<'_>) -> Result<()>,
    ) -> Result<()> {
        if let Some(caller) = self.caller {
            check_caller(caller)?;
        }
        self.probe.map_or(Ok(()), |probe| probe.probe(force))
    }
}

struct Deadline<'a> {
    owner: &'a Fence<'a>,
    started: Instant,
    timeout: Duration,
    reason: &'a dyn DeadlineReason,
}

impl Deadline<'_> {
    fn check(&self, probe: impl FnOnce(&Fence<'_>) -> Result<()>) -> Result<()> {
        probe(self.owner)?;
        if self.started.elapsed() >= self.timeout {
            return Err(self.reason.expired());
        }
        Ok(())
    }
}

#[cfg(any(test, feature = "test-support"))]
struct Active<'a> {
    probe: &'a (dyn Fn() -> Result<()> + Sync),
    throttle: ProbeThrottle,
    calls: Calls,
}

struct Managed<'a> {
    probe: &'a dyn FenceProbe,
    calls: Calls,
}

#[cfg(any(test, feature = "test-support"))]
impl<'a> Fence<'a> {
    pub fn new(probe: &'a (dyn Fn() -> Result<()> + Sync)) -> Self {
        Self::with_interval(probe, DEFAULT_PROBE_INTERVAL)
    }

    /// Honor the same interval setting as the legacy catalog cancellation check.
    pub fn from_env(probe: &'a (dyn Fn() -> Result<()> + Sync)) -> Self {
        Self::with_throttle(probe, ProbeThrottle::from_env())
    }

    pub fn with_interval(probe: &'a (dyn Fn() -> Result<()> + Sync), interval: Duration) -> Self {
        Self::with_throttle(probe, ProbeThrottle::new(interval))
    }

    /// Preserve the cadence of a probe that already limits its own work.
    pub fn unthrottled(probe: &'a (dyn Fn() -> Result<()> + Sync)) -> Self {
        Self::with_interval(probe, Duration::ZERO)
    }

    fn with_throttle(probe: &'a (dyn Fn() -> Result<()> + Sync), throttle: ProbeThrottle) -> Self {
        Self {
            mode: Mode::Active(Active {
                probe,
                throttle,
                calls: Calls::default(),
            }),
        }
    }
}

impl<'a> Fence<'a> {
    /// Follow the source's polling cadence and retain its identity for delegation.
    pub fn for_probe(probe: &'a dyn FenceProbe) -> Self {
        Self {
            mode: Mode::Managed(Managed {
                probe,
                calls: Calls::default(),
            }),
        }
    }

    pub const fn never() -> Fence<'static> {
        Fence { mode: Mode::Never }
    }

    /// Check the caller and the authoritative probe at their existing cadences.
    /// Reuse the caller's check when it already verifies the same source.
    pub fn delegated(caller: Option<&'a Self>, probe: &'a dyn FenceProbe) -> Self {
        let probe = (!caller.is_some_and(|caller| caller.includes(probe))).then_some(probe);
        Self {
            mode: Mode::Delegated(Delegated { caller, probe }),
        }
    }

    /// Follow two existing fences without starting another polling interval.
    pub fn join(first: &'a Self, second: &'a Self) -> Self {
        Self {
            mode: Mode::Joined([first, second]),
        }
    }

    fn includes(&self, probe: &dyn FenceProbe) -> bool {
        match &self.mode {
            Mode::Never => false,
            #[cfg(any(test, feature = "test-support"))]
            Mode::Active(_) => false,
            Mode::Managed(managed) => managed.probe.same_source(probe),
            Mode::Deadline(deadline) => deadline.owner.includes(probe),
            Mode::Joined(fences) => fences.iter().any(|fence| fence.includes(probe)),
            Mode::Delegated(delegated) => {
                delegated
                    .probe
                    .is_some_and(|source| source.same_source(probe))
                    || delegated
                        .caller
                        .is_some_and(|caller| caller.includes(probe))
            }
        }
    }

    /// Whether the innermost fence is running a periodic or forced probe.
    /// Catalog metrics use this to classify queries made by the callback.
    pub fn probe_is_periodic() -> Option<bool> {
        PERIODIC_PROBE.get()
    }

    /// Apply an operation's deadline while sharing the owning job's probe.
    /// Every check evaluates the deadline, even when ownership was checked recently.
    pub fn with_deadline<'scope>(
        &'scope self,
        started: Instant,
        timeout: Duration,
        reason: &'scope dyn DeadlineReason,
    ) -> Fence<'scope> {
        Fence {
            mode: Mode::Deadline(Deadline {
                owner: self,
                started,
                timeout,
                reason,
            }),
        }
    }

    /// For tight loops with short iterations. Most calls skip the clock.
    #[inline]
    pub fn check(&self) -> Result<()> {
        match &self.mode {
            Mode::Never => Ok(()),
            #[cfg(any(test, feature = "test-support"))]
            Mode::Active(active) => {
                self.check_recent(&active.calls, || active.throttle.has_current_success())
            }
            Mode::Managed(managed) => {
                self.check_recent(&managed.calls, || managed.probe.has_current_success())
            }
            Mode::Deadline(deadline) => deadline.check(|owner| owner.check()),
            Mode::Delegated(delegated) => delegated.check(false, |caller| caller.check()),
            Mode::Joined([first, second]) => first.check().and_then(|()| second.check()),
        }
    }

    #[inline]
    fn check_recent(&self, calls: &Calls, current_success: impl FnOnce() -> bool) -> Result<()> {
        if calls.starts_stride() || !current_success() {
            self.poll()?;
        }
        Ok(())
    }

    /// Consult the clock on every call. Use for I/O chunks and expensive steps.
    pub fn poll(&self) -> Result<()> {
        self.run_probe::<false>()
    }

    /// Always reach the probe before publishing or deleting data.
    pub fn check_now(&self) -> Result<()> {
        self.run_probe::<true>()
    }

    fn run_probe<const FORCE: bool>(&self) -> Result<()> {
        match &self.mode {
            Mode::Never => Ok(()),
            #[cfg(any(test, feature = "test-support"))]
            Mode::Active(active) => {
                let probe = || with_periodic(!FORCE, active.probe);
                if FORCE {
                    active.throttle.check_now(probe)
                } else {
                    active.throttle.check(probe)
                }
            }
            Mode::Managed(managed) => with_periodic(!FORCE, || managed.probe.probe(FORCE)),
            Mode::Deadline(deadline) => deadline.check(|owner| owner.run_probe::<FORCE>()),
            Mode::Delegated(delegated) => {
                delegated.check(FORCE, |caller| caller.run_probe::<FORCE>())
            }
            Mode::Joined([first, second]) => first
                .run_probe::<FORCE>()
                .and_then(|()| second.run_probe::<FORCE>()),
        }
    }
}

fn with_periodic(periodic: bool, probe: impl FnOnce() -> Result<()>) -> Result<()> {
    struct Restore(Option<bool>);
    impl Drop for Restore {
        fn drop(&mut self) {
            PERIODIC_PROBE.set(self.0);
        }
    }
    let _restore = Restore(PERIODIC_PROBE.replace(Some(periodic)));
    probe()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::AtomicBool;

    #[test]
    fn nested_force_is_distinguished_from_periodic_polling() {
        let force = || {
            assert_eq!(Fence::probe_is_periodic(), Some(false));
            anyhow::bail!("forced failure");
        };
        let forced = Fence::unthrottled(&force);
        let poll = || {
            assert_eq!(Fence::probe_is_periodic(), Some(true));
            let error = forced.check_now().unwrap_err();
            assert_eq!(Fence::probe_is_periodic(), Some(true));
            Err(error)
        };
        let periodic = Fence::new(&poll);
        assert_eq!(periodic.poll().unwrap_err().to_string(), "forced failure");
        assert_eq!(Fence::probe_is_periodic(), None);
    }

    #[test]
    fn a_failed_forced_probe_invalidates_a_recent_success() -> Result<()> {
        let cancelled = AtomicBool::new(false);
        let probe = || {
            anyhow::ensure!(!cancelled.load(Ordering::Relaxed), "cancelled");
            Ok(())
        };
        let fence = Fence::with_interval(&probe, Duration::from_secs(3600));
        fence.check()?;
        cancelled.store(true, Ordering::Relaxed);
        assert!(fence.check_now().is_err());
        assert!(fence.check().is_err());
        assert!(fence.poll().is_err());
        Ok(())
    }

    #[test]
    fn scoped_deadline_applies_even_with_a_fresh_ownership_probe() -> Result<()> {
        let cancelled = AtomicBool::new(false);
        let probe = || {
            anyhow::ensure!(!cancelled.load(Ordering::Relaxed), "cancelled");
            Ok(())
        };
        let owner = Fence::with_interval(&probe, Duration::from_secs(3600));
        owner.poll()?;
        let started = Instant::now();
        let expired = owner.with_deadline(
            started,
            Duration::ZERO,
            &(Condition::ResourceRefused, "deadline"),
        );
        for error in [expired.check(), expired.poll(), expired.check_now()] {
            let error = error.unwrap_err();
            assert_eq!(
                crate::error::condition(&error),
                Some(Condition::ResourceRefused)
            );
            assert_eq!(error.to_string(), "deadline");
        }
        owner.poll()?;

        let live = owner.with_deadline(started, Duration::from_secs(3600), &"deadline");
        cancelled.store(true, Ordering::Relaxed);
        assert_eq!(live.check_now().unwrap_err().to_string(), "cancelled");
        assert_eq!(owner.poll().unwrap_err().to_string(), "cancelled");
        Ok(())
    }

    #[test]
    fn delegated_fence_forces_the_caller_and_the_ownership_source() -> Result<()> {
        struct Owner;
        impl FenceProbe for Owner {
            fn probe(&self, force: bool) -> Result<()> {
                anyhow::ensure!(!force, "ownership revoked");
                Ok(())
            }
        }
        let cancelled = AtomicBool::new(false);
        let caller_probe = || {
            anyhow::ensure!(!cancelled.load(Ordering::Relaxed), "caller cancelled");
            Ok(())
        };
        let caller = Fence::with_interval(&caller_probe, Duration::from_secs(3600));
        let fence = Fence::delegated(Some(&caller), &Owner);
        fence.poll()?;
        assert_eq!(
            fence.check_now().unwrap_err().to_string(),
            "ownership revoked"
        );
        cancelled.store(true, Ordering::Relaxed);
        assert_eq!(
            fence.check_now().unwrap_err().to_string(),
            "caller cancelled"
        );
        Ok(())
    }

    #[test]
    fn delegation_reuses_the_covered_probe_through_a_deadline() -> Result<()> {
        struct Owner(AtomicUsize);
        impl FenceProbe for Owner {
            fn probe(&self, force: bool) -> Result<()> {
                assert!(force);
                self.0.fetch_add(1, Ordering::Relaxed);
                Ok(())
            }

            fn as_any(&self) -> Option<&dyn Any> {
                Some(self)
            }

            fn same_source(&self, other: &dyn FenceProbe) -> bool {
                other
                    .as_any()
                    .and_then(|other| other.downcast_ref::<Self>())
                    .is_some_and(|other| std::ptr::eq(self, other))
            }
        }

        let caller = Owner(AtomicUsize::new(0));
        let independent = Owner(AtomicUsize::new(0));
        let fence = Fence::for_probe(&caller);
        let deadline = fence.with_deadline(Instant::now(), Duration::from_secs(3600), &"deadline");
        let independent_fence = Fence::for_probe(&independent);
        let joined = Fence::join(&deadline, &independent_fence);
        let covered = Fence::delegated(Some(&joined), &caller);
        Fence::delegated(Some(&covered), &independent).check_now()?;
        assert_eq!(caller.0.load(Ordering::Relaxed), 1);
        assert_eq!(independent.0.load(Ordering::Relaxed), 1);
        Ok(())
    }

    #[test]
    fn managed_fences_share_the_owners_cadence_and_force_publication_checks() -> Result<()> {
        #[derive(Default)]
        struct Owner {
            checked: AtomicBool,
            queries: AtomicUsize,
        }
        impl FenceProbe for Owner {
            fn probe(&self, force: bool) -> Result<()> {
                assert_eq!(Fence::probe_is_periodic(), Some(!force));
                if !self.checked.swap(true, Ordering::Relaxed) || force {
                    self.queries.fetch_add(1, Ordering::Relaxed);
                }
                Ok(())
            }

            fn has_current_success(&self) -> bool {
                self.checked.load(Ordering::Relaxed)
            }
        }
        let owner = Owner::default();
        let first = Fence::for_probe(&owner);
        let second = Fence::for_probe(&owner);
        first.poll()?;
        second.poll()?;
        assert_eq!(owner.queries.load(Ordering::Relaxed), 1);
        second.check_now()?;
        assert_eq!(owner.queries.load(Ordering::Relaxed), 2);
        Ok(())
    }

    #[test]
    fn readers_share_one_recent_probe() {
        let probes = AtomicUsize::new(0);
        let probe = || {
            probes.fetch_add(1, Ordering::Relaxed);
            Ok(())
        };
        let fence = &Fence::with_interval(&probe, Duration::from_secs(3600));
        std::thread::scope(|scope| {
            for _ in 0..8 {
                scope.spawn(|| {
                    for _ in 0..4096 {
                        fence.check().unwrap();
                    }
                });
            }
        });
        // Other tests can advance the process-wide ownership epoch.
        assert!((1..8).contains(&probes.load(Ordering::Relaxed)));
    }
}
