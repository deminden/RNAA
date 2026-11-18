//! The one place RNAA's tests let wall-clock time pass.
//!
//! Tests may not call `std::thread::sleep` directly (the test binaries deny
//! `clippy::disallowed_methods`). They wait through this module instead, and
//! each call says which of two unavoidable kinds of wait it is:
//!
//! * [`poll`] — observing state owned by *another process* (an `rnaa` worker
//!   started with `Command`, a re-executed test worker, an HTTP peer) or by a
//!   thread blocked inside production code that has no hook. Barriers and
//!   channels cannot cross the process boundary, and the production waits
//!   being tested are themselves bounded polls of the catalog and the file
//!   system, so the test observes them the same way. Every `poll` sits in a
//!   loop with its own deadline assertion; none of them decides an outcome by
//!   how long it slept.
//! * [`hold`] — letting real time pass on purpose: a slow or stalled network
//!   peer, file-system timestamp granularity, or showing that something does
//!   *not* happen within a window. These durations are part of what the test
//!   checks.
//!
//! Keeping both here makes the remaining waits countable and lets the poll
//! interval be tuned in one place.
#![allow(clippy::disallowed_methods)]

use std::time::{Duration, Instant};

/// Interval between observations of another process's state.
pub const POLL: Duration = Duration::from_millis(10);

/// Pause for one polling interval inside a bounded observation loop.
pub fn poll() {
    std::thread::sleep(POLL);
}

/// Let `duration` of wall-clock time pass on purpose (see the module notes).
pub fn hold(duration: Duration) {
    std::thread::sleep(duration);
}

/// Poll `ready` until it returns true, panicking with `what` after `timeout`.
pub fn until(timeout: Duration, what: &str, mut ready: impl FnMut() -> bool) {
    let started = Instant::now();
    while !ready() {
        assert!(started.elapsed() < timeout, "timed out waiting for {what}");
        poll();
    }
}
