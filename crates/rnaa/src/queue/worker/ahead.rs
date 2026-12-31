//! How many runs a worker holds ahead. A run that waits here is a run that another worker
//! cannot take, and its files need disk.
use std::time::{Duration, Instant};

/// Work that is enough for now, if so much is ready.
const ENOUGH: Duration = Duration::from_secs(20 * 60);
/// Runs that are ready at least, however long they take.
const LEAST_READY: usize = 2;
/// Until the worker knows its own speed.
const USUAL_PER_THREAD: f64 = 1e6;
/// Later runs may be of another kind, so that old ones count less and less.
const MEMORY: Duration = Duration::from_secs(2 * 3600);

/// Bytes of downloads that a worker counts per second while it has something to count.
pub(super) struct Pace {
    usual: f64,
    counted: u32,
    bytes: f64,
    busy: Duration,
    looked: Instant,
}

/// Runs and the bytes of their downloads.
#[derive(Clone, Copy, Default)]
pub(super) struct Load {
    pub runs: usize,
    pub bytes: u64,
}

impl Load {
    pub fn add(&mut self, bytes: u64) {
        self.runs += 1;
        self.bytes += bytes;
    }
}

impl Pace {
    pub fn new(threads: u64) -> Self {
        Self {
            usual: USUAL_PER_THREAD * threads.max(1) as f64,
            counted: 0,
            bytes: 0.0,
            busy: Duration::ZERO,
            looked: Instant::now(),
        }
    }

    pub fn done(&mut self, bytes: u64) {
        self.counted += 1;
        self.bytes += bytes as f64;
    }

    /// Add the time since the last look, if there was something to count.
    pub fn look(&mut self, busy: bool, now: Instant) {
        let passed = now.saturating_duration_since(self.looked);
        self.looked = now;
        if busy {
            self.busy += passed;
        }
        if self.busy > MEMORY {
            self.busy /= 2;
            self.bytes /= 2.0;
        }
    }

    fn time_for(&self, load: Load) -> Duration {
        let speed = match self.busy.as_secs_f64() {
            busy if self.counted >= 2 && busy > 0.0 => self.bytes / busy,
            _ => self.usual,
        };
        Duration::try_from_secs_f64(load.bytes as f64 / speed.max(1.0)).unwrap_or(Duration::MAX)
    }

    /// Whether the runs that are ready last long enough. Those that still arrive count
    /// too once a run is ready, as otherwise all of them wait at the same time later.
    pub fn is_enough(&self, ready: Load, arriving: Load) -> bool {
        let all = Load {
            runs: ready.runs + arriving.runs,
            bytes: ready.bytes + arriving.bytes,
        };
        ready.runs >= LEAST_READY && self.time_for(ready) >= ENOUGH
            || ready.runs > 0 && all.runs > LEAST_READY && self.time_for(all) >= 2 * ENOUGH
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn load(runs: usize, megabytes: u64) -> Load {
        Load {
            runs,
            bytes: megabytes * 1_000_000,
        }
    }

    #[test]
    fn a_worker_holds_twenty_minutes_of_work_and_two_runs() {
        let mut pace = Pace::new(4);
        let start = pace.looked;
        let none = Load::default();
        // 4 MB/s until the worker knows better: 20 minutes are 4800 MB.
        assert!(!pace.is_enough(load(3, 4000), none));
        assert!(pace.is_enough(load(3, 5000), none));
        // Half of the time it had nothing to count.
        pace.look(true, start + Duration::from_secs(100));
        pace.look(false, start + Duration::from_secs(200));
        pace.done(500_000_000);
        assert!(!pace.is_enough(load(3, 4000), none), "one run says little");
        pace.done(500_000_000);
        // Now it is 10 MB/s: 20 minutes are 12000 MB.
        assert!(!pace.is_enough(load(8, 11_000), none));
        assert!(pace.is_enough(load(2, 13_000), none));
        assert!(
            !pace.is_enough(load(1, 90_000), none),
            "one run is not enough"
        );
        assert!(
            !pace.is_enough(none, load(9, 90_000)),
            "nothing is ready yet"
        );
        assert!(!pace.is_enough(load(1, 3000), load(3, 9000)));
        assert!(pace.is_enough(load(1, 3000), load(3, 24_000)));
    }

    #[test]
    fn old_runs_count_less() {
        let mut pace = Pace::new(1);
        let mut now = pace.looked;
        for megabytes in [1, 10] {
            for _ in 0..100 {
                now += Duration::from_secs(300);
                pace.look(true, now);
                pace.done(300 * megabytes * 1_000_000);
            }
        }
        // It is close to the 10 MB/s of the later runs.
        assert!(!pace.is_enough(load(2, 11_000), Load::default()));
        assert!(pace.is_enough(load(2, 13_000), Load::default()));
    }
}
