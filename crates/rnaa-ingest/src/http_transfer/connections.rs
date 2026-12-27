//! How many connections each file gets, from a budget shared by all downloads.
use super::DownloadConfig;
use std::{
    sync::{Arc, Mutex},
    time::{Duration, Instant},
};

/// Connections that one file can use at most.
pub(super) const MAXIMUM: usize = 64;
/// More connections stay only if the file arrives this much faster with them.
const WORTHWHILE: f64 = 1.15;
/// Measurements between two attempts to use more connections.
const HOLD: u32 = 30;

/// The connection budget of one command: `concurrency` × `parts`.
pub(crate) struct Connections {
    budget: usize,
    parts: usize,
    files: Mutex<Files>,
}

#[derive(Default)]
struct Files {
    single: usize,
    parallel: usize,
}

impl Connections {
    pub(crate) fn new(config: &DownloadConfig) -> Arc<Self> {
        Arc::new(Self {
            budget: config.concurrency.saturating_mul(config.parts),
            parts: config.parts,
            files: Mutex::default(),
        })
    }

    /// Count a file that is being fetched until the share is dropped.
    pub(super) fn join(self: &Arc<Self>, parallel: bool) -> Share {
        let mut files = self.files.lock().expect("download connections");
        if parallel {
            files.parallel += 1;
        } else {
            files.single += 1;
        }
        drop(files);
        Share {
            connections: Arc::clone(self),
            parallel,
            _arriving: (
                rnaa_runtime::usage::TRANSFERS.enter(),
                rnaa_runtime::usage::Connection::open(),
            ),
        }
    }
}

pub(super) struct Share {
    connections: Arc<Connections>,
    parallel: bool,
    /// The file counts as arriving, over its first connection.
    _arriving: (
        rnaa_runtime::usage::Entered,
        rnaa_runtime::usage::Connection,
    ),
}

impl Share {
    /// The part of the budget that this file can use now. It shrinks when other
    /// files start, but not below `parts`.
    pub(super) fn limit(&self) -> usize {
        let Connections {
            budget,
            parts,
            files,
        } = &*self.connections;
        // One connection for each file is a request not to divide files.
        if !self.parallel || *parts == 1 {
            return 1;
        }
        let files = files.lock().expect("download connections");
        (budget.saturating_sub(files.single) / files.parallel.max(1)).clamp(*parts, MAXIMUM)
    }
}

impl Drop for Share {
    fn drop(&mut self) {
        let mut files = self.connections.files.lock().expect("download connections");
        if self.parallel {
            files.parallel -= 1;
        } else {
            files.single -= 1;
        }
    }
}

/// Finds the number of connections at which a file stops arriving faster.
pub(super) struct Tuner {
    /// The count at the start. A slow network alone does not take it below this:
    /// after an interruption the file would stay slow until the next attempt.
    start: usize,
    probe: Duration,
    /// New connections need time to start before their effect is measured.
    settled: Instant,
    window: Option<(Instant, u64)>,
    /// The count and rate before the last increase, until it is judged.
    before: Option<(usize, f64)>,
    /// The highest rate seen at the current count.
    rate: f64,
    hold_until: Option<Instant>,
}

impl Tuner {
    pub(super) fn new(probe: Duration, now: Instant, start: usize) -> Self {
        Self {
            start,
            probe,
            settled: now + probe / 2,
            window: None,
            before: None,
            rate: 0.0,
            hold_until: None,
        }
    }

    fn changed(&mut self, now: Instant, count: usize) -> Option<usize> {
        self.settled = now + self.probe / 2;
        self.window = None;
        Some(count)
    }

    /// Return a new count when it should change. `received` counts all bytes of
    /// the file so far, and `refused` says that the server asked for less load.
    pub(super) fn next(
        &mut self,
        now: Instant,
        count: usize,
        limit: usize,
        received: u64,
        refused: bool,
    ) -> Option<usize> {
        if refused && count > 1 {
            self.before = None;
            self.rate = 0.0;
            self.hold_until = Some(now + self.probe * HOLD);
            return self.changed(now, count / 2);
        }
        if count > limit {
            self.before = None;
            self.rate = 0.0;
            return self.changed(now, limit);
        }
        if now < self.settled {
            return None;
        }
        let Some((start, bytes)) = self.window else {
            self.window = Some((now, received));
            return None;
        };
        let elapsed = now.duration_since(start);
        if elapsed < self.probe {
            return None;
        }
        self.window = Some((now, received));
        let rate = (received - bytes) as f64 / elapsed.as_secs_f64();
        if let Some((previous, slower)) = self.before.take() {
            if rate < slower * WORTHWHILE {
                self.rate = slower;
                self.hold_until = Some(now + self.probe * HOLD);
                return self.changed(now, previous);
            }
            self.rate = rate;
        }
        if rate * 2.0 < self.rate && count > self.start {
            self.rate = rate;
            self.hold_until = Some(now + self.probe * HOLD);
            return self.changed(now, (count / 2).max(self.start));
        }
        self.rate = self.rate.max(rate);
        if count < limit && self.hold_until.is_none_or(|until| now >= until) {
            self.hold_until = None;
            self.before = Some((count, rate));
            return self.changed(now, (count * 2).min(limit));
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Let a tuner choose connections for a server with the given total rate.
    fn settle(limit: usize, total_rate: impl Fn(usize) -> f64) -> Vec<usize> {
        let probe = Duration::from_secs(2);
        let start = Instant::now();
        let mut tuner = Tuner::new(probe, start, 8);
        let (mut count, mut received) = (8, 0.0);
        let mut counts = vec![count];
        for tick in 1..400 {
            received += total_rate(count) / 10.0;
            let now = start + Duration::from_millis(100 * tick);
            if let Some(next) = tuner.next(now, count, limit, received as u64, false) {
                count = next;
                counts.push(count);
            }
        }
        counts
    }

    #[test]
    fn connections_grow_only_while_the_file_arrives_faster() {
        let each = 3e6;
        assert_eq!(settle(64, |count| count as f64 * each), [8, 16, 32, 64]);
        // The client gets no more than 40 MB/s, however many connections it has.
        assert_eq!(
            settle(64, |count| (count as f64 * each).min(40e6)),
            [8, 16, 32, 16]
        );
        assert_eq!(settle(64, |_| 20e6), [8, 16, 8]);
        assert_eq!(settle(8, |count| count as f64 * each), [8]);
    }

    #[test]
    fn a_refusal_or_a_smaller_share_reduces_connections_at_once() {
        let start = Instant::now();
        let mut tuner = Tuner::new(Duration::from_secs(2), start, 8);
        assert_eq!(tuner.next(start, 32, 64, 0, true), Some(16));
        assert_eq!(tuner.next(start, 16, 8, 0, false), Some(8));
    }

    #[test]
    fn falling_speed_gives_connections_back() {
        let start = Instant::now();
        let at = |seconds| start + Duration::from_secs(seconds);
        let mut tuner = Tuner::new(Duration::from_secs(2), start, 8);
        assert_eq!(tuner.next(at(1), 16, 16, 0, false), None);
        assert_eq!(tuner.next(at(3), 16, 16, 100, false), None);
        assert_eq!(tuner.next(at(5), 16, 16, 120, false), Some(8));
        // An interrupted network does not cost the configured connections.
        for second in 6..60 {
            assert_eq!(tuner.next(at(second), 8, 8, 120, false), None);
        }
    }

    #[test]
    fn spare_connections_go_to_the_files_that_are_being_fetched() {
        let pool = Connections::new(&DownloadConfig {
            concurrency: 8,
            parts: 8,
            ..DownloadConfig::default()
        });
        let first = pool.join(true);
        assert_eq!(first.limit(), 64);
        let second = pool.join(true);
        assert_eq!((first.limit(), second.limit()), (32, 32));
        let small = pool.join(false);
        assert_eq!((first.limit(), small.limit()), (31, 1));
        let more = (0..8).map(|_| pool.join(true)).collect::<Vec<_>>();
        assert_eq!(first.limit(), 8);
        drop((second, small, more));
        assert_eq!(first.limit(), 64);
    }
}
