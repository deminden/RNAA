//! How many connections each file gets, from a budget shared by all downloads.
use super::DownloadConfig;
use std::{
    sync::{Arc, Mutex, MutexGuard},
    time::{Duration, Instant},
};

/// Connections that one file, or all files with an automatic budget, use at most.
pub(super) const MAXIMUM: usize = 64;
/// The automatic budget does not go below this.
const MINIMUM: usize = 4;
/// More connections stay only if the files arrive this much faster with them.
const FASTER: f64 = 1.15;
/// Fewer connections stay if the files arrive nearly as fast.
const AS_FAST: f64 = 0.95;
/// How long the speed with a number of connections is measured. New connections
/// get half of this to start.
const WINDOW: Duration = Duration::from_secs(6);
/// Time until the number is looked for again.
const HOLD: Duration = Duration::from_secs(600);
/// Time without new connections after a server asked for less load.
const REFUSED: Duration = Duration::from_secs(90);

/// The connections of one command. Their number is given, or it starts at
/// `concurrency` x `parts` and is then found by measuring.
pub(crate) struct Connections {
    /// One connection for each file is a request not to divide files.
    divide: bool,
    state: Mutex<State>,
}

struct State {
    budget: usize,
    single: usize,
    parallel: usize,
    search: Option<Search>,
}

impl Connections {
    pub(crate) fn new(config: &DownloadConfig) -> Arc<Self> {
        let started = config.concurrency.saturating_mul(config.parts);
        let automatic = config.connections == 0;
        Arc::new(Self {
            divide: config.parts > 1,
            state: Mutex::new(State {
                budget: if automatic {
                    started
                } else {
                    config.connections
                },
                single: 0,
                parallel: 0,
                search: automatic.then(|| Search::new(Instant::now())),
            }),
        })
    }

    fn state(&self) -> MutexGuard<'_, State> {
        self.state.lock().expect("download connections")
    }

    /// Count a file that is being fetched until the share is dropped.
    pub(super) fn join(self: &Arc<Self>, parallel: bool) -> Share {
        self.state().change(parallel, |files| files + 1);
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

impl State {
    fn change(&mut self, parallel: bool, change: impl FnOnce(usize) -> usize) {
        let files = if parallel {
            &mut self.parallel
        } else {
            &mut self.single
        };
        *files = change(*files);
        // The speeds before and after cannot be compared.
        if let Some(search) = &mut self.search {
            search.restart(Instant::now());
        }
    }

    fn share(&mut self, now: Instant, received: u64) -> usize {
        if let Some(search) = &mut self.search
            && let Some(budget) = search.next(now, self.budget, received)
        {
            tracing::info!(budget, "HTTP connections for all downloads");
            self.budget = budget;
        }
        (self.budget.saturating_sub(self.single) / self.parallel.max(1)).clamp(1, MAXIMUM)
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
    /// The part of the budget that this file can use now. It changes when other
    /// files start or end, and when another budget is tried.
    pub(super) fn limit(&self) -> usize {
        if !self.parallel || !self.connections.divide {
            return 1;
        }
        let received = rnaa_runtime::usage::received_bytes();
        self.connections.state().share(Instant::now(), received)
    }
}

impl Drop for Share {
    fn drop(&mut self) {
        self.connections
            .state()
            .change(self.parallel, |files| files - 1);
    }
}

/// Finds the smallest number of connections with which all files together arrive
/// about as fast as they can.
struct Search {
    settled: Instant,
    window: Option<(Instant, u64)>,
    step: Step,
    /// The best number so far, and the highest speed.
    best: (usize, f64),
}

#[derive(Clone, Copy, PartialEq)]
enum Step {
    /// Measure the present number.
    Measure,
    /// More connections were opened. `first` says that none helped so far.
    Up {
        first: bool,
    },
    Down,
}

impl Search {
    fn new(now: Instant) -> Self {
        Self {
            settled: now + WINDOW / 2,
            window: None,
            step: Step::Measure,
            best: (0, 0.0),
        }
    }

    fn restart(&mut self, now: Instant) {
        self.window = None;
        self.settled = self.settled.max(now + WINDOW / 2);
    }

    fn try_count(&mut self, now: Instant, count: usize, step: Step) -> Option<usize> {
        self.step = step;
        self.settled = now + WINDOW / 2;
        self.window = None;
        Some(count)
    }

    fn fewer(&mut self, now: Instant) -> Option<usize> {
        match self.best.0 / 2 {
            fewer if fewer >= MINIMUM => self.try_count(now, fewer, Step::Down),
            _ => self.settle(now),
        }
    }

    fn settle(&mut self, now: Instant) -> Option<usize> {
        let best = self.best.0;
        self.try_count(now, best, Step::Measure);
        self.settled = now + HOLD;
        Some(best)
    }

    /// Return a new number when it should change. `received` counts the bytes of
    /// all files so far.
    fn next(&mut self, now: Instant, count: usize, received: u64) -> Option<usize> {
        if now < self.settled {
            return None;
        }
        let Some((start, bytes)) = self.window else {
            self.window = Some((now, received));
            return None;
        };
        let elapsed = now.duration_since(start);
        if elapsed < WINDOW {
            return None;
        }
        let rate = received.saturating_sub(bytes) as f64 / elapsed.as_secs_f64();
        if rate == 0.0 {
            // An interrupted network says nothing about connections.
            self.restart(now);
            return None;
        }
        let more = (count * 2).min(MAXIMUM);
        match self.step {
            Step::Measure => {
                self.best = (count, rate);
                if more > count {
                    self.try_count(now, more, Step::Up { first: true })
                } else {
                    self.fewer(now)
                }
            }
            Step::Up { .. } if rate >= self.best.1 * FASTER => {
                self.best = (count, rate);
                if more > count {
                    self.try_count(now, more, Step::Up { first: false })
                } else {
                    self.settle(now)
                }
            }
            Step::Up { first: true } => self.fewer(now),
            Step::Up { first: false } => self.settle(now),
            Step::Down if rate >= self.best.1 * AS_FAST => {
                self.best = (count, rate.max(self.best.1));
                self.fewer(now)
            }
            Step::Down => self.settle(now),
        }
        .filter(|&next| next != count)
    }
}

/// Follows the share of one file, unless its server asks for less load.
#[derive(Default)]
pub(super) struct Tuner {
    hold_until: Option<Instant>,
}

impl Tuner {
    /// Return a new count when it should change.
    pub(super) fn next(
        &mut self,
        now: Instant,
        count: usize,
        limit: usize,
        refused: bool,
    ) -> Option<usize> {
        if refused && count > 1 {
            self.hold_until = Some(now + REFUSED);
            return Some((count / 2).min(limit));
        }
        let held = self.hold_until.is_some_and(|until| now < until);
        (count > limit || count < limit && !held).then_some(limit)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Let a search choose connections for a network with the given total rate.
    fn settle(start: usize, total_rate: impl Fn(usize) -> f64) -> Vec<usize> {
        let began = Instant::now();
        let mut search = Search::new(began);
        let (mut count, mut received) = (start, 0.0);
        let mut counts = vec![count];
        for tick in 1..1200 {
            received += total_rate(count) / 10.0;
            let now = began + Duration::from_millis(100 * tick);
            if let Some(next) = search.next(now, count, received as u64) {
                count = next;
                counts.push(count);
            }
        }
        counts
    }

    #[test]
    fn the_fewest_connections_that_reach_the_full_speed_are_found() {
        let each = |rate: f64, most: f64| move |count: usize| (count as f64 * rate).min(most);
        assert_eq!(settle(16, each(3e6, 1e9)), [16, 32, 64]);
        assert_eq!(settle(16, each(3e6, 80e6)), [16, 32, 64, 32]);
        // 16 and 40 connections were equally fast on a real cluster.
        assert_eq!(settle(40, each(2e6, 17e6)), [40, 64, 20, 10, 5, 10]);
        assert_eq!(settle(16, each(1e6, 16e6)), [16, 32, 8, 16]);
        assert_eq!(settle(16, |_| 5e6), [16, 32, 8, 4]);
        assert_eq!(settle(16, |_| 0.0), [16]);
    }

    #[test]
    fn a_file_follows_its_share_until_the_server_refuses() {
        let start = Instant::now();
        let mut tuner = Tuner::default();
        assert_eq!(tuner.next(start, 8, 16, false), Some(16));
        assert_eq!(tuner.next(start, 16, 16, false), None);
        assert_eq!(tuner.next(start, 16, 5, false), Some(5));
        assert_eq!(tuner.next(start, 32, 64, true), Some(16));
        assert_eq!(tuner.next(start, 16, 64, false), None);
        assert_eq!(tuner.next(start, 16, 8, false), Some(8));
        assert_eq!(tuner.next(start + REFUSED, 8, 64, false), Some(64));
    }

    #[test]
    fn spare_connections_go_to_the_files_that_are_being_fetched() {
        let pool = |connections, parts| {
            Connections::new(&DownloadConfig {
                connections,
                concurrency: 8,
                parts,
                ..DownloadConfig::default()
            })
        };
        for pool in [pool(0, 8), pool(64, 3)] {
            let first = pool.join(true);
            assert_eq!(first.limit(), 64);
            let second = pool.join(true);
            assert_eq!((first.limit(), second.limit()), (32, 32));
            let small = pool.join(false);
            assert_eq!((first.limit(), small.limit()), (31, 1));
            let more = (0..8).map(|_| pool.join(true)).collect::<Vec<_>>();
            assert_eq!(first.limit(), 6);
            drop((second, small, more));
            assert_eq!(first.limit(), 64);
        }
        assert_eq!(pool(20, 1).join(true).limit(), 1);
        assert_eq!(pool(20, 8).join(true).limit(), 20);
    }
}
