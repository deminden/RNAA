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
///
/// Other programs use the same line, so that one speed says little. The present and
/// another number take turns, and both turns have to agree before it changes.
struct Search {
    settled: Instant,
    window: Option<(Instant, u64)>,
    /// The number that is kept, unless the trial finds a better one.
    base: Option<usize>,
    step: Step,
    /// Speeds with the present and the other number, in turns.
    speeds: Vec<f64>,
}

#[derive(Clone, Copy, PartialEq)]
enum Step {
    /// Try more connections. `first` says that none helped so far.
    Up {
        first: bool,
    },
    Down,
}

/// Turns of each number.
const TURNS: usize = 2;

impl Search {
    fn new(now: Instant) -> Self {
        Self {
            settled: now + WINDOW / 2,
            window: None,
            base: None,
            step: Step::Up { first: true },
            speeds: Vec::new(),
        }
    }

    fn restart(&mut self, now: Instant) {
        self.window = None;
        self.settled = self.settled.max(now + WINDOW / 2);
    }

    /// The number beside `base` in this step, if there is one.
    fn other(&self, base: usize) -> Option<usize> {
        match self.step {
            Step::Up { .. } => Some((base * 2).min(MAXIMUM)).filter(|&more| more > base),
            Step::Down => Some(base / 2).filter(|&fewer| fewer >= MINIMUM),
        }
    }

    /// Whether the other number is better, once enough is known.
    fn verdict(&self) -> Option<bool> {
        let (turns, _) = self.speeds.as_chunks::<2>();
        let sum = |place: usize| -> f64 { turns.iter().map(|turn| turn[place]).sum() };
        // One turn may be a little worse than all of them together.
        let (all, each) = match self.step {
            Step::Up { .. } => (FASTER, 1.0),
            Step::Down => (AS_FAST, AS_FAST * AS_FAST),
        };
        if turns.iter().any(|turn| turn[1] < turn[0] * each) {
            return Some(false);
        }
        (turns.len() >= TURNS).then(|| sum(1) >= sum(0) * all)
    }

    /// Go on after a trial of the number beside `base`.
    fn decide(&mut self, now: Instant, base: usize, better: bool, other: usize) -> usize {
        self.speeds.clear();
        let (base, step) = match (self.step, better) {
            (Step::Up { .. }, true) => (other, Some(Step::Up { first: false })),
            (Step::Up { first: true }, false) => (base, Some(Step::Down)),
            (Step::Up { first: false }, false) | (Step::Down, false) => (base, None),
            (Step::Down, true) => (other, Some(Step::Down)),
        };
        self.base = Some(base);
        match step {
            Some(step) => self.step = step,
            None => self.hold(now),
        }
        base
    }

    /// Keep the number for a while, and then look again.
    fn hold(&mut self, now: Instant) {
        self.step = Step::Up { first: true };
        self.settled = now + HOLD;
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
        self.restart(now);
        if rate == 0.0 {
            // An interrupted network says nothing about connections.
            return None;
        }
        self.settled = now + WINDOW / 2;
        let base = *self.base.get_or_insert(count);
        let other = loop {
            match (self.other(base), self.step) {
                (Some(other), _) => break other,
                (None, Step::Up { first: true }) => self.step = Step::Down,
                // The most or the fewest that are possible.
                (None, _) => {
                    self.hold(now);
                    return (base != count).then_some(base);
                }
            }
        };
        self.speeds.push(rate);
        let next = match self.verdict() {
            Some(better) => self.decide(now, base, better, other),
            None if self.speeds.len() % 2 == 1 => other,
            None => base,
        };
        (next != count).then_some(next)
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
        for tick in 1..3000 {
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
        let last = |counts: Vec<usize>| *counts.last().unwrap();
        // Both numbers take turns before one is kept.
        assert_eq!(settle(16, each(3e6, 1e9)), [16, 32, 16, 32, 64, 32, 64]);
        assert_eq!(last(settle(16, each(3e6, 80e6))), 32);
        // 16 and 40 connections were equally fast on a real cluster.
        assert_eq!(last(settle(40, each(2e6, 17e6))), 10);
        assert_eq!(last(settle(16, each(1e6, 16e6))), 16);
        assert_eq!(last(settle(16, |_| 5e6)), 4);
        assert_eq!(settle(16, |_| 0.0), [16]);
    }

    /// Workers on one line change each other's speed all the time.
    #[test]
    fn workers_that_share_a_line_do_not_settle_low() {
        const WORKERS: usize = 40;
        const LINE: f64 = 180e6;
        let began = Instant::now();
        let mut searches: Vec<_> = (0..WORKERS).map(|_| Search::new(began)).collect();
        let (mut counts, mut received) = ([16; WORKERS], [0.0; WORKERS]);
        let mut activity = [1.0; WORKERS];
        let mut state = 11_u64;
        let mut random = move || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            (state >> 33) as f64 / f64::from(u32::MAX >> 1)
        };
        for tick in 1..6000 {
            // Files end, and servers are fast or slow for some seconds.
            for active in &mut activity {
                if random() < 0.01 {
                    *active = 0.3 + 1.4 * random();
                }
            }
            let share = |worker: usize| counts[worker] as f64 * activity[worker];
            let all: f64 = (0..WORKERS).map(share).sum();
            for (worker, received) in received.iter_mut().enumerate() {
                *received += LINE * share(worker) / all / 10.0;
            }
            let now = began + Duration::from_millis(100 * tick);
            for (worker, search) in searches.iter_mut().enumerate() {
                let received = received[worker] as u64;
                if let Some(next) = search.next(now, counts[worker], received) {
                    counts[worker] = next;
                }
            }
        }
        counts.sort_unstable();
        let low = counts.iter().filter(|&&count| count < 16).count();
        assert!(low <= WORKERS / 20, "{counts:?}");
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
