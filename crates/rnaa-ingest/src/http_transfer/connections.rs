//! How many connections each file gets, from a budget shared by all downloads.
use super::DownloadConfig;
use std::{
    sync::{Arc, Mutex, MutexGuard},
    time::{Duration, Instant},
};

/// Connections that one file, or all files with an automatic budget, use at most.
pub(super) const MAXIMUM: usize = 64;
/// The automatic budget has at least this many for each file.
const LEAST_EACH: usize = 4;
/// More connections stay only if the files arrive this much faster with them.
const FASTER: f64 = 1.15;
/// Fewer connections stay only if the files certainly do not arrive this much slower.
const AS_FAST: f64 = 0.9;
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
        if let Some(search) = &mut self.search {
            let least = (LEAST_EACH * (self.single + self.parallel)).min(MAXIMUM);
            if let Some(budget) = search.next(now, self.budget, received, least) {
                tracing::info!(budget, "HTTP connections for all downloads");
                self.budget = budget;
            }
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

/// Finds a number of connections with which all files together arrive about as fast
/// as they can.
///
/// Other programs use the same line, and servers send in bursts, so that one speed says
/// little. The present and another number take turns until the difference is larger
/// than its uncertainty. In doubt, the present number stays.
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

/// Turns of each number: 3 are enough for a clear difference on a quiet line.
const TURNS: std::ops::RangeInclusive<usize> = 3..=12;

/// The mean of the logarithms of `other / base` over all turns, and its standard error.
fn advantage(speeds: &[f64]) -> (f64, f64, usize) {
    let (turns, _) = speeds.as_chunks::<2>();
    let gains = turns.iter().map(|[base, other]| (other / base).ln());
    let number = turns.len() as f64;
    let mean = gains.clone().sum::<f64>() / number;
    let spread = gains.map(|gain| (gain - mean).powi(2)).sum::<f64>() / (number - 1.0).max(1.0);
    // Even a quiet line is not steadier than this.
    let error = spread.sqrt().max(0.05) / number.sqrt();
    (mean, error, turns.len())
}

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

    /// Other files are fetched from now on, so that this turn begins again.
    fn restart(&mut self, now: Instant) {
        self.window = None;
        self.settled = self.settled.max(now + WINDOW / 2);
        self.speeds.truncate(self.speeds.len() / 2 * 2);
    }

    /// The number beside `base` in this step, if there is one.
    fn other(&self, base: usize, least: usize) -> Option<usize> {
        match self.step {
            Step::Up { .. } => Some((base * 2).min(MAXIMUM)).filter(|&more| more > base),
            Step::Down => Some((base / 2).max(least)).filter(|&fewer| fewer < base),
        }
    }

    /// Whether the other number is better, once enough is known.
    fn verdict(&self) -> Option<bool> {
        let (mean, error, turns) = advantage(&self.speeds);
        if !self.speeds.len().is_multiple_of(2) || turns < *TURNS.start() {
            return None;
        }
        // Few turns say little about their own uncertainty.
        let doubt = error * (2.0 + 5.0 / (turns as f64 - 1.0));
        let wanted = match self.step {
            Step::Up { .. } => FASTER.ln(),
            Step::Down => AS_FAST.ln(),
        };
        if (mean - wanted).abs() > doubt {
            return Some(mean > wanted);
        }
        (turns >= *TURNS.end())
            .then_some(matches!(self.step, Step::Up { .. }) && mean - error > wanted)
    }

    /// Go on after a trial of the number beside `base`.
    fn decide(&mut self, now: Instant, base: usize, better: bool, other: usize) -> usize {
        let (mean, error, turns) = advantage(&self.speeds);
        let speed = |place: usize| {
            let speeds = self.speeds.iter().skip(place).step_by(2);
            format!("{:.1}", speeds.sum::<f64>() / turns as f64 / 1e6)
        };
        tracing::info!(
            turns,
            "{base} connections: {} MB/s, {other} connections: {} MB/s ({:+.0}% \u{b1} {:.0}%); {} stay",
            speed(0),
            speed(1),
            100.0 * (mean.exp() - 1.0),
            100.0 * error,
            if better { other } else { base },
        );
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
    /// all files so far, and `least` is what these files need.
    fn next(&mut self, now: Instant, count: usize, received: u64, least: usize) -> Option<usize> {
        let mut base = *self.base.get_or_insert(count);
        if base < least {
            // More files than before.
            base = least;
            self.base = Some(base);
            self.speeds.clear();
        }
        // The number of this turn, which a restart can have changed.
        let tried = match self.speeds.len() % 2 {
            1 => self.other(base, least).unwrap_or(base),
            _ => base,
        };
        if tried != count {
            self.window = None;
            self.settled = self.settled.max(now + WINDOW / 2);
            return Some(tried);
        }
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
        self.window = None;
        self.settled = now + WINDOW / 2;
        if rate == 0.0 {
            // An interrupted network says nothing about connections.
            return None;
        }
        let other = loop {
            match (self.other(base, least), self.step) {
                (Some(other), _) => break other,
                (None, Step::Up { first: true }) => self.step = Step::Down,
                // The most or the fewest that are possible.
                (None, _) => {
                    self.hold(now);
                    self.speeds.clear();
                    return None;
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

    /// Pseudorandom numbers from 0 to 1.
    fn random(mut state: u64) -> impl FnMut() -> f64 {
        move || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            (state >> 33) as f64 / f64::from(u32::MAX >> 1)
        }
    }

    /// Let a search choose connections for a network with the given total rate.
    fn settle(start: usize, mut total_rate: impl FnMut(usize) -> f64) -> Vec<usize> {
        let began = Instant::now();
        let mut search = Search::new(began);
        let (mut count, mut received) = (start, 0.0);
        let mut counts = vec![count];
        for tick in 1..6000 {
            received += total_rate(count) / 10.0;
            let now = began + Duration::from_millis(100 * tick);
            if let Some(next) = search.next(now, count, received as u64, LEAST_EACH) {
                count = next;
                counts.push(count);
            }
        }
        counts
    }

    /// Speeds of windows of 6 seconds that differ by a factor of up to 3.
    fn bursts(seed: u64) -> impl FnMut() -> f64 {
        let (mut random, mut tick, mut speed) = (random(seed), 0, 1.0);
        move || {
            if tick % 60 == 0 {
                speed = 3.0_f64.powf(random() - 0.5);
            }
            tick += 1;
            speed
        }
    }

    #[test]
    fn the_fewest_connections_that_reach_the_full_speed_are_found() {
        let each = |rate: f64, most: f64| move |count: usize| (count as f64 * rate).min(most);
        let last = |counts: Vec<usize>| *counts.last().unwrap();
        // Both numbers take turns before one is kept.
        assert_eq!(
            settle(16, each(3e6, 1e9)),
            [16, 32, 16, 32, 16, 32, 64, 32, 64, 32, 64]
        );
        assert_eq!(last(settle(16, each(3e6, 80e6))), 32);
        // 16 and 40 connections were equally fast on a real cluster.
        assert_eq!(last(settle(40, each(2e6, 17e6))), 10);
        assert_eq!(last(settle(16, each(1e6, 16e6))), 16);
        assert_eq!(last(settle(16, |_| 5e6)), 4);
        assert_eq!(settle(16, |_| 0.0), [16]);
    }

    /// Each connection gets the same part of the line, whoever has it.
    #[test]
    fn workers_that_share_a_line_do_not_settle_low() {
        const WORKERS: usize = 24;
        const LINE: f64 = 110e6;
        let began = Instant::now();
        let mut searches: Vec<_> = (0..WORKERS).map(|_| Search::new(began)).collect();
        let mut bursts: Vec<_> = (0..WORKERS).map(|seed| bursts(seed as u64 + 1)).collect();
        let (mut counts, mut received) = ([16; WORKERS], [0.0; WORKERS]);
        // An hour, with several searches.
        for tick in 1..36_000 {
            let all: usize = counts.iter().sum();
            let now = began + Duration::from_millis(100 * tick);
            for worker in 0..WORKERS {
                let part = counts[worker] as f64 / all as f64;
                received[worker] += LINE * part * bursts[worker]() / 10.0;
                let bytes = received[worker] as u64;
                let next = searches[worker].next(now, counts[worker], bytes, LEAST_EACH);
                counts[worker] = next.unwrap_or(counts[worker]);
            }
        }
        let kept: Vec<_> = searches.iter().map(|search| search.base).collect();
        assert!(kept.iter().all(|base| *base >= Some(32)), "{kept:?}");
    }

    #[test]
    fn bursts_do_not_ask_for_more_than_fills_the_line() {
        let ends: Vec<_> = (1..=40)
            .map(|seed| {
                let mut speed = bursts(seed);
                let counts = settle(32, |count| 80e6 * (count as f64 / 32.0).min(1.0) * speed());
                *counts.last().unwrap()
            })
            .collect();
        let more = ends.iter().filter(|&&end| end > 32).count();
        assert!(more <= 2, "{ends:?}");
    }

    #[test]
    fn each_file_has_some_connections() {
        let began = Instant::now();
        let mut search = Search::new(began);
        assert_eq!(search.next(began, 16, 0, 8), None);
        assert_eq!(search.next(began, 16, 0, 32), Some(32));
        assert_eq!(search.next(began, 32, 0, 32), None);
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
