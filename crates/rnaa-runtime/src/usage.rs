//! How much a command used the processors and the network, and how long each idled.
pub mod arrivals;

use serde::{Deserialize, Serialize};
use std::{
    sync::{
        Mutex,
        atomic::{AtomicU64, AtomicUsize, Ordering},
    },
    time::{Duration, Instant},
};

/// A level over time, such as the number of threads at work.
pub struct Meter(Mutex<Level>);

#[derive(Clone, Copy)]
struct Level {
    count: usize,
    since: Option<Instant>,
    busy: Duration,
    /// Sum of level times seconds.
    area: f64,
}

impl Level {
    fn advance(&mut self, now: Instant) {
        if let Some(since) = self.since
            && self.count > 0
        {
            let elapsed = now.saturating_duration_since(since);
            self.busy += elapsed;
            self.area += elapsed.as_secs_f64() * self.count as f64;
        }
        self.since = Some(now);
    }
}

impl Meter {
    const fn new() -> Self {
        Self(Mutex::new(Level {
            count: 0,
            since: None,
            busy: Duration::ZERO,
            area: 0.0,
        }))
    }

    fn change(&self, change: impl FnOnce(usize) -> usize) -> Level {
        let mut level = self.0.lock().unwrap_or_else(|poison| poison.into_inner());
        level.advance(Instant::now());
        level.count = change(level.count);
        *level
    }

    pub fn set(&self, count: usize) {
        self.change(|_| count);
    }

    /// Raise the level by one until the guard is dropped.
    pub fn enter(&'static self) -> Entered {
        self.change(|count| count + 1);
        Entered(self)
    }

    /// The level now.
    pub fn level(&self) -> usize {
        self.read().count
    }

    fn read(&self) -> Level {
        self.change(|count| count)
    }
}

pub struct Entered(&'static Meter);

impl Drop for Entered {
    fn drop(&mut self) {
        self.0.change(|count| count.saturating_sub(1));
    }
}

/// Threads that extraction, trimming and quantification were given.
pub static PROCESSORS: Meter = Meter::new();
/// Files that arrive.
pub static TRANSFERS: Meter = Meter::new();
static CONNECTIONS: AtomicUsize = AtomicUsize::new(0);
static RECEIVED: AtomicU64 = AtomicU64::new(0);
static SAMPLES: Mutex<Vec<Sample>> = Mutex::new(Vec::new());

pub fn received(bytes: u64) {
    RECEIVED.fetch_add(bytes, Ordering::Relaxed);
}

/// All bytes that this process has received.
pub fn received_bytes() -> u64 {
    RECEIVED.load(Ordering::Relaxed)
}

/// Connections that are open now.
pub fn connections() -> usize {
    CONNECTIONS.load(Ordering::Relaxed)
}

/// One open HTTP connection.
pub struct Connection(());

impl Connection {
    pub fn open() -> Self {
        CONNECTIONS.fetch_add(1, Ordering::Relaxed);
        Self(())
    }
}

impl Drop for Connection {
    fn drop(&mut self) {
        CONNECTIONS.fetch_sub(1, Ordering::Relaxed);
    }
}

/// The speed of all downloads together in one interval.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Sample {
    /// End of the interval, from the start of sampling.
    pub seconds: f64,
    pub megabytes_per_second: f64,
    pub connections: usize,
}

const INTERVAL: Duration = Duration::from_secs(5);
/// More are joined in pairs, so a long command keeps a coarser record.
const MAX_SAMPLES: usize = 4096;

/// Record samples until `stopped`, which can wait for a short time.
pub fn sample_network(mut stopped: impl FnMut() -> bool) {
    let started = Instant::now();
    let mut every = INTERVAL;
    let (mut last, mut bytes) = (started, RECEIVED.load(Ordering::Relaxed));
    let mut open = Vec::new();
    while !stopped() {
        open.push(CONNECTIONS.load(Ordering::Relaxed));
        let now = Instant::now();
        let elapsed = now - last;
        if elapsed < every {
            continue;
        }
        let total = RECEIVED.load(Ordering::Relaxed);
        let mut samples = SAMPLES.lock().unwrap_or_else(|poison| poison.into_inner());
        samples.push(Sample {
            seconds: (now - started).as_secs_f64(),
            megabytes_per_second: (total - bytes) as f64 / 1e6 / elapsed.as_secs_f64(),
            connections: open.iter().sum::<usize>() / open.len(),
        });
        if samples.len() >= MAX_SAMPLES {
            *samples = join_pairs(&samples);
            every *= 2;
        }
        drop(samples);
        open.clear();
        (last, bytes) = (now, total);
    }
}

/// The speed of all downloads over the last minutes.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct RecentSpeed {
    pub bytes_per_second: f64,
    /// The time that the speed was measured over.
    pub seconds: f64,
    /// The part of it in which a file arrived.
    #[serde(default)]
    pub receiving_seconds: f64,
    /// All that this process has received, with files that are not complete.
    pub received_bytes: u64,
}

/// Long enough to level out the gaps between files.
const RECENT_SECONDS: f64 = 600.0;

pub fn recent_speed() -> RecentSpeed {
    let samples = SAMPLES.lock().unwrap_or_else(|poison| poison.into_inner());
    recent(&samples, RECEIVED.load(Ordering::Relaxed))
}

fn recent(samples: &[Sample], received_bytes: u64) -> RecentSpeed {
    let (mut seconds, mut receiving, mut bytes) = (0.0, 0.0, 0.0);
    for (index, sample) in samples.iter().enumerate().rev() {
        // Sampling starts again at zero with every batch of downloads.
        let before = index
            .checked_sub(1)
            .map_or(0.0, |last| samples[last].seconds);
        let length = sample.seconds - if before < sample.seconds { before } else { 0.0 };
        seconds += length;
        if sample.connections > 0 || sample.megabytes_per_second > 0.0 {
            receiving += length;
        }
        bytes += length * sample.megabytes_per_second * 1e6;
        if seconds >= RECENT_SECONDS {
            break;
        }
    }
    RecentSpeed {
        bytes_per_second: if seconds > 0.0 { bytes / seconds } else { 0.0 },
        seconds,
        receiving_seconds: receiving,
        received_bytes,
    }
}

fn join_pairs(samples: &[Sample]) -> Vec<Sample> {
    samples
        .chunks(2)
        .map(|pair| Sample {
            seconds: pair[pair.len() - 1].seconds,
            megabytes_per_second: pair.iter().map(|one| one.megabytes_per_second).sum::<f64>()
                / pair.len() as f64,
            connections: pair.iter().map(|one| one.connections).sum::<usize>() / pair.len(),
        })
        .collect()
}

/// More connections that did not make the downloads faster.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct NetworkLimit {
    pub fewer_connections: usize,
    pub fewer_megabytes_per_second: f64,
    pub more_connections: usize,
    pub more_megabytes_per_second: f64,
}

/// Compare the speed with many connections and with at most half of them.
/// Returns nothing while either has under half a minute of samples.
fn network_limit(samples: &[Sample]) -> Option<NetworkLimit> {
    const ENOUGH: usize = 6;
    let active = || samples.iter().filter(|sample| sample.connections > 0);
    let most = active().map(|sample| sample.connections).max()?;
    let median = |chosen: &dyn Fn(usize) -> bool| {
        let mut group: Vec<_> = active()
            .filter(|sample| chosen(sample.connections))
            .collect();
        if group.len() < ENOUGH {
            return None;
        }
        group.sort_by(|a, b| a.megabytes_per_second.total_cmp(&b.megabytes_per_second));
        let speed = group[group.len() / 2].megabytes_per_second;
        group.sort_by_key(|sample| sample.connections);
        Some((group[group.len() / 2].connections, speed))
    };
    let (more, fast) = median(&|open| open * 4 >= most * 3)?;
    let (fewer, slow) = median(&|open| open * 2 <= most)?;
    // Next to nothing arrived: an outage says nothing about connections.
    const STALLED: f64 = 0.1;
    (slow.min(fast) >= STALLED && fast < slow * 1.15).then_some(NetworkLimit {
        fewer_connections: fewer,
        fewer_megabytes_per_second: slow,
        more_connections: more,
        more_megabytes_per_second: fast,
    })
}

/// What a command used, from the start of the window.
pub struct Window {
    started: Instant,
    processors: Level,
    transfers: Level,
    received: u64,
    samples: usize,
}

#[derive(Clone, Debug, Serialize)]
pub struct Usage {
    pub seconds: f64,
    pub processors: Processors,
    pub network: Network,
}

#[derive(Clone, Debug, Serialize)]
pub struct Processors {
    pub budget_threads: usize,
    /// Threads given to extraction, trimming and quantification, on average.
    pub mean_threads: f64,
    /// Time in which none of them ran.
    pub idle_seconds: f64,
    pub idle_share: f64,
}

#[derive(Clone, Debug, Serialize)]
pub struct Network {
    pub bytes: u64,
    /// While at least one file arrived.
    pub megabytes_per_second: f64,
    /// Time in which no file arrived.
    pub idle_seconds: f64,
    pub idle_share: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub limit: Option<NetworkLimit>,
    pub samples: Vec<Sample>,
}

/// A size as people read it.
pub fn gigabytes(bytes: u64) -> String {
    format!("{:.1} GB", bytes as f64 / 1e9)
}

/// CPU threads that this process may use.
pub fn available_threads() -> usize {
    std::thread::available_parallelism().map_or(1, usize::from)
}

/// A speed with two significant digits, or whole numbers from 10 on.
pub fn speed(megabytes_per_second: f64) -> String {
    match megabytes_per_second {
        speed if speed >= 9.95 => format!("{speed:.0} MB/s"),
        speed if speed >= 0.95 => format!("{speed:.1} MB/s"),
        speed if speed >= 0.01 => format!("{speed:.2} MB/s"),
        speed if speed > 0.0 => "under 0.01 MB/s".into(),
        _ => "0 MB/s".into(),
    }
}

impl Window {
    pub fn open() -> Self {
        Self {
            started: Instant::now(),
            processors: PROCESSORS.read(),
            transfers: TRANSFERS.read(),
            received: RECEIVED.load(Ordering::Relaxed),
            samples: SAMPLES
                .lock()
                .unwrap_or_else(|poison| poison.into_inner())
                .len(),
        }
    }

    pub fn close(&self, budget_threads: usize) -> Usage {
        let seconds = self.started.elapsed().as_secs_f64().max(1e-9);
        let idle = |now: Level, before: Level| {
            (seconds - (now.busy - before.busy).as_secs_f64()).clamp(0.0, seconds)
        };
        let processors = PROCESSORS.read();
        let transfers = TRANSFERS.read();
        let bytes = RECEIVED.load(Ordering::Relaxed) - self.received;
        let (cpu, net) = (
            idle(processors, self.processors),
            idle(transfers, self.transfers),
        );
        let all = SAMPLES.lock().unwrap_or_else(|poison| poison.into_inner());
        let samples = all.get(self.samples..).unwrap_or(&all).to_vec();
        Usage {
            seconds,
            processors: Processors {
                budget_threads,
                mean_threads: (processors.area - self.processors.area) / seconds,
                idle_seconds: cpu,
                idle_share: cpu / seconds,
            },
            network: Network {
                bytes,
                megabytes_per_second: bytes as f64 / 1e6 / (seconds - net).max(1e-9),
                idle_seconds: net,
                idle_share: net / seconds,
                limit: network_limit(&samples),
                samples,
            },
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn samples(groups: &[(usize, usize, f64)]) -> Vec<Sample> {
        let repeat = |&(count, connections, speed): &(usize, usize, f64)| {
            (0..count).map(move |_| Sample {
                seconds: 0.0,
                megabytes_per_second: speed,
                connections,
            })
        };
        groups.iter().flat_map(repeat).collect()
    }

    #[test]
    fn a_limit_needs_enough_samples_with_few_and_with_many_connections() {
        let limit = network_limit(&samples(&[(8, 16, 100.0), (8, 64, 105.0)])).unwrap();
        assert_eq!((limit.fewer_connections, limit.more_connections), (16, 64));
        assert!(network_limit(&samples(&[(8, 16, 50.0), (8, 64, 100.0)])).is_none());
        assert!(network_limit(&samples(&[(3, 16, 100.0), (8, 64, 100.0)])).is_none());
        assert!(network_limit(&samples(&[(20, 64, 100.0)])).is_none());
        assert!(network_limit(&samples(&[(8, 16, 0.02), (8, 64, 0.01)])).is_none());
        assert!(network_limit(&[]).is_none());
    }

    #[test]
    fn the_recent_speed_covers_the_last_minutes_of_every_batch() {
        let sample = |seconds, megabytes_per_second| Sample {
            seconds,
            megabytes_per_second,
            connections: 8,
        };
        assert_eq!(recent(&[], 0).seconds, 0.0);
        let speed = recent(
            &[sample(5.0, 10.0), sample(10.0, 30.0), sample(20.0, 5.0)],
            9,
        );
        assert_eq!((speed.seconds, speed.bytes_per_second), (20.0, 12.5e6));
        assert_eq!(speed.receiving_seconds, 20.0);
        let speed = recent(&[sample(700.0, 90.0), sample(1400.0, 1.0)], 9);
        assert_eq!((speed.seconds, speed.bytes_per_second), (700.0, 1e6));
        // A second batch of downloads.
        let speed = recent(&[sample(50.0, 10.0), sample(50.0, 30.0)], 9);
        assert_eq!((speed.seconds, speed.bytes_per_second), (100.0, 20e6));
    }

    #[test]
    fn small_speeds_keep_their_digits() {
        let texts = [120.4, 9.96, 3.52, 0.95, 0.342, 0.004, 0.0].map(speed);
        let expected = [
            "120 MB/s",
            "10 MB/s",
            "3.5 MB/s",
            "0.9 MB/s",
            "0.34 MB/s",
            "under 0.01 MB/s",
            "0 MB/s",
        ];
        assert_eq!(texts, expected);
    }

    #[test]
    fn meters_count_busy_time_and_level() {
        static METER: Meter = Meter::new();
        let one = METER.enter();
        let two = METER.enter();
        std::thread::sleep(Duration::from_millis(30));
        drop(one);
        drop(two);
        let busy = METER.read();
        assert!(busy.busy >= Duration::from_millis(30));
        assert!(busy.area >= busy.busy.as_secs_f64() * 1.5);
        std::thread::sleep(Duration::from_millis(5));
        assert_eq!(METER.read().busy, busy.busy);
    }

    #[test]
    fn a_long_record_is_joined_in_pairs() {
        let joined = join_pairs(&samples(&[(2, 4, 10.0), (1, 8, 30.0)]));
        assert_eq!(joined.len(), 2);
        assert_eq!(
            (joined[1].connections, joined[1].megabytes_per_second),
            (8, 30.0)
        );
    }
}
