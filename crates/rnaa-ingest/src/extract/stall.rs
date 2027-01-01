//! Ends the steps that pass reads to each other in memory if they only wait.
//!
//! A mistake in the order in which they wait for each other would otherwise hold a run,
//! its threads and its memory for ever. Files and separate steps cannot wait like that, so
//! the run is done with them instead.
use super::*;
use rnaa_storage::process_memory::processor_seconds;
use std::sync::mpsc::{RecvTimeoutError, channel};

/// How often to look. This is also how soon a request to end reaches threads that wait.
const LOOK: Duration = Duration::from_secs(2);
/// A process that uses less of one processor than this only waits.
const IDLE_SHARE: f64 = 0.05;

#[derive(Clone, Copy)]
struct Patience {
    /// Time without any block if the whole process only waits.
    idle: Duration,
    /// The same if something else uses the processors. One of the steps may then wait for
    /// memory or disk that other runs hold.
    busy: Duration,
}

const PATIENCE: Patience = Patience {
    idle: Duration::from_secs(10 * 60),
    busy: Duration::from_secs(60 * 60),
};

/// Since when nothing moved. Time in which the process did not run at all, as on a
/// computer that slept, does not count.
struct Quiet {
    moves: u64,
    processor: Option<f64>,
    lasted: Duration,
}

impl Quiet {
    fn new(moves: u64) -> Self {
        Self {
            moves,
            processor: processor_seconds(false),
            lasted: Duration::ZERO,
        }
    }

    /// Whether the steps wait for each other.
    fn is_stalled(&mut self, moves: u64, passed: Duration, patience: Patience) -> bool {
        if moves != self.moves {
            *self = Self::new(moves);
            return false;
        }
        self.lasted += passed.min(2 * LOOK);
        if self.lasted < patience.idle {
            return false;
        }
        let used = processor_seconds(false)
            .zip(self.processor)
            .map(|(now, then)| now - then);
        let idle = used.is_some_and(|used| used < IDLE_SHARE * self.lasted.as_secs_f64());
        idle || self.lasted >= patience.busy
    }
}

/// Do the work of several steps, whose reads pass through `links`.
pub(super) fn watched<T>(
    links: &[&Written],
    fence: &Fence<'_>,
    work: impl FnOnce() -> Result<T>,
) -> Result<T> {
    with_patience(links, fence, work, PATIENCE, LOOK)
}

fn with_patience<T>(
    links: &[&Written],
    fence: &Fence<'_>,
    work: impl FnOnce() -> Result<T>,
    patience: Patience,
    look: Duration,
) -> Result<T> {
    std::thread::scope(|scope| {
        let (done, wait) = channel::<()>();
        let watch = std::thread::Builder::new()
            .name("rnaa-watch".into())
            .spawn_scoped(scope, move || {
                let moves = || links.iter().map(|link| link.moves()).sum();
                let mut quiet = Quiet::new(moves());
                let mut last = Instant::now();
                while wait.recv_timeout(look) == Err(RecvTimeoutError::Timeout) {
                    let passed = last.elapsed();
                    last = Instant::now();
                    let stalled = quiet.is_stalled(moves(), passed, patience);
                    // Threads that wait for reads see no request to end.
                    if stalled || quiet.lasted > look && fence.check_now().is_err() {
                        links.iter().for_each(|link| link.end());
                        return stalled.then_some(quiet.lasted);
                    }
                }
                None
            })?;
        let result = work();
        drop(done);
        let stalled = watch
            .join()
            .map_err(|_| anyhow::anyhow!("watching thread panicked"))?;
        match (result, stalled) {
            (Err(_), Some(time)) => {
                fence.check_now()?;
                Err(StreamingFailed::Trimming(format!(
                    "no read moved for {} s, and the steps only waited",
                    time.as_secs()
                ))
                .into())
            }
            (result, _) => result,
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Read as _;

    const MILLIS: fn(u64) -> Duration = Duration::from_millis;

    /// A writer that waits for a reader that waits for the other mate.
    fn wait_for_each_other(fence: &Fence<'_>, patience: Patience) -> Result<()> {
        let (writers, mut readers, passed) = pipe(Link::TO_TRIMMING, 2);
        let work = || {
            std::thread::scope(|scope| {
                let reader = scope.spawn(move || readers[1].read_to_end(&mut Vec::new()));
                // The writer never comes to the second mate.
                writers[0].send(vec![1; 1024])?;
                let read = reader.join().expect("reader");
                assert!(read.is_err());
                drop(writers);
                read.map(drop).map_err(Into::into)
            })
        };
        with_patience(&[&passed], fence, work, patience, MILLIS(20))
    }

    #[test]
    fn steps_that_wait_for_each_other_are_ended() {
        let patience = |idle, busy| Patience {
            idle: MILLIS(idle),
            busy: MILLIS(busy),
        };
        // Other tests use processors, so the longer time decides.
        let error = wait_for_each_other(&Fence::never(), patience(50, 200)).unwrap_err();
        let failed = error.downcast_ref::<StreamingFailed>();
        assert!(
            matches!(failed, Some(StreamingFailed::Trimming(_))),
            "{error:#}"
        );

        let ended = || anyhow::bail!("asked to end");
        let fence = Fence::unthrottled(&ended);
        let error = wait_for_each_other(&fence, patience(60_000, 60_000)).unwrap_err();
        assert!(error.downcast_ref::<StreamingFailed>().is_none());
    }

    #[test]
    fn only_time_without_reads_counts() {
        let patience = Patience {
            idle: Duration::from_secs(10),
            busy: Duration::from_secs(20),
        };
        let mut quiet = Quiet::new(0);
        quiet.processor = Some(-1e9);
        let mut looks = 0;
        for moves in [1, 2, 2, 2] {
            assert!(!quiet.is_stalled(moves, LOOK, patience));
            quiet.processor = Some(-1e9);
        }
        // A long sleep counts as two looks, and a busy process gets more time.
        while !quiet.is_stalled(2, Duration::from_secs(3600), patience) {
            looks += 1;
        }
        assert_eq!(looks, 3);
        quiet.processor = processor_seconds(false).map(|now| now + 1.0);
        quiet.lasted = patience.idle;
        assert!(quiet.is_stalled(2, LOOK, patience));
    }
}
