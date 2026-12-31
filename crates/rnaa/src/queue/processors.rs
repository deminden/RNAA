//! The processor time that a worker and its commands really use, measured by the system.
//! What the steps of runs reserve is another number: a run with three of four threads can
//! keep the fourth busy with its download.
use std::{
    collections::VecDeque,
    time::{Duration, Instant},
};

const WINDOW: Duration = Duration::from_secs(3600);
const EVERY: Duration = Duration::from_secs(60);

/// Processor seconds of this process, its ended commands and those that work now.
#[cfg(target_os = "linux")]
pub(super) fn used_seconds(commands: &[u32]) -> Option<f64> {
    let own = |who| {
        // SAFETY: the structure is plain numbers, and the call fills it.
        let usage = unsafe {
            let mut usage = std::mem::zeroed::<libc::rusage>();
            (libc::getrusage(who, &raw mut usage) == 0).then_some(usage)
        }?;
        let seconds = |time: libc::timeval| time.tv_sec as f64 + time.tv_usec as f64 / 1e6;
        Some(seconds(usage.ru_utime) + seconds(usage.ru_stime))
    };
    // SAFETY: the call only reads a constant of the system.
    let ticks = unsafe { libc::sysconf(libc::_SC_CLK_TCK) } as f64;
    let mut all = own(libc::RUSAGE_SELF)? + own(libc::RUSAGE_CHILDREN)?;
    for command in commands {
        // It may end at any time. The next look has its time among the ended ones.
        let stat = std::fs::read_to_string(format!("/proc/{command}/stat")).ok()?;
        let fields: Vec<_> = stat.rsplit_once(')')?.1.split_whitespace().collect();
        let [user, system] = [11, 12].map(|at| fields.get(at)?.parse::<f64>().ok());
        all += (user? + system?) / ticks;
    }
    Some(all)
}

#[cfg(not(target_os = "linux"))]
pub(super) fn used_seconds(_commands: &[u32]) -> Option<f64> {
    None
}

/// The use of processors over the last hour.
#[derive(Default)]
pub(super) struct Meter {
    /// Times, and the processor seconds until then.
    samples: VecDeque<(Instant, f64)>,
}

impl Meter {
    pub fn is_due(&self, now: Instant) -> bool {
        let last = self.samples.back();
        last.is_none_or(|(at, _)| now.saturating_duration_since(*at) >= EVERY)
    }

    pub fn add(&mut self, now: Instant, used: f64) {
        self.samples.push_back((now, used));
        while self
            .samples
            .get(1)
            .is_some_and(|(at, _)| now.saturating_duration_since(*at) >= WINDOW)
        {
            self.samples.pop_front();
        }
    }

    /// The seconds that were measured, and the part of `threads` that was idle in them.
    pub fn idle(&self, threads: u64) -> Option<(f64, f64)> {
        let (first, last) = (self.samples.front()?, self.samples.back()?);
        let seconds = last.0.saturating_duration_since(first.0).as_secs_f64();
        let share = 1.0 - (last.1 - first.1) / (seconds * threads.max(1) as f64);
        (seconds > 0.0).then_some((seconds, share.clamp(0.0, 1.0)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_the_last_hour_counts() {
        let mut meter = Meter::default();
        let start = Instant::now();
        assert!(meter.is_due(start));
        let mut used = 0.0;
        for minute in 0..=180 {
            let now = start + Duration::from_secs(60 * minute);
            // Two hours with one of four threads, and then three.
            used += if minute <= 120 { 60.0 } else { 180.0 };
            meter.add(now, used);
            assert!(!meter.is_due(now + Duration::from_secs(59)));
            if minute == 0 {
                assert!(meter.idle(4).is_none());
            }
            if minute == 120 {
                assert_eq!(meter.idle(4), Some((3600.0, 0.75)));
            }
        }
        assert_eq!(meter.idle(4), Some((3600.0, 0.25)));
        assert_eq!(meter.idle(2), Some((3600.0, 0.0)));
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn work_of_this_process_and_of_commands_is_seen() {
        let before = used_seconds(&[]).unwrap();
        let since = Instant::now();
        while since.elapsed() < Duration::from_millis(300) {
            std::hint::black_box((0..10_000).sum::<u64>());
        }
        let own = used_seconds(&[]).unwrap();
        assert!(own > before);
        // Twice this process.
        assert!(used_seconds(&[std::process::id()]).unwrap() > own + 0.1);
        assert!(used_seconds(&[u32::MAX]).is_none());
    }
}
