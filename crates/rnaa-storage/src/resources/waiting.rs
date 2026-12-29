//! Tell people what a command waits for, and end a wait that nothing can end.
use super::AdmissionWait;
use rnaa_runtime::usage::gigabytes;
use std::{
    fmt,
    sync::Mutex,
    time::{Duration, Instant},
};

/// Shorter waits are normal between runs and only go to the log.
const NOTEWORTHY: Duration = Duration::from_secs(5);
/// Waiting workers of one command share one line per minute.
const REPEAT: Duration = Duration::from_secs(60);
/// Without another reservation only something outside RNAA can free capacity.
const ALONE: Duration = Duration::from_secs(60);
/// Tasks of the same command end by themselves, but one can count for long before
/// anything in its claim changes. Only work that hangs stays quiet for so many
/// times the configured wait.
const OWN_PATIENCE: u32 = 12;
/// Even if others come and go, a wait ends after this many times the configured one.
const MOST_PATIENCE: u32 = 48;

static LAST_LINE: Mutex<Option<Instant>> = Mutex::new(None);

/// One wait for shared capacity, from the first refusal.
pub struct CapacityWait {
    started: Instant,
    timeout: Duration,
    alone: Option<Instant>,
    /// The last change among the other tasks, and when it was seen.
    moved: (u64, Instant),
}

impl CapacityWait {
    pub fn new(timeout: Duration) -> Self {
        let started = Instant::now();
        Self {
            started,
            timeout,
            alone: None,
            moved: (0, started),
        }
    }

    pub fn started(&self) -> Instant {
        self.started
    }

    pub fn is_over(&self) -> bool {
        self.started.elapsed() >= OWN_PATIENCE * self.timeout
    }

    /// Time left for this shortage. None is left once it is time to give up.
    pub fn remaining(&mut self, stage: &str, wait: &AdmissionWait) -> Option<Duration> {
        let now = Instant::now();
        if wait.live_reservations > 0 {
            self.alone = None;
        } else {
            self.alone.get_or_insert(now);
        }
        if self.moved.0 != wait.mark {
            self.moved = (wait.mark, now);
        }
        let patience = match wait.own_reservations {
            0 => self.timeout,
            _ => OWN_PATIENCE * self.timeout,
        };
        let mut remaining = patience
            .saturating_sub(now - self.moved.1)
            .min((MOST_PATIENCE * self.timeout).saturating_sub(now - self.started));
        if let Some(alone) = self.alone {
            remaining = remaining.min(ALONE.saturating_sub(now - alone));
        }
        if remaining.is_zero() {
            return None;
        }
        if now - self.started >= NOTEWORTHY && line_is_due(now) {
            eprintln!("{}", line(stage, wait, remaining));
        }
        Some(remaining)
    }
}

fn line_is_due(now: Instant) -> bool {
    let mut last = LAST_LINE
        .lock()
        .unwrap_or_else(|poison| poison.into_inner());
    let due = last.is_none_or(|last| now.saturating_duration_since(last) >= REPEAT);
    if due {
        *last = Some(now);
    }
    due
}

fn line(stage: &str, wait: &AdmissionWait, remaining: Duration) -> String {
    let helper = match wait.live_reservations {
        0 => "no other work of RNAA holds any, so only you or another program can free it".into(),
        count => format!("{count} other task(s) of RNAA hold the rest"),
    };
    format!(
        "waiting: {stage} {wait}; {helper}. Gives up in {} s if nothing changes",
        remaining.as_secs().max(1)
    )
}

impl fmt::Display for AdmissionWait {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (requested, available) = match self.resource {
            "CPU" => (
                format!("{} CPU thread(s)", self.requested),
                self.available.to_string(),
            ),
            resource => (
                format!("{} of {resource}", gigabytes(self.requested)),
                gigabytes(self.available),
            ),
        };
        write!(f, "needs {requested}, and {available} can be used")?;
        if let Some(path) = &self.path {
            write!(f, " in {}", path.display())?;
            if let Some(name) = crate::filesystem::type_name(path) {
                write!(f, " ({name})")?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn shortage(live_reservations: usize) -> AdmissionWait {
        AdmissionWait {
            resource: "disk",
            requested: 52_300_000_000,
            available: 3_100_000_000,
            live_reservations,
            own_reservations: 0,
            mark: 1,
            path: Some("/nonexistent/project".into()),
        }
    }

    #[test]
    fn a_shortage_that_no_reservation_can_end_is_given_up_early() {
        let minutes = Duration::from_secs(300);
        let mut wait = CapacityWait::new(minutes);
        assert!(wait.remaining("extract", &shortage(1)).unwrap() > ALONE);
        assert!(wait.remaining("extract", &shortage(0)).unwrap() <= ALONE);
        wait.alone = Some(Instant::now() - ALONE);
        assert!(wait.remaining("extract", &shortage(0)).is_none());
        assert!(wait.remaining("extract", &shortage(1)).is_some());
        assert!(
            CapacityWait::new(Duration::ZERO)
                .remaining("extract", &shortage(1))
                .is_none()
        );
    }

    #[test]
    fn a_wait_behind_work_that_goes_on_is_not_given_up() {
        let timeout = Duration::from_secs(300);
        let late = Instant::now() - 2 * timeout;
        let mut wait = CapacityWait::new(timeout);
        (wait.started, wait.moved) = (late, (1, late));
        assert!(wait.remaining("quant", &shortage(1)).is_none());
        // The other task took a step, or belongs to this command.
        let moved = AdmissionWait {
            mark: 2,
            ..shortage(1)
        };
        assert!(wait.remaining("quant", &moved).is_some());
        wait.moved = (1, late);
        let own = AdmissionWait {
            own_reservations: 1,
            ..shortage(1)
        };
        assert!(wait.remaining("quant", &own).is_some());
        wait.started = Instant::now() - MOST_PATIENCE * timeout;
        assert!(wait.remaining("quant", &own).is_none());
        assert_eq!(own.need(), crate::error::Need::Turn);
        assert_ne!(shortage(0).need(), crate::error::Need::Turn);
    }

    #[test]
    fn the_line_names_the_place_the_sizes_and_the_end() {
        let text = line("extract", &shortage(0), Duration::from_secs(55));
        for part in [
            "waiting: extract needs 52.3 GB of disk, and 3.1 GB can be used in /nonexistent/project",
            "no other work of RNAA",
            "Gives up in 55 s",
        ] {
            assert!(text.contains(part), "{text}");
        }
        assert!(line("quant", &shortage(2), Duration::ZERO).contains("2 other task(s)"));
    }
}
