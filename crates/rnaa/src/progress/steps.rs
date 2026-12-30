//! Progress of a step before or between the runs, on screen and for `rnaa status`.
use rnaa_storage::activity;
use std::time::{Duration, Instant};

pub(crate) struct Steps {
    name: &'static str,
    total: u64,
    done: u64,
    told: Instant,
    every: Duration,
}

impl Steps {
    pub(crate) fn new(name: &'static str, total: u64) -> Self {
        activity::set(name, Some((0, total)));
        let watched = std::io::IsTerminal::is_terminal(&std::io::stdout());
        Self {
            name,
            total,
            done: 0,
            told: Instant::now(),
            every: Duration::from_secs(if watched { 2 } else { 15 }),
        }
    }

    pub(crate) fn advance(&mut self) {
        self.done += 1;
        activity::set(self.name, Some((self.done, self.total)));
        // A quick step is not worth a line.
        if self.told.elapsed() >= self.every {
            self.told = Instant::now();
            println!("Stage\t{} | {}/{}", self.name, self.done, self.total);
        }
    }
}
