//! Ends a counting command that only waits, so that one run cannot hold a worker for ever.
//!
//! The steps of a run end by themselves after 10 minutes without any read, and go on
//! through files. This is for all else, and waits longer.
use super::*;
use crate::queue::{live::counts_now, processors::command_seconds};
use std::collections::{BTreeMap, HashSet};

/// A command that uses less of one processor than this only waits.
const IDLE_SHARE: f64 = 0.05;
/// A look after a longer time does not count all of it, as the computer may have slept.
const LONGEST_LOOK: Duration = Duration::from_secs(60);

/// What the counting command did when it last did anything.
#[derive(Clone, Debug, Default, PartialEq)]
struct Sign {
    /// Runs in work and their steps.
    runs: BTreeMap<String, String>,
    arrived: u64,
}

#[derive(Default)]
pub(super) struct Watch {
    command: u32,
    sign: Sign,
    processor: f64,
    looked: Option<Instant>,
    quiet: Duration,
    /// Runs that were ended once.
    ended: HashSet<String>,
}

impl Watch {
    /// How long the command has only waited with these runs in work.
    fn look(&mut self, command: u32, sign: Sign, processor: f64, now: Instant) -> Duration {
        let passed = self
            .looked
            .map_or(Duration::ZERO, |last| now.saturating_duration_since(last));
        self.looked = Some(now);
        let quiet = self.quiet + passed.min(LONGEST_LOOK);
        let busy = processor - self.processor > IDLE_SHARE * quiet.as_secs_f64().max(1.0);
        if command != self.command || sign != self.sign || sign.runs.is_empty() || busy {
            (self.command, self.sign, self.processor) = (command, sign, processor);
            self.quiet = Duration::ZERO;
        } else {
            self.quiet = quiet;
        }
        self.quiet
    }

    pub fn quiet_seconds(&self) -> f64 {
        self.quiet.as_secs_f64()
    }

    pub fn through_files(&self) -> String {
        let mut runs: Vec<_> = self.ended.iter().map(String::as_str).collect();
        runs.sort_unstable();
        runs.join(" ")
    }
}

impl Work<'_> {
    pub(super) fn end_if_stalled(&mut self) -> Result<()> {
        let Some(command) = self.child.as_ref().map(Counting::id) else {
            return Ok(());
        };
        let Some(processor) = command_seconds(command) else {
            return Ok(());
        };
        let runs = self
            .states()
            .into_iter()
            .filter(|(run, state)| counts_now(*state) && self.owned.contains_key(run))
            .map(|(run, state)| (run, state.as_str().to_owned()))
            .collect();
        let speed = self.project.speed();
        let arrived = speed.map_or(0, |speed| speed.arrived.values().sum());
        let sign = Sign { runs, arrived };
        let quiet = self.watch.look(command, sign, processor, Instant::now());
        if quiet < self.plan.patience {
            return Ok(());
        }
        let runs: Vec<_> = self.watch.sign.runs.clone().into_iter().collect();
        self.stop();
        for (run, step) in runs {
            let minutes = quiet.as_secs() / 60;
            if self.watch.ended.insert(run.clone()) {
                println!(
                    "stalled\t{run}\tnothing happened for {minutes} min; trying again through files"
                );
                continue;
            }
            let cause = Cause {
                stage: Some(step.trim_end_matches("_RUNNING").to_ascii_lowercase()),
                reason: Some(format!(
                    "nothing happened for {minutes} minutes and no processor time was used, also when the reads went through files"
                )),
                needs: None,
            };
            self.finish(&run, Outcome::Stalled, cause)?;
            self.project.failed.push(run);
        }
        self.fruitless = 0;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_command_that_only_waits_is_noticed() {
        let mut watch = Watch::default();
        let mut now = Instant::now();
        let sign = |run: &str, arrived| Sign {
            runs: [(run.to_owned(), "QUANT_RUNNING".to_owned())].into(),
            arrived,
        };
        let mut look = |sign, processor, seconds| {
            now += Duration::from_secs(seconds);
            watch.look(7, sign, processor, now).as_secs()
        };
        assert_eq!(look(sign("A", 5), 100.0, 3), 0);
        // Its own looks cost a little.
        for minute in 1..=10 {
            assert_eq!(look(sign("A", 5), 100.0 + minute as f64, 60), minute * 60);
        }
        assert_eq!(look(sign("A", 5), 110.0, 3600), 660);
        // A file, another run, or a processor at work.
        assert_eq!(look(sign("A", 6), 110.0, 60), 0);
        assert_eq!(look(sign("A", 6), 110.0, 60), 60);
        assert_eq!(look(sign("B", 6), 110.0, 60), 0);
        assert_eq!(look(sign("B", 6), 140.0, 60), 0);
        // Nothing is in work, so that nothing can hang.
        assert_eq!(look(Sign::default(), 140.0, 60), 0);
        assert_eq!(look(Sign::default(), 140.0, 60), 0);
    }
}
