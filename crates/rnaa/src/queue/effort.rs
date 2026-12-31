//! How well a worker used its CPUs and its network, over all its counting commands.
use serde_json::{Value, json};
use std::collections::BTreeMap;

#[derive(Default)]
pub(super) struct Effort {
    commands: u32,
    seconds: f64,
    budget_threads: u64,
    thread_seconds: f64,
    idle_seconds: f64,
    /// Of bootstrap samples beside or between the counts.
    drawing_thread_seconds: f64,
    bytes: u64,
    quiet_seconds: f64,
    peak_memory: u64,
    steps: BTreeMap<String, f64>,
    /// Seconds in which no file arrived, by the reason.
    waited: BTreeMap<String, f64>,
    runs: serde_json::Map<String, Value>,
}

impl Effort {
    /// Add the `utilisation` that a command wrote with `--metrics-json`.
    pub fn add(&mut self, used: &Value) {
        let number = |value: &Value| value.as_f64().unwrap_or_default();
        let (processors, network) = (&used["processors"], &used["network"]);
        let seconds = number(&used["seconds"]);
        self.commands += 1;
        self.seconds += seconds;
        self.budget_threads = self
            .budget_threads
            .max(processors["budget_threads"].as_u64().unwrap_or_default());
        self.thread_seconds += number(&processors["mean_threads"]) * seconds;
        self.idle_seconds += number(&processors["idle_seconds"]);
        self.bytes += network["bytes"].as_u64().unwrap_or_default();
        self.quiet_seconds += number(&network["idle_seconds"]);
        self.peak_memory = self
            .peak_memory
            .max(used["peak_memory_bytes"].as_u64().unwrap_or_default());
        for (step, value) in used["steps"].as_object().into_iter().flatten() {
            *self.steps.entry(step.clone()).or_default() += number(value);
        }
        for (run, value) in used["runs"].as_object().into_iter().flatten() {
            self.runs.insert(run.clone(), value.clone());
        }
    }

    pub fn drew(&mut self, threads: usize, time: std::time::Duration) {
        self.drawing_thread_seconds += threads as f64 * time.as_secs_f64();
    }

    /// Nothing arrived for so long, and why.
    pub fn waited(&mut self, reason: &str, seconds: f64) {
        *self.waited.entry(reason.into()).or_default() += seconds;
    }

    /// Add what another worker of this command did.
    pub fn join(&mut self, other: &Self) {
        self.commands += other.commands;
        self.seconds += other.seconds;
        self.budget_threads = self.budget_threads.max(other.budget_threads);
        self.thread_seconds += other.thread_seconds;
        self.idle_seconds += other.idle_seconds;
        self.drawing_thread_seconds += other.drawing_thread_seconds;
        self.bytes += other.bytes;
        self.quiet_seconds += other.quiet_seconds;
        self.peak_memory = self.peak_memory.max(other.peak_memory);
        for (all, one) in [
            (&mut self.steps, &other.steps),
            (&mut self.waited, &other.waited),
        ] {
            for (name, seconds) in one {
                *all.entry(name.clone()).or_default() += seconds;
            }
        }
        self.runs.extend(other.runs.clone());
    }

    /// The same block as that of `run`, or nothing if no command came to its end.
    pub fn report(&self, with_runs: bool) -> Option<Value> {
        if self.commands == 0 {
            return None;
        }
        let share = |part: f64, all: f64| if all > 0.0 { part / all } else { 0.0 };
        let mut report = json!({
            "commands": self.commands,
            "seconds": self.seconds,
            "processors": {
                "budget_threads": self.budget_threads,
                "mean_threads": share(self.thread_seconds, self.seconds),
                "idle_seconds": self.idle_seconds,
                "drawing_thread_seconds": self.drawing_thread_seconds,
                "idle_share": share(self.idle_seconds, self.seconds),
            },
            "network": {
                "bytes": self.bytes,
                "megabytes_per_second":
                    share(self.bytes as f64 / 1e6, self.seconds - self.quiet_seconds),
                "idle_seconds": self.quiet_seconds,
                "idle_share": share(self.quiet_seconds, self.seconds),
                "waited_for": self.waited,
            },
            "peak_memory_bytes": self.peak_memory,
            "steps": self.steps,
        });
        if with_runs {
            report["runs"] = Value::Object(self.runs.clone());
        }
        Some(report)
    }
}

/// For what the network waited in all workers, in hours.
pub(super) fn waited_for<'a>(reports: impl Iterator<Item = &'a Value>) -> BTreeMap<String, f64> {
    let mut all = BTreeMap::<String, f64>::new();
    for report in reports {
        let reasons = report["network"]["waited_for"].as_object();
        for (reason, seconds) in reasons.into_iter().flatten() {
            *all.entry(reason.clone()).or_default() +=
                seconds.as_f64().unwrap_or_default() / 3600.0;
        }
    }
    all
}

/// CPU time of ended commands that no step and no drawing used: the part of it, and how
/// long it was.
pub(super) fn unused<'a>(reports: impl Iterator<Item = &'a Value>) -> Option<(f64, f64)> {
    let (mut free, mut all) = (0.0, 0.0);
    for report in reports {
        let number = |value: &Value| value.as_f64().unwrap_or_default();
        let seconds = number(&report["seconds"]);
        let budget = number(&report["processors"]["budget_threads"]);
        all += budget * seconds;
        let used = number(&report["processors"]["mean_threads"]) * seconds
            + number(&report["processors"]["drawing_thread_seconds"]);
        free += (budget * seconds - used).max(0.0);
    }
    (all > 0.0).then_some((free / all, free / 3600.0))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn commands_are_added_by_their_time() {
        let command = |seconds: f64, threads: f64, run: &str| {
            json!({
                "seconds": seconds,
                "processors": {
                    "budget_threads": 4, "mean_threads": threads, "idle_seconds": seconds / 2.0,
                },
                "network": {"bytes": 1_000_000, "idle_seconds": 0.0},
                "peak_memory_bytes": seconds as u64,
                "steps": {"mapping": 5.0},
                "runs": {run: {"mapping": 5.0}},
            })
        };
        let mut effort = Effort::default();
        assert!(effort.report(true).is_none());
        effort.add(&command(30.0, 4.0, "A"));
        effort.add(&command(10.0, 0.0, "B"));
        let report = effort.report(true).unwrap();
        assert_eq!(report["processors"]["mean_threads"], 3.0);
        assert_eq!(report["processors"]["idle_share"], 0.5);
        assert_eq!(report["network"]["megabytes_per_second"], 0.05);
        assert_eq!(report["peak_memory_bytes"], 30);
        assert_eq!(report["steps"]["mapping"], 10.0);
        assert_eq!(report["runs"].as_object().unwrap().len(), 2);
        assert_eq!(unused([report].iter()), Some((0.25, 40.0 / 3600.0)));
        assert_eq!(unused([].iter()), None);
        effort.drew(2, std::time::Duration::from_secs(10));
        let report = effort.report(true).unwrap();
        assert_eq!(unused([report].iter()), Some((0.125, 20.0 / 3600.0)));
    }
}
