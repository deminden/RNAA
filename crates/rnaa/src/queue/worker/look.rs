//! What a worker tells about its present state.
use super::*;
use crate::queue::live::Live;

impl Work<'_> {
    pub(super) fn states(&self) -> HashMap<String, RunState> {
        let runs = self.project.db.list_active_runs_for_progress();
        runs.unwrap_or_default()
            .into_iter()
            .map(|run| (run.run_accession, run.state))
            .collect()
    }

    pub(super) fn tell(&self) {
        let states = self.states();
        let mut live = Live {
            threads_used: self.project.threads_used(),
            free_disk_mb: available_disk_bytes(&self.plan.local).unwrap_or(0) / (1024 * 1024),
            waits_for: self.shortage.0.reason().map(str::to_owned),
            ..Live::default()
        };
        if let Some(now) = self.project.speed() {
            let speed = now.speed;
            live.connections = now.connections;
            live.receiving_seconds = speed.receiving_seconds;
            live.measured_seconds = speed.seconds;
            live.megabytes_per_second =
                speed.bytes_per_second * speed.seconds / speed.receiving_seconds.max(1.0) / 1e6;
        }
        for run in self.owned.keys() {
            live.add(states.get(run).copied());
        }
        self.pulse.change(|worker| worker.live = Some(live));
    }
}
