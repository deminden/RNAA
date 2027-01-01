//! What a worker tells about its present state, and how it ends when it is drained.
use super::*;
use crate::queue::{disk, drain, live::Live, processors};

impl Work<'_> {
    pub(super) fn states(&self) -> HashMap<String, RunState> {
        let runs = self.project.db.list_active_runs_for_progress();
        runs.unwrap_or_default()
            .into_iter()
            .map(|run| (run.run_accession, run.state))
            .collect()
    }

    fn measure(&mut self) {
        let now = Instant::now();
        if !self.processors.is_due(now) {
            return;
        }
        let drawing = self.drawer.iter().flat_map(Drawer::commands);
        let counting = self.child.as_ref().map(Counting::id);
        let commands: Vec<_> = counting.into_iter().chain(drawing).collect();
        if let Some(used) = processors::used_seconds(&commands) {
            self.processors.add(now, used);
        }
    }

    pub(super) fn tell(&mut self) {
        self.measure();
        let states = self.states();
        let used = self.project.used_bytes();
        if let Err(error) = disk::tell(&self.plan.local, self.needed_mb(&used)) {
            tracing::warn!("other workers of this node do not know what is needed: {error:#}");
        }
        let finished = used
            .iter()
            .filter(|(run, _)| !self.owned.contains_key(*run));
        let mut live = Live {
            finished_reads_mb: finished.map(|(_, bytes)| bytes).sum::<u64>() / (1024 * 1024),
            short_of_disk: self.short_of_disk,
            threads_used: self.project.threads_used(),
            free_disk_mb: available_disk_bytes(&self.plan.local).unwrap_or(0) / (1024 * 1024),
            waits_for: self.shortage.0.reason().map(str::to_owned),
            quiet_seconds: self.watch.quiet_seconds(),
            drawing: self
                .drawer
                .as_ref()
                .and_then(Drawer::run)
                .map(str::to_owned),
            ..Live::default()
        };
        if let Some((seconds, share)) = self.processors.idle(self.plan.limits.cpu_threads) {
            live.processor_seconds = seconds;
            live.unused_cpu_share = Some(share);
        }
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
        let draining = self.draining;
        self.pulse.change(|worker| {
            worker.live = Some(live);
            worker.draining = draining;
        });
    }

    /// Give back what is not begun, if this worker was asked to end. The rest is finished.
    pub(super) fn drain(&mut self) -> Result<()> {
        let Some(request) = drain::requested(self.queue, &self.id) else {
            return Ok(());
        };
        if !self.draining {
            self.draining = true;
            // It holds for the next queues of this command too.
            rnaa_storage::signals::request_drain();
            println!("draining\t{}", self.id);
        }
        let states = self.states();
        let arrived = self.project.speed().map(|speed| speed.arrived);
        let goes_back = |run: &String, owned: &Owned| match states.get(run) {
            None | Some(RunState::Resolved) => true,
            Some(RunState::Downloading) => {
                let bytes = arrived.as_ref().and_then(|arrived| arrived.get(run));
                let share = bytes.map_or(0.0, |&bytes| bytes as f64 / owned.unit.bytes as f64);
                share < request.now_if_under
            }
            Some(_) => false,
        };
        let back: Vec<_> = self
            .owned
            .iter()
            .filter(|(run, owned)| goes_back(run, owned))
            .map(|(run, _)| run.clone())
            .collect();
        for run in back {
            self.finish(&run, Outcome::Returned, Cause::of("the worker was drained"))?;
            self.project.incoming.retain(|other| *other != run);
            self.project.failed.push(run.clone());
            self.unwanted.push(run);
        }
        self.project.exchange(self.queue)?;
        // Nothing new begins for these runs now. What had begun is of no use.
        for run in std::mem::take(&mut self.unwanted) {
            if let Some(job) = self.project.db.latest_run_job(&run)?
                && job.state == "RUNNING"
            {
                let reason = "as the worker was drained";
                self.project
                    .db
                    .cancel_job_because(&job.attempt_id, reason)?;
            }
        }
        Ok(())
    }
}
