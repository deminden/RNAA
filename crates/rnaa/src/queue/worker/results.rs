//! What becomes of the runs of a worker: results to hand over, and records.
use super::*;
use rnaa_ingest::preprocess::GATE;

#[derive(Clone, Default)]
pub(super) struct Cause {
    pub stage: Option<String>,
    pub reason: Option<String>,
    pub needs: Option<String>,
}

impl Cause {
    pub fn of(reason: &str) -> Self {
        Self {
            reason: Some(reason.into()),
            ..Self::default()
        }
    }
}

/// One line, without a cause that an error repeats.
pub(super) fn one_line(text: &str) -> String {
    let mut text = text.split_whitespace().collect::<Vec<_>>().join(" ");
    let repeated = text
        .match_indices(": ")
        .map(|(at, _)| at)
        .find(|&at| text[..at].ends_with(&text[at + 2..]));
    if let Some(at) = repeated {
        text.truncate(at);
    }
    text
}

impl Work<'_> {
    pub(super) fn finish(&mut self, run: &str, outcome: Outcome, cause: Cause) -> Result<()> {
        let Some(owned) = self.owned.get(run) else {
            return Ok(());
        };
        let record = Record {
            schema_version: VERSION,
            run: run.into(),
            attempt: owned.attempt,
            outcome,
            stage: cause.stage,
            reason: cause.reason,
            needs: cause.needs,
            worker: self.id.clone(),
            limits: self.plan.limits,
            rnaa_version: env!("CARGO_PKG_VERSION").into(),
            claimed_at: owned.claimed_at.clone(),
            finished_at: now_rfc3339(),
            steps: usage::of_run(&self.project.db, run, &owned.claimed_at),
            seconds: (owned.claimed.elapsed().as_secs_f64() * 10.0).round() / 10.0,
            download_bytes: owned.unit.bytes,
        };
        self.queue.finish(&record)?;
        self.owned.remove(run);
        if outcome == Outcome::Done {
            self.pace.done(record.download_bytes);
        }
        if outcome == Outcome::Done
            && let Some(drawer) = &mut self.drawer
        {
            drawer.own.push(run.into());
            // One more lacks samples.
            if let Some(turn) = &mut drawer.turn {
                turn.looked = None;
            }
        }
        if outcome != Outcome::Returned {
            let reason = record.reason.as_deref().unwrap_or_default();
            println!(
                "{}\t{run}\t{:.0} s\t{reason}",
                outcome.as_str(),
                record.seconds
            );
        }
        let runs = self.running();
        self.pulse.change(|worker| {
            worker.runs = runs;
            *worker.attempts.entry(outcome.as_str().into()).or_default() += 1;
            match outcome {
                Outcome::Done => worker.done += 1,
                Outcome::Returned
                | Outcome::WorkerFailed
                | Outcome::ExcludedByQuality
                | Outcome::Stalled => {}
                _ => worker.failed += 1,
            }
        });
        Ok(())
    }

    pub(super) fn running(&self) -> Vec<String> {
        let mut runs: Vec<_> = self.owned.keys().cloned().collect();
        runs.sort();
        runs
    }

    /// Hand over what is counted, and record what failed.
    pub(super) fn collect(&mut self) -> Result<()> {
        let fence = Fence::never();
        let counting = self.child.is_some();
        let runs = self.project.db.list_active_runs_for_progress()?;
        let mut excluded = quality::exclusions(&self.project.db, &self.project.config, &runs)?;
        for run in runs {
            let accession = run.run_accession.clone();
            let Some(owned) = self.owned.get_mut(&accession) else {
                continue;
            };
            if let Some(reason) = excluded.remove(&accession) {
                // The job that decided it may still write.
                let since = *owned.failed_since.get_or_insert_with(Instant::now);
                if since.elapsed() >= SETTLED {
                    let cause = Cause {
                        stage: Some("preprocess".into()),
                        reason: Some(one_line(&reason)),
                        needs: Some(GATE.into()),
                    };
                    self.finish(&accession, Outcome::ExcludedByQuality, cause)?;
                    self.fruitless = 0;
                    self.project.failed.push(accession);
                }
                continue;
            }
            if !is_ingest_failure(run.state) {
                owned.failed_since = None;
            }
            if run.state == RunState::QuantDone {
                if !self.queue.still_owns(&accession, owned.attempt) {
                    // This worker was silent for long, and another has the run.
                    self.owned.remove(&accession);
                    continue;
                }
                let target = self.queue.directory("runs");
                // The run is still in use while its reads are deleted.
                match export::publish_run(&self.project.db, &run, &target, &fence) {
                    Ok(true) => {
                        if fragments::all(&self.project.db)?.contains_key(&accession) {
                            let run = accession.clone();
                            self.pulse
                                .change(|worker| worker.assumed_fragment_lengths.push(run));
                        }
                        self.finish(&accession, Outcome::Done, Cause::default())?;
                        self.fruitless = 0;
                        self.sick = 0;
                    }
                    Ok(false) => {}
                    // The command cleans up, which can take a while but ends.
                    Err(error) if counting && find::<StoreBusy>(&error).is_some() => {}
                    Err(error) => {
                        let since = *owned.unpublished_since.get_or_insert_with(Instant::now);
                        tracing::warn!(run = accession, "its results were not written: {error:#}");
                        if since.elapsed() > TOLERANCE {
                            let cause = Cause {
                                stage: Some("export".into()),
                                reason: Some(one_line(&format!("{error:#}"))),
                                needs: None,
                            };
                            self.finish(&accession, Outcome::Temporary, cause)?;
                            self.project.failed.push(accession);
                        }
                    }
                }
            } else if is_ingest_failure(run.state) {
                let since = *owned.failed_since.get_or_insert_with(Instant::now);
                if since.elapsed() >= SETTLED {
                    let found = FailedRun::read(&self.project.db, &run)?;
                    if found.interrupted {
                        // The command ended, not the run. The next one goes on with it.
                        owned.failed_since = None;
                        continue;
                    }
                    let failure = &found.failure;
                    let needs = failure.setting.clone().or_else(|| failure.resource.clone());
                    let layout = failure.layout.as_ref().map_or_else(String::new, |advice| {
                        let layout = advice
                            .suggested_layout
                            .map_or("none", |layout| layout.as_str());
                        format!("; suggested layout: {layout}")
                    });
                    let cause = Cause {
                        stage: Some(found.stage.clone()),
                        reason: Some(format!("{}{layout}", one_line(&found.cause))),
                        needs,
                    };
                    let outcome = if cause.needs.as_deref() == Some(GATE) {
                        // Refused before it was decoded.
                        Outcome::ExcludedByQuality
                    } else {
                        failure.class.into()
                    };
                    self.finish(&accession, outcome, cause)?;
                    // It is the run that failed, and not the command.
                    self.fruitless = 0;
                    self.project.failed.push(accession);
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_repeated_cause_is_told_once() {
        for (text, line) in [
            ("a:\n b", "a: b"),
            (
                "failed: no disk: 3 GB: no disk: 3 GB",
                "failed: no disk: 3 GB",
            ),
            ("x: y: z", "x: y: z"),
        ] {
            assert_eq!(super::one_line(text), line);
        }
    }
}
