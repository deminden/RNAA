//! Taking runs from the queue.
use super::*;
use crate::queue::{disk, live::Live, order};

/// Why no file arrives.
#[derive(Clone, Copy)]
pub(super) enum Shortage {
    None,
    /// The claimed runs are here and wait for processors or memory.
    Counting,
    Disk,
    NoRuns,
    /// The project on the local disk is to be made anew.
    NewProject,
    /// This worker takes no more runs, as its time is over or it was asked to end.
    Ending,
}

impl Shortage {
    pub fn reason(self) -> Option<&'static str> {
        match self {
            Self::None => None,
            Self::Counting => Some("counting"),
            Self::Disk => Some("disk"),
            Self::NoRuns => Some("no_runs_left"),
            Self::NewProject => Some("new_project"),
            Self::Ending => Some("ending"),
        }
    }
}

/// Whether more runs can come.
#[derive(PartialEq)]
pub(super) enum Supply {
    Open,
    /// Some runs are to be tried again soon.
    Later,
    Ended,
}

/// What a look at the queue gave.
struct Choice {
    taken: Vec<String>,
    supply: Supply,
    /// Why nothing was taken, if so.
    shortage: Shortage,
    /// Runs that this disk can never hold.
    too_large: usize,
}

impl Default for Choice {
    fn default() -> Self {
        Self {
            taken: Vec::new(),
            supply: Supply::Ended,
            shortage: Shortage::NoRuns,
            too_large: 0,
        }
    }
}

impl Work<'_> {
    /// Whether this worker begins nothing new.
    pub(super) fn ends(&self) -> bool {
        self.draining
            || self.queue.stop_file().exists()
            || self.plan.until.is_some_and(|until| Instant::now() >= until)
            || termination_requested()
    }

    pub(super) fn living(&self, now: SystemTime) -> Result<BTreeMap<String, Life>> {
        let workers = self.queue.workers(now)?.into_iter();
        Ok(workers.map(|(worker, life)| (worker.id, life)).collect())
    }

    /// Disk that the files of the runs in work can still need.
    pub(super) fn needed_mb(&self, used: &HashMap<String, u64>) -> u64 {
        let runs = self.owned.iter().map(|(run, owned)| {
            let used = used.get(run).copied().unwrap_or_default() / (1024 * 1024);
            self.project.disk_mb(&owned.unit).saturating_sub(used)
        });
        runs.sum()
    }

    /// The runs that still arrive and those that are ready, and whether any is here.
    fn held(&self, states: &HashMap<String, RunState>) -> ([Load; 2], bool) {
        let mut loads = [Load::default(); 2];
        let mut busy = false;
        for (run, owned) in &self.owned {
            let mut live = Live::default();
            live.add(states.get(run).copied());
            busy |= live.ready + live.counting > 0;
            if live.ready > 0 {
                loads[1].add(owned.unit.bytes);
            } else if live.not_begun + live.downloading > 0 {
                loads[0].add(owned.unit.bytes);
            }
        }
        (loads, busy)
    }

    /// Take runs while downloads would soon run out, the disk has room, and the work that
    /// is here does not last for long.
    pub(super) fn feed(&mut self) -> Result<Supply> {
        if self.ends() {
            let arriving = self.held(&self.states()).0[0].runs;
            self.note_idle(match arriving {
                0 => Shortage::Ending,
                _ => Shortage::None,
            });
            return Ok(Supply::Ended);
        }
        if self.project.runs >= RUNS_PER_PROJECT {
            if !self.owned.is_empty() {
                self.note_idle(Shortage::NewProject);
                return Ok(Supply::Open);
            }
            self.stop();
            self.project = Project::create(self.queue, &self.plan, &self.project.log)?;
        }
        let states = self.states();
        let (ahead, busy) = self.held(&states);
        self.pace.look(busy, Instant::now());
        let arriving = ahead[0].runs;
        let files = self.project.files_at_once();
        let most = match self.sick {
            0 => files + 2 + self.plan.limits.cpu_threads as usize / 4,
            _ => 1,
        };
        let wanted = match self.pace.is_enough(ahead[1], ahead[0]) {
            true => 0,
            false => (files + 1)
                .saturating_sub(arriving)
                .min(most.saturating_sub(self.owned.len())),
        };
        if wanted == 0 {
            self.note_idle(match arriving {
                0 => Shortage::Counting,
                _ => Shortage::None,
            });
            return Ok(Supply::Open);
        }
        let _alone = disk::lock(&self.plan.local);
        let Choice {
            taken,
            mut supply,
            shortage,
            too_large,
        } = self.choose(wanted)?;
        disk::tell(&self.plan.local, self.needed_mb(&self.project.used_bytes()))?;
        self.short_of_disk = matches!(shortage, Shortage::Disk);
        if self.short_of_disk && self.owned.is_empty() {
            // Other programs have the disk now. It is not worth waiting for ever.
            supply = Supply::Later;
        }
        self.note_idle(match arriving + taken.len() {
            0 => shortage,
            _ => Shortage::None,
        });
        if too_large > 0 && supply == Supply::Ended && self.owned.is_empty() {
            self.problem = Some(format!(
                "{} has {} GB for this worker, too little for the {too_large} run(s) that are left",
                self.plan.local.display(),
                self.plan.limits.disk_mb / 1024,
            ));
        }
        if !taken.is_empty() {
            let runs = self.running();
            self.pulse.change(|worker| worker.runs = runs);
            self.project.runs += taken.len();
            self.project.incoming.extend(taken);
            self.project.exchange(self.queue)?;
        }
        Ok(supply)
    }

    /// Claim up to so many runs that this disk has room for.
    fn choose(&mut self, wanted: usize) -> Result<Choice> {
        let now = self.queue.now()?;
        let living = self.living(now)?;
        let snapshot = self.queue.snapshot()?;
        let in_work = self
            .owned
            .values()
            .map(|owned| self.project.disk_mb(&owned.unit))
            .sum();
        let needed_later = self.needed_mb(&self.project.used_bytes());
        let common = disk::room_mb(&self.plan.local, self.plan.keep_free_mb, needed_later)?;
        let mut room = self.plan.limits.disk_mb.saturating_sub(in_work).min(common);
        let mut choice = Choice::default();
        let mut units = self.queue.units()?;
        if let Some(within) = Options::read(self.queue)?.complete_groups {
            order::complete_groups(&mut units, within, |unit| snapshot.of(&unit.run).last > 0);
        }
        for unit in units {
            if choice.taken.len() == wanted {
                break;
            }
            let attempts = snapshot.of(&unit.run);
            let state = self
                .queue
                .state(&unit.run, &attempts, &living, self.most_attempts);
            if self.owned.contains_key(&unit.run) {
                choice.supply = Supply::Open;
                continue;
            }
            if self.given_back.get(&unit.run).is_some_and(|n| *n >= AGAIN) {
                continue;
            }
            if !self.queue.is_free(
                &unit.run,
                &attempts,
                &state,
                (self.plan.limits, self.most_attempts),
                now,
            ) {
                let soon = matches!(
                    state,
                    State::Failed(_) | State::Uncertain | State::Abandoned
                );
                if soon && choice.supply == Supply::Ended {
                    choice.supply = Supply::Later;
                }
                continue;
            }
            // It needs more than this disk can ever hold.
            if self.project.disk_mb(&unit) / 3 * 2 > self.plan.limits.disk_mb {
                choice.too_large += 1;
                continue;
            }
            choice.supply = Supply::Open;
            let needed = self.project.disk_mb(&unit);
            // The need is an estimate from above, so that a run that is a little larger than
            // the whole allowance can still work alone.
            let alone = self.owned.is_empty()
                && choice.taken.is_empty()
                && needed > self.plan.limits.disk_mb
                && needed / 3 * 2 <= room;
            if needed > room && !alone {
                choice.shortage = Shortage::Disk;
                continue;
            }
            if let Some(attempt) = self.claim(&unit, &attempts)? {
                room = room.saturating_sub(needed);
                choice.taken.push(unit.run.clone());
                self.owned.insert(
                    unit.run.clone(),
                    Owned {
                        unit,
                        attempt,
                        claimed: Instant::now(),
                        claimed_at: now_rfc3339(),
                        failed_since: None,
                        unpublished_since: None,
                    },
                );
            }
        }
        Ok(choice)
    }

    /// Add the time since the last look, if nothing arrived then for this reason.
    pub(super) fn note_idle(&mut self, shortage: Shortage) {
        let now = Instant::now();
        let (before, since) = std::mem::replace(&mut self.shortage, (shortage, now));
        if let Some(reason) = before.reason() {
            let seconds = now.duration_since(since).as_secs_f64();
            self.effort.waited(reason, seconds);
        }
    }

    pub(super) fn claim(&self, unit: &Unit, attempts: &Attempts) -> Result<Option<u32>> {
        self.queue.claim(&unit.run, attempts, &self.id)
    }
}
