//! One worker of a queue: a project on the local disk that gets runs to count as
//! long as there are any, and hands their results to the shared storage.
use super::{
    effort::Effort,
    files::{Attempts, Outcome, Queue, Record, State, Unit, VERSION, Worker},
    plan::Plan,
    project::{Counting, Ended, Project},
};
use crate::{
    cli::QueueWorkArgs, export, failures::FailedRun, ingest::usage, run_state::is_ingest_failure,
};
use anyhow::{Context, Result, bail};
use rnaa_storage::{
    Fence, RunState, error::find, generations::StoreBusy, resources::available_disk_bytes,
    signals::termination_requested, util::now_rfc3339,
};
use std::{
    collections::{BTreeMap, HashMap},
    fs,
    path::{Path, PathBuf},
    process::Command,
    sync::{Arc, Mutex, atomic::AtomicBool, atomic::Ordering},
    time::{Duration, Instant},
};

const TICK: Duration = Duration::from_secs(3);
const HEARTBEAT: Duration = Duration::from_secs(30);
/// How long a run must have failed before it counts, as RNAA can still find another
/// layout or source for it.
const SETTLED: Duration = Duration::from_secs(9);
/// Runs of one project on the local disk. Then it is made anew to free the space.
const RUNS_PER_PROJECT: usize = 40;
/// Ends of the counting command without any result before its runs are given back.
const FRUITLESS: u32 = 3;
/// Times in a row that runs were given back like this before the worker stops.
const SICK: u32 = 3;
/// How often one worker takes the same run again after that.
const AGAIN: u32 = 2;
/// How long the last command may take to clean up.
const LAST_WORDS: Duration = Duration::from_secs(120);
/// Longest wait for a run that is to be tried again, or whose worker may be gone.
const PATIENCE: Duration = Duration::from_secs(20 * 60);
/// How long errors may last before a worker gives up.
const TOLERANCE: Duration = Duration::from_secs(600);

/// A run that this worker owns.
struct Owned {
    unit: Unit,
    attempt: u32,
    claimed: Instant,
    claimed_at: String,
    failed_since: Option<Instant>,
    unpublished_since: Option<Instant>,
}

/// Writes the worker's file regularly, whatever else it does.
struct Pulse {
    worker: Arc<Mutex<Worker>>,
    stop: Arc<AtomicBool>,
    thread: Option<std::thread::JoinHandle<()>>,
    queue: PathBuf,
}

impl Pulse {
    fn start(queue: &Queue, worker: Worker) -> Result<Self> {
        queue.heartbeat(&worker)?;
        let worker = Arc::new(Mutex::new(worker));
        let stop = Arc::new(AtomicBool::new(false));
        let (state, ended, root) = (Arc::clone(&worker), Arc::clone(&stop), queue.root.clone());
        let thread = std::thread::Builder::new()
            .name("rnaa-heartbeat".into())
            .spawn(move || {
                let queue = Queue { root };
                let mut last = Instant::now();
                while !ended.load(Ordering::Relaxed) {
                    std::thread::sleep(Duration::from_millis(200));
                    if last.elapsed() >= HEARTBEAT {
                        let now = state.lock().expect("worker state").clone();
                        if let Err(error) = queue.heartbeat(&now) {
                            tracing::warn!(%error, "the shared storage did not take a sign of life");
                        }
                        last = Instant::now();
                    }
                }
            })?;
        Ok(Self {
            worker,
            stop,
            thread: Some(thread),
            queue: queue.root.clone(),
        })
    }

    fn change(&self, change: impl FnOnce(&mut Worker)) {
        change(&mut self.worker.lock().expect("worker state"));
    }
}

impl Drop for Pulse {
    fn drop(&mut self) {
        self.stop.store(true, Ordering::Relaxed);
        if let Some(thread) = self.thread.take() {
            let _ = thread.join();
        }
        self.change(|worker| {
            worker.finished = true;
            worker.runs.clear();
        });
        let last = self.worker.lock().expect("worker state").clone();
        let queue = Queue {
            root: self.queue.clone(),
        };
        if let Err(error) = queue.heartbeat(&last) {
            tracing::warn!(%error, "the end of this worker could not be written");
        }
    }
}

/// Sleep, but not past a request to end.
fn sleep(time: Duration) {
    let until = Instant::now() + time;
    while !termination_requested() && Instant::now() < until {
        std::thread::sleep(Duration::from_millis(200).min(until - Instant::now()));
    }
}

struct Work<'a> {
    queue: &'a Queue,
    most_attempts: u32,
    plan: Plan,
    pulse: Pulse,
    id: String,
    project: Project,
    child: Option<Counting>,
    owned: HashMap<String, Owned>,
    /// Ends of the counting command since its last result.
    fruitless: u32,
    /// How often this worker gave runs back since its last result. Then it counts them
    /// one at a time, to find out whether one of them is the reason.
    sick: u32,
    given_back: HashMap<String, u32>,
    /// Why no run can be counted here.
    problem: Option<String>,
    effort: Effort,
}

/// Whether more runs can come.
#[derive(PartialEq)]
enum Supply {
    Open,
    /// Some runs are to be tried again soon.
    Later,
    Ended,
}

impl Work<'_> {
    fn finish(&mut self, run: &str, outcome: Outcome, cause: Cause) -> Result<()> {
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
                Outcome::Returned | Outcome::WorkerFailed => {}
                _ => worker.failed += 1,
            }
        });
        Ok(())
    }

    fn running(&self) -> Vec<String> {
        let mut runs: Vec<_> = self.owned.keys().cloned().collect();
        runs.sort();
        runs
    }

    /// Hand over what is counted, and record what failed.
    fn collect(&mut self) -> Result<()> {
        let fence = Fence::never();
        let counting = self.child.is_some();
        for run in self.project.db.list_active_runs_for_progress()? {
            let accession = run.run_accession.clone();
            let Some(owned) = self.owned.get_mut(&accession) else {
                continue;
            };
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
                    let outcome = failure.class.into();
                    self.finish(&accession, outcome, cause)?;
                    // It is the run that failed, and not the command.
                    self.fruitless = 0;
                    self.project.failed.push(accession);
                }
            }
        }
        Ok(())
    }

    /// Take runs while downloads would soon run out, and the disk has room.
    fn feed(&mut self) -> Result<Supply> {
        if self.queue.stop_file().exists()
            || self.plan.until.is_some_and(|until| Instant::now() >= until)
            || termination_requested()
        {
            return Ok(Supply::Ended);
        }
        if self.project.runs >= RUNS_PER_PROJECT {
            if !self.owned.is_empty() {
                return Ok(Supply::Open);
            }
            self.stop();
            self.project = Project::create(self.queue, &self.plan, &self.project.log)?;
        }
        let states: HashMap<_, _> = self
            .project
            .db
            .list_active_runs_for_progress()
            .unwrap_or_default()
            .into_iter()
            .map(|run| (run.run_accession, run.state))
            .collect();
        let arriving = self
            .owned
            .keys()
            .filter(|run| {
                matches!(
                    states.get(*run),
                    None | Some(RunState::Resolved | RunState::Downloading)
                )
            })
            .count();
        let files = self.project.config.download.concurrency;
        let most = match self.sick {
            0 => files + 2 + self.plan.limits.cpu_threads as usize / 4,
            _ => 1,
        };
        let wanted = (files + 1)
            .saturating_sub(arriving)
            .min(most.saturating_sub(self.owned.len()));
        if wanted == 0 {
            return Ok(Supply::Open);
        }
        let now = self.queue.now()?;
        let living: BTreeMap<_, _> = self
            .queue
            .workers(now)?
            .into_iter()
            .map(|(worker, life)| (worker.id, life))
            .collect();
        let snapshot = self.queue.snapshot()?;
        let in_work = self
            .owned
            .values()
            .map(|owned| self.project.disk_mb(&owned.unit))
            .sum();
        // The files of finished runs, or of other programs, can still be there.
        let free = available_disk_bytes(&self.plan.local)? / (1024 * 1024);
        let mut room = self.plan.limits.disk_mb.min(free).saturating_sub(in_work);
        let mut supply = Supply::Ended;
        let mut taken = Vec::new();
        let mut too_large = 0;
        for unit in self.queue.units()? {
            if taken.len() == wanted {
                break;
            }
            let attempts = snapshot.of(&unit.run);
            let state = self
                .queue
                .state(&unit.run, &attempts, &living, self.most_attempts);
            if self.owned.contains_key(&unit.run) {
                supply = Supply::Open;
                continue;
            }
            if self.given_back.get(&unit.run).is_some_and(|n| *n >= AGAIN) {
                continue;
            }
            if !self
                .queue
                .is_free(&unit.run, &attempts, &state, self.plan.limits, now)
            {
                let soon = matches!(
                    state,
                    State::Failed(_) | State::Uncertain | State::Abandoned
                );
                if soon && supply == Supply::Ended {
                    supply = Supply::Later;
                }
                continue;
            }
            // Its download alone is more than this disk can ever hold.
            if unit.bytes / (1024 * 1024) >= self.plan.limits.disk_mb {
                too_large += 1;
                continue;
            }
            supply = Supply::Open;
            let needed = self.project.disk_mb(&unit);
            // A run that is larger than the whole allowance can still work alone.
            if needed > room && !(self.owned.is_empty() && taken.is_empty()) {
                continue;
            }
            if let Some(attempt) = self.claim(&unit, &attempts)? {
                room = room.saturating_sub(needed);
                taken.push(unit.run.clone());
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

    fn claim(&self, unit: &Unit, attempts: &Attempts) -> Result<Option<u32>> {
        self.queue.claim(&unit.run, attempts, &self.id)
    }

    /// Keep one counting command at work while there is something to count.
    fn count(&mut self) -> Result<()> {
        if let Some(child) = &mut self.child {
            let Some(ended) = child.ended()? else {
                return Ok(());
            };
            self.child = None;
            self.note_effort(&ended);
            self.collect()?;
            if !self.owned.is_empty() {
                self.fruitless += 1;
                if ended.is_hopeless() || self.fruitless >= FRUITLESS {
                    return self.give_back(&ended);
                }
            }
        }
        if self.owned.is_empty() {
            return Ok(());
        }
        // Runs that failed are recorded first; the others go on.
        if self
            .owned
            .values()
            .all(|owned| owned.failed_since.is_none())
        {
            self.project.exchange(self.queue)?;
            self.child = Some(self.project.start()?);
        }
        Ok(())
    }

    /// The command ends without a result, and nothing says that a run is the reason.
    fn give_back(&mut self, ended: &Ended) -> Result<()> {
        self.fruitless = 0;
        self.sick += 1;
        let cause = Cause {
            reason: Some(format!(
                "{}; see {}",
                ended.reason,
                self.project.log.display()
            )),
            ..Cause::default()
        };
        for run in self.running() {
            self.finish(&run, Outcome::WorkerFailed, cause.clone())?;
            *self.given_back.entry(run).or_default() += 1;
        }
        if ended.is_hopeless() || self.sick >= SICK {
            self.problem = Some(ended.reason.clone());
        } else {
            // What is left in the project may be the reason.
            self.project = Project::create(self.queue, &self.plan, &self.project.log)?;
        }
        Ok(())
    }

    fn note_effort(&mut self, ended: &Ended) {
        if let Some(used) = &ended.used {
            self.effort.add(used);
            let report = self.effort.report(false);
            self.pulse.change(|worker| worker.utilisation = report);
        }
    }

    fn stop(&mut self) {
        if let Some(ended) = self.child.take().and_then(Counting::stop) {
            self.note_effort(&ended);
        }
    }

    /// Let the last command clean up and write what it used.
    fn wait_for_child(&mut self) -> Result<()> {
        let since = Instant::now();
        while let Some(child) = &mut self.child
            && since.elapsed() < LAST_WORDS
            && !termination_requested()
        {
            if let Some(ended) = child.ended()? {
                self.child = None;
                self.note_effort(&ended);
            } else {
                sleep(Duration::from_millis(200));
            }
        }
        Ok(())
    }

    /// One look at everything.
    fn step(&mut self) -> Result<Supply> {
        // Nothing can be read from the project between the two halves of an exchange.
        if self.project.is_incomplete() {
            self.project.exchange(self.queue)?;
        }
        self.collect()?;
        let supply = self.feed()?;
        if !termination_requested() {
            self.count()?;
        }
        Ok(supply)
    }

    fn work(&mut self) -> Result<()> {
        let mut waiting = None;
        let mut failing: Option<Instant> = None;
        let mut told = String::new();
        loop {
            let supply = match self.step() {
                Ok(supply) => {
                    failing = None;
                    supply
                }
                // Another command may just clean up, or the shared storage hang.
                Err(error) => {
                    let since = *failing.get_or_insert_with(Instant::now);
                    if since.elapsed() > TOLERANCE {
                        return Err(error);
                    }
                    let error = format!("{error:#}");
                    if error != told {
                        eprintln!("trying again: {error}");
                        told = error;
                    }
                    sleep(3 * TICK);
                    Supply::Open
                }
            };
            if let Some(problem) = &self.problem {
                bail!(
                    "no run can be counted on this machine: {problem}. The runs stay in the queue and lost no attempt"
                );
            }
            if termination_requested() {
                break;
            }
            if self.owned.is_empty() {
                match supply {
                    Supply::Open => {}
                    Supply::Ended => break,
                    Supply::Later => {
                        let since = *waiting.get_or_insert_with(Instant::now);
                        if since.elapsed() > PATIENCE {
                            break;
                        }
                    }
                }
            } else {
                waiting = None;
            }
            sleep(TICK);
        }
        self.wait_for_child()
    }
}

#[derive(Clone, Default)]
struct Cause {
    stage: Option<String>,
    reason: Option<String>,
    needs: Option<String>,
}

/// One line, without a cause that an error repeats.
fn one_line(text: &str) -> String {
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

impl Drop for Work<'_> {
    /// Give back what is not finished, and leave nothing on the node.
    fn drop(&mut self) {
        self.stop();
        for run in self.running() {
            let cause = Cause {
                reason: Some("the worker ended first".into()),
                ..Cause::default()
            };
            if let Err(error) = self.finish(&run, Outcome::Returned, cause) {
                tracing::warn!(%error, run, "a run could not be given back; another worker takes it after a while");
            }
        }
        let _ = fs::remove_dir_all(&self.plan.local);
    }
}

pub(super) fn run(directory: &Path, args: &QueueWorkArgs) -> Result<()> {
    let (queue, description) = Queue::open(directory)?;
    rnaa_storage::signals::note_termination();
    let node = node_name();
    let job = ["SLURM_JOB_ID", "PBS_JOBID", "JOB_ID"]
        .into_iter()
        .find_map(|name| std::env::var(name).ok());
    let id = rnaa_runtime::sanitize_basename(&format!(
        "{node}-{}-{}",
        job.as_deref().unwrap_or("local"),
        std::process::id()
    ));
    let plan = Plan::new(args, &id)?;
    let limits = plan.limits;
    println!(
        "worker\t{id}\t{} threads, {} GB of memory, {} GB on {}",
        limits.cpu_threads,
        limits.memory_mb / 1024,
        limits.disk_mb / 1024,
        plan.local.display()
    );
    let pulse = Pulse::start(
        &queue,
        Worker {
            id: id.clone(),
            node,
            job,
            started_at: now_rfc3339(),
            limits,
            rnaa_version: env!("CARGO_PKG_VERSION").into(),
            runs: Vec::new(),
            done: 0,
            failed: 0,
            finished: false,
            problem: None,
            attempts: BTreeMap::new(),
            utilisation: None,
        },
    )?;
    let log = queue.directory("logs").join(format!("{id}.log"));
    let project = Project::create(&queue, &plan, &log)
        .inspect_err(|_| drop(fs::remove_dir_all(&plan.local)))?;
    let mut work = Work {
        queue: &queue,
        most_attempts: description.max_attempts,
        plan,
        pulse,
        id,
        project,
        child: None,
        owned: HashMap::new(),
        fruitless: 0,
        sick: 0,
        given_back: HashMap::new(),
        problem: None,
        effort: Effort::default(),
    };
    let result = work.work();
    work.stop();
    if let Err(error) = &result {
        let problem = one_line(&format!("{error:#}"));
        work.pulse.change(|worker| worker.problem = Some(problem));
    }
    usage::keep_record(work.effort.report(true));
    let counts = work.pulse.worker.lock().expect("worker state").clone();
    drop(work);
    println!(
        "worker_done\t{}\nworker_failed\t{}",
        counts.done, counts.failed
    );
    result.context("this worker stopped; its runs were given back to the queue")
}

fn node_name() -> String {
    let output = Command::new("uname").arg("-n").output();
    let name = output
        .ok()
        .and_then(|output| String::from_utf8(output.stdout).ok());
    name.map(|name| name.trim().to_owned())
        .filter(|name| !name.is_empty())
        .unwrap_or_else(|| "node".into())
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
