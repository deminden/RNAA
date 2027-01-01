//! One worker of a queue: a project on the local disk that gets runs to count as
//! long as there are any, and hands their results to the shared storage.
use super::{
    effort::Effort,
    files::{Attempts, Description, Life, Outcome, Queue, Record, State, Unit, VERSION, Worker},
    options::Options,
    plan::Plan,
    processors::Meter,
    project::{Counting, Ended, Project},
    pulse::Pulse,
};
use crate::{
    cli::QueueWorkArgs,
    export,
    failures::FailedRun,
    ingest::{fragments, usage},
    quality,
    run_state::is_ingest_failure,
};
use anyhow::{Context, Result, bail};
mod ahead;
mod draws;
mod feed;
mod look;
mod results;
mod stall;
mod turn;
use ahead::{Load, Pace};
use draws::Drawer;
use feed::{Shortage, Supply};
use results::{Cause, one_line};
use rnaa_storage::{
    Fence, RunState,
    error::find,
    generations::StoreBusy,
    resources::available_disk_bytes,
    signals::{drain_requested, termination_requested},
    util::now_rfc3339,
};
use stall::Watch;
use std::{
    collections::{BTreeMap, HashMap},
    fs,
    path::PathBuf,
    process::Command,
    time::{Duration, Instant, SystemTime},
};

pub(super) const TICK: Duration = Duration::from_secs(3);
/// How long a run must have failed before it counts, as RNAA can still find another
/// layout or source for it.
const SETTLED: Duration = Duration::from_secs(9);
/// Runs of one project on the local disk. Then it is made anew to free the space.
const RUNS_PER_PROJECT: usize = 150;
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

/// Sleep, but not past a request to end.
pub(super) fn sleep(time: Duration) {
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
    watch: Watch,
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
    processors: Meter,
    shortage: (Shortage, Instant),
    pace: Pace,
    draining: bool,
    /// Runs are left, but the disk has no room for them.
    short_of_disk: bool,
    /// If the queue wants bootstrap samples.
    drawer: Option<Drawer>,
    /// Runs that were given back, but may still arrive.
    unwanted: Vec<String>,
}

impl Work<'_> {
    /// Keep one counting command at work while there is something to count.
    fn count(&mut self) -> Result<()> {
        if let Some(child) = &mut self.child {
            let Some(ended) = child.ended()? else {
                return self.end_if_stalled();
            };
            self.child = None;
            self.note_effort(&ended);
            self.collect()?;
            if !self.owned.is_empty() && !ended.goes_on {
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
            self.child = Some(self.project.start(&self.watch.through_files())?);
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
        self.drain()?;
        let mut supply = self.feed()?;
        if !termination_requested() {
            self.count()?;
            if self.draw() && supply == Supply::Ended {
                supply = Supply::Open;
            }
        }
        self.tell();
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

impl Drop for Work<'_> {
    /// Give back what is not finished, and leave nothing on the node.
    fn drop(&mut self) {
        self.stop_drawing();
        self.stop();
        for run in self.running() {
            let cause = Cause::of("the worker ended first");
            if let Err(error) = self.finish(&run, Outcome::Returned, cause) {
                tracing::warn!(%error, run, "a run could not be given back; another worker takes it after a while");
            }
        }
        let _ = fs::remove_dir_all(&self.plan.local);
    }
}

/// Work on one queue after the other. A queue without work costs no more than a look.
pub(super) fn run(directories: &[PathBuf], args: &QueueWorkArgs) -> Result<()> {
    rnaa_storage::signals::note_termination();
    let began = Instant::now();
    let queues = directories
        .iter()
        .map(|directory| Queue::open(directory))
        .collect::<Result<Vec<_>>>()?;
    let mut effort = Effort::default();
    for (queue, description) in &queues {
        if termination_requested() || drain_requested() {
            break;
        }
        if queues.len() > 1 {
            if !queue.has_work(description.max_attempts)? {
                println!("nothing_left\t{}", queue.root.display());
                continue;
            }
            println!("queue\t{}", queue.root.display());
        }
        let result = work_on(queue, description, args, began, &mut effort);
        usage::keep_record(effort.report(true));
        result?;
    }
    Ok(())
}

fn work_on(
    queue: &Queue,
    description: &Description,
    args: &QueueWorkArgs,
    began: Instant,
    all: &mut Effort,
) -> Result<()> {
    let (id, node, job) = identity();
    let plan = Plan::new(args, &id, began)?;
    let limits = plan.limits;
    println!(
        "worker\t{id}\t{} threads, {} GB of memory, {} GB on {}",
        limits.cpu_threads,
        limits.memory_mb / 1024,
        limits.disk_mb / 1024,
        plan.local.display()
    );
    let pulse = Pulse::start(
        queue,
        Worker {
            id: id.clone(),
            node,
            job,
            started_at: now_rfc3339(),
            limits,
            rnaa_version: env!("CARGO_PKG_VERSION").into(),
            can_drain: true,
            ..Worker::default()
        },
    )?;
    let log = queue.directory("logs").join(format!("{id}.log"));
    let project = Project::create(queue, &plan, &log)
        .inspect_err(|_| drop(fs::remove_dir_all(&plan.local)))?;
    let drawer = Options::read(queue)?
        .draws
        .map(|wanted| Drawer::new(wanted, args.max_undrawn));
    if drawer.is_none() && args.max_undrawn.is_some() {
        eprintln!(
            "note: --max-undrawn does nothing here, as {}",
            super::draws::NOT_WANTED
        );
    }
    let mut work = Work {
        pace: Pace::new(limits.cpu_threads),
        queue,
        most_attempts: description.max_attempts,
        plan,
        pulse,
        id,
        project,
        child: None,
        watch: Watch::default(),
        owned: HashMap::new(),
        fruitless: 0,
        sick: 0,
        given_back: HashMap::new(),
        problem: None,
        effort: Effort::default(),
        processors: Meter::default(),
        shortage: (Shortage::None, Instant::now()),
        draining: false,
        short_of_disk: false,
        drawer,
        unwanted: Vec::new(),
    };
    let result = work.work();
    work.stop();
    if let Err(error) = &result {
        let problem = one_line(&format!("{error:#}"));
        work.pulse.change(|worker| worker.problem = Some(problem));
    }
    all.join(&work.effort);
    let counts = work.pulse.worker.lock().expect("worker state").clone();
    drop(work);
    println!(
        "worker_done\t{}\nworker_failed\t{}",
        counts.done, counts.failed
    );
    for (name, outcome) in [
        ("excluded", Outcome::ExcludedByQuality),
        ("stalled", Outcome::Stalled),
    ] {
        if let Some(runs) = counts.attempts.get(outcome.as_str()) {
            println!("worker_{name}\t{runs}");
        }
    }
    result.context("this worker stopped; its runs were given back to the queue")
}

/// The identifier of this process among the workers, its node and its batch job.
pub(super) fn identity() -> (String, String, Option<String>) {
    let node = node_name();
    let job = ["SLURM_JOB_ID", "PBS_JOBID", "JOB_ID"]
        .into_iter()
        .find_map(|name| std::env::var(name).ok());
    let id = rnaa_runtime::sanitize_basename(&format!(
        "{node}-{}-{}",
        job.as_deref().unwrap_or("local"),
        std::process::id()
    ));
    (id, node, job)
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
