//! One worker of a queue: a project on the local disk that gets runs to count as
//! long as there are any, and hands their results to the shared storage.
use super::files::{Attempts, Limits, Outcome, Queue, Record, State, Unit, VERSION, Worker};
use crate::{cli::QueueWorkArgs, export, failures::FailedRun, run_state::is_ingest_failure};
use anyhow::{Context, Result, bail};
use rnaa_storage::{
    Database, Fence, ProjectConfig, ProjectPaths, RunState,
    config::{CleanupMode, CleanupWhen, DownloadPreference},
    signals::termination_requested,
    util::now_rfc3339,
};
use std::{
    collections::{BTreeMap, HashMap},
    fs::{self, File},
    path::{Path, PathBuf},
    process::{Child, Command, Stdio},
    sync::{Arc, Mutex, atomic::AtomicBool, atomic::Ordering},
    time::{Duration, Instant, SystemTime, UNIX_EPOCH},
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
/// Longest wait for a run that is to be tried again, or whose worker may be gone.
const PATIENCE: Duration = Duration::from_secs(20 * 60);
/// How long errors may last before a worker gives up.
const TOLERANCE: Duration = Duration::from_secs(600);
/// No new run is started with less time than this left in a batch job.
const LEAST_LEFT: Duration = Duration::from_secs(20 * 60);

/// Settings of the worker, from its options and the batch system.
struct Plan {
    local: PathBuf,
    limits: Limits,
    connections: Option<usize>,
    /// When no more runs are started.
    until: Option<Instant>,
}

impl Plan {
    fn new(args: &QueueWorkArgs, id: &str) -> Result<Self> {
        let parent = args.local.clone().unwrap_or_else(std::env::temp_dir);
        fs::create_dir_all(&parent)?;
        if let Some(warning) = rnaa_storage::filesystem::network_warning(&parent) {
            bail!("{warning}. Give `--local` a directory on a disk of the node");
        }
        let cpu_threads = args
            .cpu_threads
            .unwrap_or_else(rnaa_runtime::usage::available_threads)
            .max(1) as u64;
        let memory_mb = match args.memory_gb {
            Some(memory) => memory.saturating_mul(1024),
            None => memory_share(cpu_threads)?,
        };
        let disk_mb = match args.disk_gb {
            Some(disk) => disk.saturating_mul(1024),
            None => rnaa_storage::resources::available_disk_bytes(&parent)? / 5 * 4 / (1024 * 1024),
        };
        let now = Instant::now();
        let hours = args
            .max_hours
            .map(|hours| Duration::from_secs_f64(hours.max(0.0) * 3600.0));
        let batch = batch_time_left().map(|left| left.saturating_sub(LEAST_LEFT));
        Ok(Self {
            local: parent.join(format!("rnaa-queue-{id}")),
            limits: Limits {
                cpu_threads,
                memory_mb,
                disk_mb,
            },
            connections: args.connections,
            until: hours.into_iter().chain(batch).min().map(|left| now + left),
        })
    }
}

/// Memory of the batch job, or this worker's share of the machine by its CPUs.
fn memory_share(cpu_threads: u64) -> Result<u64> {
    let number = |name: &str| {
        std::env::var(name)
            .ok()?
            .parse::<u64>()
            .ok()
            .filter(|n| *n > 0)
    };
    let given =
        number("SLURM_MEM_PER_NODE").or_else(|| Some(number("SLURM_MEM_PER_CPU")? * cpu_threads));
    if let Some(given) = given {
        return Ok(given / 10 * 9);
    }
    let limit = rnaa_storage::resources::ResourceConfig::default()
        .limits()?
        .memory_bytes
        / (1024 * 1024);
    let processors = fs::read_to_string("/proc/cpuinfo").map_or(0, |text| {
        text.lines()
            .filter(|line| line.starts_with("processor"))
            .count() as u64
    });
    let share = limit * cpu_threads.min(processors.max(1)) / processors.max(1);
    // A human index and one run need about this much.
    Ok(if processors == 0 {
        limit
    } else {
        share.max(limit.min(12 * 1024))
    })
}

/// Time until Slurm ends this job.
fn batch_time_left() -> Option<Duration> {
    let end: u64 = std::env::var("SLURM_JOB_END_TIME").ok()?.parse().ok()?;
    let now = SystemTime::now().duration_since(UNIX_EPOCH).ok()?;
    Some(Duration::from_secs(end).saturating_sub(now))
}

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

/// The project on the local disk, and the commands that work on it.
struct Project {
    root: PathBuf,
    log: PathBuf,
    db: Database,
    config: ProjectConfig,
    runs: usize,
    /// Runs that are not in the project yet.
    incoming: Vec<String>,
    /// Runs that failed and are still in the project.
    failed: Vec<String>,
    /// Whether the runs changed since the last resolution.
    unresolved: bool,
}

impl Project {
    fn command(root: &Path, log: &Path) -> Result<Command> {
        let output = File::options().create(true).append(true).open(log)?;
        let mut command = Command::new(std::env::current_exe()?);
        command
            .arg("--root")
            .arg(root)
            .stdin(Stdio::null())
            .stdout(output.try_clone()?)
            .stderr(output);
        Ok(command)
    }

    fn call(root: &Path, log: &Path, arguments: &[&str]) -> Result<Option<i32>> {
        let status = Self::command(root, log)?.args(arguments).status()?;
        Ok(status.code())
    }

    fn must(root: &Path, log: &Path, arguments: &[&str]) -> Result<()> {
        match Self::call(root, log, arguments)? {
            Some(0) => Ok(()),
            _ => bail!(
                "`rnaa {}` failed; see {}",
                arguments.join(" "),
                log.display()
            ),
        }
    }

    /// Settings of the queue, on this node's disk and within this worker's limits.
    fn create(queue: &Queue, plan: &Plan, log: &Path) -> Result<Self> {
        let root = plan.local.join("project");
        if root.exists() {
            fs::remove_dir_all(&root)?;
        }
        fs::create_dir_all(&plan.local)?;
        let mut config = ProjectConfig::load(&queue.directory("rnaa.toml"))?;
        config.resources.pool_root = plan.local.join("pool").display().to_string();
        config.resources.cpu_threads = plan.limits.cpu_threads;
        config.resources.memory_mb = plan.limits.memory_mb;
        config.quant.worker_budget = plan.limits.cpu_threads.try_into()?;
        config.quant.cleanup = CleanupMode::All;
        config.quant.cleanup_on = CleanupWhen::Success;
        config.quant.trash_days = 0;
        config.storage.shared_root = String::new();
        if let Some(connections) = plan.connections {
            crate::ingest::use_connections(&mut config, connections);
        }
        config.validate()?;
        let settings = plan.local.join("rnaa.toml");
        let _ = fs::remove_file(&settings);
        config.create_file(&settings)?;
        let text = |path: &Path| path.display().to_string();
        Self::must(&root, log, &["init", "--config", &text(&settings)])?;
        let reference = queue.directory("reference");
        Self::must(&root, log, &["refs", "import", &text(&reference)])?;
        let paths = ProjectPaths::new(&root);
        Ok(Self {
            db: Database::open(&root)?,
            config: ProjectConfig::load(&paths.config_path)?,
            root,
            log: log.into(),
            runs: 0,
            incoming: Vec::new(),
            failed: Vec::new(),
            unresolved: false,
        })
    }

    /// Add new runs, with what the project of the queue knew about them, and forget
    /// those that failed, or every counting command would try them again. After an
    /// error, the next call does what is left.
    fn exchange(&mut self, queue: &Queue) -> Result<()> {
        for (command, runs) in [("add", &mut self.incoming), ("remove", &mut self.failed)] {
            if !runs.is_empty() {
                let arguments: Vec<&str> = std::iter::once(command)
                    .chain(runs.iter().map(String::as_str))
                    .collect();
                self.unresolved = true;
                Self::must(&self.root, &self.log, &arguments)?;
                runs.clear();
            }
        }
        if !self.unresolved {
            return Ok(());
        }
        let inputs = self.db.list_inputs()?;
        let wanted = inputs.into_iter().map(|input| input.input_id).collect();
        let known = self.root.join("resolved.json");
        fs::write(&known, serde_json::to_vec(&queue.resolved(&wanted)?)?)?;
        let known = known.display().to_string();
        Self::must(&self.root, &self.log, &["resolve", "--known", &known])?;
        self.unresolved = false;
        Ok(())
    }

    fn start(&self) -> Result<Child> {
        let mut command = Self::command(&self.root, &self.log)?;
        Ok(command
            .args(["run", "--until", "quant", "--no-resolve"])
            .spawn()?)
    }

    /// Local disk that a run needs at most at one time, by the size of its download.
    fn disk_mb(&self, unit: &Unit) -> u64 {
        // Compressed text of bases is a sixth of the text; trimming needs no text.
        let factor = match (self.config.download.prefer, self.config.quant.preprocess) {
            (DownloadPreference::Sra, false) => 7,
            _ => 3,
        };
        unit.bytes.saturating_mul(factor) / (1024 * 1024)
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
    child: Option<Child>,
    owned: HashMap<String, Owned>,
    fruitless: u32,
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
            match outcome {
                Outcome::Done => worker.done += 1,
                Outcome::Returned => {}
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
                    }
                    Ok(false) => {}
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
            stop(&mut self.child);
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
        let most = files + 2 + self.plan.limits.cpu_threads as usize / 4;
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
        let mut room = self.plan.limits.disk_mb.saturating_sub(
            self.owned
                .values()
                .map(|owned| self.project.disk_mb(&owned.unit))
                .sum(),
        );
        let mut supply = Supply::Ended;
        let mut taken = Vec::new();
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
            if child.try_wait()?.is_none() {
                return Ok(());
            }
            self.child = None;
            self.collect()?;
            if !self.owned.is_empty() {
                self.fruitless += 1;
            }
        }
        if self.owned.is_empty() {
            return Ok(());
        }
        if self.fruitless >= FRUITLESS {
            self.fruitless = 0;
            let cause = Cause {
                stage: None,
                reason: Some(format!(
                    "`rnaa run` ended {FRUITLESS} times without a result for this run; see {}",
                    self.project.log.display()
                )),
                needs: None,
            };
            let runs = self.running();
            for run in &runs {
                self.finish(run, Outcome::Temporary, cause.clone())?;
            }
            self.project.failed.extend(runs);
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

    /// One look at everything.
    fn step(&mut self) -> Result<Supply> {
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
                    tracing::warn!("trying again: {error:#}");
                    sleep(3 * TICK);
                    Supply::Open
                }
            };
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
        Ok(())
    }
}

#[derive(Clone, Default)]
struct Cause {
    stage: Option<String>,
    reason: Option<String>,
    needs: Option<String>,
}

fn one_line(text: &str) -> String {
    text.split_whitespace().collect::<Vec<_>>().join(" ")
}

fn stop(child: &mut Option<Child>) {
    if let Some(mut child) = child.take() {
        let _ = child.kill();
        let _ = child.wait();
    }
}

impl Drop for Work<'_> {
    /// Give back what is not finished, and leave nothing on the node.
    fn drop(&mut self) {
        stop(&mut self.child);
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
    };
    let result = work.work();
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
