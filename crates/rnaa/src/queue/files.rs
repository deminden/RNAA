//! The files of a queue on storage that all workers share.
//!
//! Workers use no locks and no database there, which network filesystems do not
//! support reliably. A worker owns an attempt if it created the file of its claim,
//! which only one can. Every later file appears complete, by renaming it.
//!
//! - `runs.tsv`, `resolved.tsv`: the runs, and what the project knows about them
//! - `claims/RUN.N`: attempt N of a run was taken
//! - `records/RUN.N.OUTCOME.json`: how it ended
//! - `records/RUN.N.retry`: the run was put back by hand
//! - `runs/RUN/`: the results of a run
//! - `workers/ID.json`: written again and again while a worker lives
use super::{draws::Shelf, live::Live, options::Options};
use crate::ingest::usage::RunSeconds;
use anyhow::{Context, Result, bail};
use rnaa_storage::{RunRecord, error::FailureClass};
use serde::{Deserialize, Serialize, de::DeserializeOwned};
use std::{
    collections::{BTreeMap, HashMap, HashSet},
    fs::{self, File, OpenOptions},
    io::{BufRead, BufReader, ErrorKind, Write},
    path::{Path, PathBuf},
    time::{Duration, SystemTime},
};

pub(super) const VERSION: u32 = 1;
/// A worker that has not written for so long is gone.
pub(super) const LEASE: Duration = Duration::from_secs(15 * 60);
/// A worker that has missed several signs of life may be gone.
const SILENT: Duration = Duration::from_secs(3 * 60);
/// Waiting times before a run is tried again after a temporary failure.
const BACKOFF: [u64; 4] = [60, 5 * 60, 30 * 60, 2 * 3600];
pub(super) const DEFAULT_ATTEMPTS: u32 = 4;

/// What the queue was made from; `queue.json`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub(super) struct Description {
    pub schema_version: u32,
    pub rnaa_version: String,
    pub created_at: String,
    pub project: String,
    pub reference_id: String,
    pub reference_index_sha256: String,
    pub max_attempts: u32,
}

/// One line of `runs.tsv`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Unit {
    pub run: String,
    /// Size of the download; 0 if it is not known.
    pub bytes: u64,
    pub place: super::order::Place,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub(super) enum Outcome {
    Done,
    PermanentData,
    NeedsSetting,
    NeedsResources,
    Temporary,
    /// The worker ended before the run did. This is not held against the run.
    Returned,
    /// The worker could not count, whatever the run. Another one can take it.
    WorkerFailed,
}

impl Outcome {
    const ALL: [Self; 7] = [
        Self::Done,
        Self::PermanentData,
        Self::NeedsSetting,
        Self::NeedsResources,
        Self::Temporary,
        Self::Returned,
        Self::WorkerFailed,
    ];

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Done => "done",
            Self::PermanentData => "permanent_data",
            Self::NeedsSetting => "needs_setting",
            Self::NeedsResources => "needs_resources",
            Self::Temporary => "temporary",
            Self::Returned => "returned",
            Self::WorkerFailed => "worker_failed",
        }
    }
}

impl From<FailureClass> for Outcome {
    fn from(class: FailureClass) -> Self {
        match class {
            FailureClass::PermanentData => Self::PermanentData,
            FailureClass::NeedsSetting => Self::NeedsSetting,
            FailureClass::NeedsResources => Self::NeedsResources,
            FailureClass::Temporary => Self::Temporary,
        }
    }
}

/// How one attempt ended; the content of its record.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(super) struct Record {
    pub schema_version: u32,
    pub run: String,
    pub attempt: u32,
    pub outcome: Outcome,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stage: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reason: Option<String>,
    /// The setting or resource that a repetition needs.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub needs: Option<String>,
    pub worker: String,
    pub limits: Limits,
    pub rnaa_version: String,
    pub claimed_at: String,
    pub finished_at: String,
    pub seconds: f64,
    /// Seconds of each step in this attempt.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub steps: Option<RunSeconds>,
    pub download_bytes: u64,
}

/// What a worker can use.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub(super) struct Limits {
    pub cpu_threads: u64,
    pub memory_mb: u64,
    pub disk_mb: u64,
}

impl Limits {
    /// Whether a run that did not fit into `earlier` deserves another attempt.
    fn exceed(self, earlier: Self) -> bool {
        let more = |now: u64, before: u64| now >= before + before / 2;
        more(self.memory_mb, earlier.memory_mb) || more(self.disk_mb, earlier.disk_mb)
    }
}

/// What a worker says about itself; `workers/ID.json`.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub(super) struct Worker {
    pub id: String,
    pub node: String,
    pub job: Option<String>,
    pub started_at: String,
    pub limits: Limits,
    pub rnaa_version: String,
    /// Runs in work.
    pub runs: Vec<String>,
    pub done: u64,
    pub failed: u64,
    pub finished: bool,
    /// Paired-end runs that it counted without a measured fragment length.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub assumed_fragment_lengths: Vec<String>,
    /// Why it stopped although there was work.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub problem: Option<String>,
    /// Attempts by their outcome.
    #[serde(default)]
    pub attempts: BTreeMap<String, u64>,
    /// Like the block of that name in the metrics of `run`, without its runs.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub utilisation: Option<serde_json::Value>,
    /// What it does now. Workers before 0.15.0 do not tell.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub live: Option<Live>,
    /// Whether it knows `queue drain`.
    #[serde(default)]
    pub can_drain: bool,
    /// It finishes what it has begun, and takes no more.
    #[serde(default)]
    pub draining: bool,
}

/// What the last sign of a worker says about it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Life {
    Working,
    /// It still owns its runs for a while.
    Silent,
    Gone,
}

/// What the names of the files say about a run.
#[derive(Clone, Debug, PartialEq)]
pub(super) enum State {
    Waiting,
    Running,
    /// Its worker is silent, and may lose it soon.
    Uncertain,
    /// Its worker is gone.
    Abandoned,
    Done,
    /// It is tried again, now or later.
    Failed(Outcome),
    /// Not tried again without a change.
    Given(Outcome),
}

#[derive(Clone, Default)]
pub(super) struct Attempts {
    pub last: u32,
    outcome: Option<Outcome>,
    retry: bool,
    /// Attempts whose worker gave the run back.
    returned: u32,
    /// Attempts whose worker could not count.
    excused: u32,
}

/// A run that ends every worker must not go round for ever.
const MOST_EXCUSED: u32 = 6;

impl Attempts {
    /// Attempts that count against the run. One that ended without a word does, as
    /// the run may have been the reason.
    pub fn used(&self) -> u32 {
        self.last
            .saturating_sub(self.returned + self.excused.min(MOST_EXCUSED))
    }

    pub fn outcome(&self) -> Option<Outcome> {
        self.outcome
    }
}

pub(super) struct Queue {
    pub root: PathBuf,
}

/// One look at the names of all claims and records.
pub(super) struct Snapshot {
    runs: HashMap<String, Attempts>,
    /// All attempts that ended, by outcome.
    pub outcomes: BTreeMap<&'static str, u64>,
}

impl Snapshot {
    pub fn of(&self, run: &str) -> Attempts {
        self.runs.get(run).cloned().unwrap_or_default()
    }
}

impl Queue {
    pub fn open(root: &Path) -> Result<(Self, Description)> {
        let queue = Self { root: root.into() };
        let path = queue.root.join("queue.json");
        let description: Description = read_json(&path).with_context(|| {
            format!(
                "{} is not a queue; make one with `rnaa --root PROJECT queue create {0}`",
                root.display()
            )
        })?;
        if description.schema_version != VERSION {
            bail!(
                "{} was made by RNAA {} in a format that this version does not know",
                root.display(),
                description.rnaa_version
            );
        }
        Ok((queue, description))
    }

    pub fn directory(&self, name: &str) -> PathBuf {
        self.root.join(name)
    }

    /// All runs in the order in which workers take them.
    pub fn units(&self) -> Result<Vec<Unit>> {
        let mut units = self.listed()?;
        let mut places = super::order::read(self)?;
        for unit in &mut units {
            unit.place = places.remove(&unit.run).unwrap_or_default();
        }
        units.sort_by_key(|unit| std::cmp::Reverse(unit.place.priority));
        Ok(units)
    }

    /// Whether a run is left that a worker may take now or soon.
    pub fn has_work(&self, most_attempts: u32) -> Result<bool> {
        if self.stop_file().exists() {
            return Ok(false);
        }
        let workers = self.workers(self.now()?)?.into_iter();
        let living = workers.map(|(worker, life)| (worker.id, life)).collect();
        let snapshot = self.snapshot()?;
        let shelf = match Options::read(self)?.draws {
            Some(_) => Some(Shelf::look(self)?),
            None => None,
        };
        Ok(self.listed()?.iter().any(|unit| {
            let run = &unit.run;
            match self.state(run, &snapshot.of(run), &living, most_attempts) {
                State::Done => shelf
                    .as_ref()
                    .is_some_and(|shelf| shelf.is_free(self, run, &living)),
                State::Running | State::Given(_) => false,
                _ => true,
            }
        }))
    }

    /// The content of `runs.tsv`, in its own order.
    pub fn listed(&self) -> Result<Vec<Unit>> {
        let path = self.root.join("runs.tsv");
        let text =
            fs::read_to_string(&path).with_context(|| format!("cannot read {}", path.display()))?;
        text.lines()
            .skip(1)
            .filter(|line| !line.trim().is_empty())
            .map(|line| {
                let mut fields = line.split('\t');
                let run = fields.next().unwrap_or_default().trim();
                if run.is_empty() || run != rnaa_runtime::sanitize_basename(run) {
                    bail!("{} has an invalid run accession: {line}", path.display());
                }
                let bytes = fields.next().map_or("0", str::trim);
                Ok(Unit {
                    run: run.into(),
                    bytes: bytes.parse().with_context(|| {
                        format!("{} has an invalid size: {line}", path.display())
                    })?,
                    place: Default::default(),
                })
            })
            .collect()
    }

    pub fn write_units(&self, units: &[Unit]) -> Result<()> {
        let mut text = String::from("run_accession\tdownload_bytes\n");
        for unit in units {
            text += &format!("{}\t{}\n", unit.run, unit.bytes);
        }
        self.replace(&self.root.join("runs.tsv"), text.as_bytes())
    }

    /// What the project knew about these runs, as JSON behind the accession.
    pub fn resolved(&self, wanted: &HashSet<String>) -> Result<Vec<RunRecord>> {
        let path = self.root.join("resolved.tsv");
        let file = File::open(&path).with_context(|| format!("cannot read {}", path.display()))?;
        let mut found = Vec::new();
        for line in BufReader::new(file).lines() {
            let line = line?;
            // The accession is written first, so other lines need no parsing.
            let Some((run, record)) = line.split_once('\t') else {
                continue;
            };
            if wanted.contains(run) {
                found.push(
                    serde_json::from_str(record)
                        .with_context(|| format!("{} is damaged at {run}", path.display()))?,
                );
            }
        }
        Ok(found)
    }

    /// Add or replace what is known about runs.
    pub fn write_resolved(&self, runs: &[RunRecord]) -> Result<()> {
        let path = self.root.join("resolved.tsv");
        let new: HashSet<_> = runs.iter().map(|run| run.run_accession.as_str()).collect();
        let mut text = String::new();
        if path.exists() {
            for line in BufReader::new(File::open(&path)?).lines() {
                let line = line?;
                if line
                    .split_once('\t')
                    .is_some_and(|(run, _)| !new.contains(run))
                {
                    text += &line;
                    text.push('\n');
                }
            }
        }
        for run in runs {
            text += &format!("{}\t{}\n", run.run_accession, serde_json::to_string(run)?);
        }
        self.replace(&path, text.as_bytes())
    }

    /// Write a file that others see only when it is complete.
    pub fn replace(&self, path: &Path, bytes: &[u8]) -> Result<()> {
        let directory = path.parent().context("file without a directory")?;
        let mut staged = tempfile::Builder::new()
            .prefix(".rnaa-")
            .permissions_like_others()
            .tempfile_in(directory)?;
        staged.write_all(bytes)?;
        staged.as_file().sync_all()?;
        staged
            .persist(path)
            .with_context(|| format!("cannot write {}", path.display()))?;
        Ok(())
    }

    pub fn write_json(&self, path: &Path, value: &impl Serialize) -> Result<()> {
        self.replace(path, &serde_json::to_vec_pretty(value)?)
    }

    pub fn snapshot(&self) -> Result<Snapshot> {
        let mut attempts = HashMap::<String, Attempts>::new();
        let mut outcomes = BTreeMap::new();
        // Records first: a claim that is seen without its record is then old news
        // at worst, never a record without its claim.
        for name in names(&self.directory("records"))? {
            let Some((run, number, rest)) = split(&name) else {
                continue;
            };
            let entry = attempts.entry(run.into()).or_default();
            let outcome = rest.strip_suffix(".json").and_then(|text| {
                Outcome::ALL
                    .into_iter()
                    .find(|known| known.as_str() == text)
            });
            if let Some(outcome) = outcome {
                *outcomes.entry(outcome.as_str()).or_default() += 1;
            }
            entry.returned += u32::from(outcome == Some(Outcome::Returned));
            entry.excused += u32::from(outcome == Some(Outcome::WorkerFailed));
            if number > entry.last {
                *entry = Attempts {
                    last: number,
                    outcome: None,
                    retry: false,
                    returned: entry.returned,
                    excused: entry.excused,
                };
            }
            if number == entry.last {
                entry.outcome = outcome.or(entry.outcome);
                entry.retry |= rest == "retry";
            }
        }
        for name in names(&self.directory("claims"))? {
            let Some((run, number)) = name.rsplit_once('.') else {
                continue;
            };
            let Ok(number) = number.parse() else {
                continue;
            };
            let entry = attempts.entry(run.into()).or_default();
            if number > entry.last {
                entry.last = number;
                entry.outcome = None;
                entry.retry = false;
            }
        }
        Ok(Snapshot {
            runs: attempts,
            outcomes,
        })
    }

    fn claim_path(&self, run: &str, attempt: u32) -> PathBuf {
        self.directory("claims").join(format!("{run}.{attempt}"))
    }

    fn record_path(&self, run: &str, attempt: u32, outcome: Outcome) -> PathBuf {
        let name = format!("{run}.{attempt}.{}.json", outcome.as_str());
        self.directory("records").join(name)
    }

    pub fn record(&self, run: &str, attempts: &Attempts) -> Option<Record> {
        if let Some(outcome) = attempts.outcome {
            return read_json(&self.record_path(run, attempts.last, outcome)).ok();
        }
        // The attempt left nothing but its claim.
        let owner = fs::read_to_string(self.claim_path(run, attempts.last)).ok()?;
        Some(Record {
            schema_version: VERSION,
            run: run.into(),
            attempt: attempts.last,
            outcome: Outcome::Temporary,
            stage: None,
            reason: Some(format!(
                "the workers of {} attempts ended without a word, maybe for lack of memory",
                attempts.used()
            )),
            needs: None,
            worker: owner.trim().into(),
            limits: Limits::default(),
            rnaa_version: String::new(),
            claimed_at: String::new(),
            finished_at: String::new(),
            seconds: 0.0,
            steps: None,
            download_bytes: 0,
        })
    }

    /// When the results of a run arrived, by the clock of the shared storage.
    pub fn finished(&self, run: &str, attempts: &Attempts) -> Option<SystemTime> {
        let path = self.record_path(run, attempts.last, attempts.outcome?);
        fs::metadata(path).ok()?.modified().ok()
    }

    /// What can be done with a run now. `living` holds the known workers.
    pub fn state(
        &self,
        run: &str,
        attempts: &Attempts,
        living: &BTreeMap<String, Life>,
        most: u32,
    ) -> State {
        if attempts.last == 0 || attempts.retry {
            return State::Waiting;
        }
        match attempts.outcome {
            Some(Outcome::Done) => State::Done,
            Some(Outcome::Returned) => State::Waiting,
            Some(Outcome::WorkerFailed) if attempts.used() < most => State::Waiting,
            Some(outcome @ Outcome::Temporary) if attempts.used() < most => State::Failed(outcome),
            Some(outcome) => State::Given(outcome),
            None => {
                let owner = fs::read_to_string(self.claim_path(run, attempts.last));
                let life = owner.ok().and_then(|owner| living.get(owner.trim()));
                if life == Some(&Life::Working) {
                    State::Running
                } else if life == Some(&Life::Silent) {
                    State::Uncertain
                } else if attempts.used() < most {
                    State::Abandoned
                } else {
                    State::Given(Outcome::Temporary)
                }
            }
        }
    }

    /// Whether a worker with these limits should take the run now.
    pub fn is_free(
        &self,
        run: &str,
        attempts: &Attempts,
        state: &State,
        limits: Limits,
        now: SystemTime,
    ) -> bool {
        match state {
            State::Waiting => true,
            // The claim may be newer than the list of workers.
            State::Abandoned => self
                .age(&self.claim_path(run, attempts.last), now)
                .is_some_and(|age| age > LEASE),
            State::Failed(outcome) => {
                let pause = BACKOFF[(attempts.used() as usize).clamp(1, BACKOFF.len()) - 1];
                self.age(&self.record_path(run, attempts.last, *outcome), now)
                    .is_some_and(|age| age > Duration::from_secs(pause))
            }
            State::Given(Outcome::NeedsResources) => self
                .record(run, attempts)
                .is_some_and(|record| limits.exceed(record.limits)),
            State::Given(_) | State::Running | State::Uncertain | State::Done => false,
        }
    }

    fn age(&self, path: &Path, now: SystemTime) -> Option<Duration> {
        let changed = fs::metadata(path).ok()?.modified().ok()?;
        now.duration_since(changed).ok()
    }

    /// Take the next attempt of a run. Only one worker succeeds.
    pub fn claim(&self, run: &str, attempts: &Attempts, worker: &str) -> Result<Option<u32>> {
        let attempt = attempts.last + 1;
        let path = self.claim_path(run, attempt);
        match OpenOptions::new().write(true).create_new(true).open(&path) {
            Ok(mut file) => {
                writeln!(file, "{worker}")?;
                file.sync_all()?;
                Ok(Some(attempt))
            }
            Err(error) if error.kind() == ErrorKind::AlreadyExists => Ok(None),
            Err(error) => {
                Err(error).with_context(|| format!("cannot claim a run in {}", path.display()))
            }
        }
    }

    /// Whether no other worker took the run over in the meantime.
    pub fn still_owns(&self, run: &str, attempt: u32) -> bool {
        !self.claim_path(run, attempt + 1).exists()
    }

    pub fn finish(&self, record: &Record) -> Result<()> {
        let path = self.record_path(&record.run, record.attempt, record.outcome);
        self.write_json(&path, record)
    }

    /// Put a run back that would not be tried again.
    pub fn put_back(&self, run: &str, attempts: &Attempts) -> Result<()> {
        let name = format!("{run}.{}.retry", attempts.last);
        File::create(self.directory("records").join(name))?;
        Ok(())
    }

    pub fn heartbeat(&self, worker: &Worker) -> Result<SystemTime> {
        let path = self
            .directory("workers")
            .join(format!("{}.json", worker.id));
        self.write_json(&path, worker)?;
        // The clocks of the nodes differ, and the storage has one.
        Ok(fs::metadata(&path)?.modified()?)
    }

    /// All workers that wrote anything, and what is known of each.
    pub fn workers(&self, now: SystemTime) -> Result<Vec<(Worker, Life)>> {
        let directory = self.directory("workers");
        let mut found = Vec::new();
        for name in names(&directory)? {
            let path = directory.join(&name);
            if !name.ends_with(".json") {
                continue;
            }
            let Ok(worker) = read_json::<Worker>(&path) else {
                continue;
            };
            let life = match self.age(&path, now) {
                _ if worker.finished => Life::Gone,
                Some(age) if age >= LEASE => Life::Gone,
                Some(age) if age >= SILENT => Life::Silent,
                _ => Life::Working,
            };
            found.push((worker, life));
        }
        found.sort_by(|a, b| a.0.started_at.cmp(&b.0.started_at));
        Ok(found)
    }

    /// The time by the clock of the shared storage.
    pub fn now(&self) -> Result<SystemTime> {
        let probe = tempfile::Builder::new()
            .prefix(".rnaa-time-")
            .tempfile_in(&self.root)?;
        Ok(probe.as_file().metadata()?.modified()?)
    }

    pub fn stop_file(&self) -> PathBuf {
        self.root.join("STOP")
    }

    /// Asks one worker to end.
    pub fn drain_file(&self, worker: &str) -> PathBuf {
        self.directory("workers").join(format!("{worker}.drain"))
    }
}

/// `RUN.N.rest`, where a run has no dot in its name or keeps it.
fn split(name: &str) -> Option<(&str, u32, &str)> {
    let (front, rest) = if let Some(front) = name.strip_suffix(".retry") {
        (front, "retry")
    } else {
        let front = name.strip_suffix(".json")?;
        let (front, outcome) = front.rsplit_once('.')?;
        (front, &name[name.len() - ".json".len() - outcome.len()..])
    };
    let (run, number) = front.rsplit_once('.')?;
    Some((run, number.parse().ok()?, rest))
}

pub(super) fn names(directory: &Path) -> Result<Vec<String>> {
    let entries =
        fs::read_dir(directory).with_context(|| format!("cannot list {}", directory.display()))?;
    let mut found = Vec::new();
    for entry in entries {
        if let Ok(name) = entry?.file_name().into_string()
            && !name.starts_with('.')
        {
            found.push(name);
        }
    }
    Ok(found)
}

pub(super) fn read_json<T: DeserializeOwned>(path: &Path) -> Result<T> {
    let bytes = fs::read(path).with_context(|| format!("cannot read {}", path.display()))?;
    serde_json::from_slice(&bytes).with_context(|| format!("invalid content of {}", path.display()))
}

/// Temporary files are private, but the files of a queue are for the whole group.
trait PermissionsLikeOthers {
    fn permissions_like_others(&mut self) -> &mut Self;
}

impl PermissionsLikeOthers for tempfile::Builder<'_, '_> {
    fn permissions_like_others(&mut self) -> &mut Self {
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            // The umask of the user still applies.
            self.permissions(fs::Permissions::from_mode(0o666));
        }
        self
    }
}

#[cfg(test)]
mod tests;
