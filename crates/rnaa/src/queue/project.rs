//! The project of a worker on the disk of its node.
use super::{
    files::{Queue, Unit},
    plan::Plan,
};
use crate::run_state::is_ingest_failure;
use anyhow::{Result, bail};
use rnaa_ingest::download::LiveSpeed;
use rnaa_storage::{
    Database, ProjectConfig, ProjectPaths, RunState,
    activity::Activity,
    config::{CleanupMode, CleanupWhen, DownloadPreference},
    hold,
};
use serde_json::Value;
use std::{
    collections::{HashMap, HashSet},
    fs::{self, File},
    io::{Read, Seek, SeekFrom},
    path::{Path, PathBuf},
    process::{Child, Command, Stdio},
    time::{Duration, Instant},
};

/// The project on the local disk, and the commands that work on it.
pub(super) struct Project {
    root: PathBuf,
    pub log: PathBuf,
    pub db: Database,
    pub config: ProjectConfig,
    pub runs: usize,
    /// Runs that are not in the project yet.
    pub incoming: Vec<String>,
    /// Runs that failed and are still in the project.
    pub failed: Vec<String>,
    /// Whether the runs changed since the last resolution.
    unresolved: bool,
    /// Its runs at that time.
    known: HashSet<String>,
    /// Counting commands so far.
    started: u32,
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
    pub fn create(queue: &Queue, plan: &Plan, log: &Path) -> Result<Self> {
        let root = plan.local.join("project");
        if root.exists() {
            fs::remove_dir_all(&root)?;
        }
        fs::create_dir_all(&plan.local)?;
        let mut config = ProjectConfig::load(&queue.directory("rnaa.toml"))?;
        config.resources.pool_root = plan.local.join("pool").display().to_string();
        config.resources.cpu_threads = plan.limits.cpu_threads;
        config.resources.memory_mb = plan.limits.memory_mb;
        // A queue of 0.13.0 has only `threads`.
        config.quant.fragment_length_threads = config.quant.sampling_threads();
        // The account of the workers keeps more free. This is for the case that others take it.
        config.resources.disk_headroom_mb =
            config.resources.disk_headroom_mb.max(plan.keep_free_mb / 2);
        config.quant.worker_budget = plan.limits.cpu_threads.try_into()?;
        config.quant.cleanup = CleanupMode::All;
        config.quant.cleanup_on = CleanupWhen::Success;
        config.quant.trash_days = 0;
        config.storage.shared_root = String::new();
        if let Some(connections) = plan.connections {
            crate::ingest::use_connections(&mut config, connections);
        }
        config.download.most_files = MOST_FILES.max(config.download.concurrency);
        if let Some(files) = plan.files {
            (config.download.concurrency, config.download.most_files) = (files, 0);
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
            known: HashSet::new(),
            started: 0,
        })
    }

    /// Add new runs, with what the project of the queue knew about them, and forget
    /// those that failed, or every counting command would try them again. After an
    /// error, the next call does what is left.
    pub fn exchange(&mut self, queue: &Queue) -> Result<()> {
        // A run can come back to the worker on which it failed. It is taken out first,
        // and what is left of its files is used or replaced.
        if !self.failed.is_empty() {
            let present: HashSet<_> = self.inputs()?;
            self.known.retain(|run| !self.failed.contains(run));
            self.failed.retain(|run| present.contains(run));
        }
        for (command, runs) in [("remove", &mut self.failed), ("add", &mut self.incoming)] {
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
        let wanted = self.inputs()?;
        let known = self.root.join("resolved.json");
        fs::write(&known, serde_json::to_vec(&queue.resolved(&wanted)?)?)?;
        let known = known.display().to_string();
        Self::must(&self.root, &self.log, &["resolve", "--known", &known])?;
        // A new attempt starts at the beginning; files that are complete are found again.
        for run in self.db.list_active_runs_for_progress()? {
            if wanted.contains(&run.run_accession)
                && !self.known.contains(&run.run_accession)
                && is_ingest_failure(run.state)
            {
                self.db
                    .set_run_state(&run.run_accession, RunState::Resolved, None)?;
            }
        }
        self.known = wanted;
        self.unresolved = false;
        Ok(())
    }

    /// What the counting command receives now.
    pub fn speed(&self) -> Option<LiveSpeed> {
        LiveSpeed::read(&ProjectPaths::new(&self.root))
    }

    /// Threads that the counting command uses now.
    pub fn threads_used(&self) -> usize {
        let known = Activity::read(&ProjectPaths::new(&self.root));
        known.map_or(0, |known| known.threads)
    }

    /// Whether the counting command begins no new run for now.
    pub fn hold(&self, wanted: bool) -> Result<()> {
        Ok(hold::set(&ProjectPaths::new(&self.root), wanted)?)
    }

    /// Files that the counting command fetches at once now.
    pub fn files_at_once(&self) -> usize {
        self.speed()
            .map_or(0, |live| live.files)
            .max(self.config.download.concurrency)
    }

    /// Local disk that the files of each run take now.
    pub fn used_bytes(&self) -> HashMap<String, u64> {
        super::disk::used_bytes(&self.root)
    }

    /// Whether an exchange failed halfway.
    pub fn is_incomplete(&self) -> bool {
        self.unresolved
    }

    fn inputs(&self) -> Result<HashSet<String>> {
        let inputs = self.db.list_inputs()?;
        Ok(inputs.into_iter().map(|input| input.input_id).collect())
    }

    /// Count, but pass the reads of some runs from step to step through files.
    pub fn start(&mut self, through_files: &str) -> Result<Counting> {
        self.started += 1;
        let metrics = self.root.join(format!("metrics-{}.json", self.started));
        let from = fs::metadata(&self.log).map_or(0, |log| log.len());
        let child = Self::command(&self.root, &self.log)?
            .arg("--metrics-json")
            .arg(&metrics)
            .env(rnaa_ingest::preprocess::THROUGH_FILES, through_files)
            .env(rnaa_ingest::preprocess::REFUSE_EARLY, "1")
            .args([
                "run",
                "--until",
                "quant",
                "--no-resolve",
                "--end-for-memory",
            ])
            .spawn()?;
        Ok(Counting {
            child,
            metrics,
            log: self.log.clone(),
            from,
        })
    }

    /// Local disk that a run needs at most at one time, by the size of its download.
    pub fn disk_mb(&self, unit: &Unit) -> u64 {
        // Compressed text of bases is a sixth of the text; trimming needs no text.
        let factor = match (self.config.download.prefer, self.config.quant.preprocess) {
            (DownloadPreference::Sra, false) => 7,
            _ => 3,
        };
        unit.bytes.saturating_mul(factor) / (1024 * 1024)
    }
}

/// Files that arrive at once at most while processors wait for them.
const MOST_FILES: usize = 8;

/// Slurm ends a job for good 30 seconds after its first signal.
const LAST_WORDS: Duration = Duration::from_secs(12);

/// The command that counts the runs of the project.
pub(super) struct Counting {
    child: Child,
    metrics: PathBuf,
    log: PathBuf,
    /// Where its part of the log begins.
    from: u64,
}

impl Counting {
    pub fn id(&self) -> u32 {
        self.child.id()
    }

    /// What is known after its end, if it ended.
    pub fn ended(&mut self) -> Result<Option<Ended>> {
        let Some(status) = self.child.try_wait()? else {
            return Ok(None);
        };
        let used = fs::read(&self.metrics)
            .ok()
            .and_then(|text| serde_json::from_slice::<Value>(&text).ok())
            .map(|mut metrics| metrics["utilisation"].take())
            .filter(Value::is_object);
        #[cfg(unix)]
        let signal = std::os::unix::process::ExitStatusExt::signal(&status);
        #[cfg(not(unix))]
        let signal = None;
        Ok(Some(Ended {
            used,
            signal,
            goes_on: status.code() == Some(crate::failures::FRESH_COMMAND),
            reason: self.reason(signal, status.code()),
        }))
    }

    /// Ask the command to end, so that it writes what it used, and end it if it does not.
    pub fn stop(mut self) -> Option<Ended> {
        #[cfg(unix)]
        if let Ok(pid) = i32::try_from(self.child.id()) {
            // SAFETY: the child was not waited for yet, so that the number is still its own.
            unsafe { libc::kill(pid, libc::SIGTERM) };
            let since = Instant::now();
            while since.elapsed() < LAST_WORDS {
                match self.ended() {
                    Ok(None) => std::thread::sleep(Duration::from_millis(100)),
                    ended => return ended.ok().flatten(),
                }
            }
        }
        let _ = self.child.kill();
        let _ = self.child.wait();
        None
    }

    fn reason(&self, signal: Option<i32>, code: Option<i32>) -> String {
        match signal {
            Some(ILLEGAL_INSTRUCTION) => {
                let processor = fs::read_to_string("/proc/cpuinfo")
                    .ok()
                    .and_then(|text| {
                        let line = text.lines().find(|line| line.starts_with("model name"))?;
                        Some(line.split_once(':')?.1.trim().to_owned())
                    })
                    .unwrap_or_else(|| "this processor".into());
                format!("`rnaa run` used an instruction that {processor} does not have")
            }
            Some(9) => {
                "`rnaa run` was killed, which often means that the memory of the job was used up"
                    .into()
            }
            Some(signal) => format!("`rnaa run` crashed with signal {signal}"),
            None => match (last_error(&self.log, self.from), code) {
                (Some(error), Some(1..)) => format!("`rnaa run` ended with: {error}"),
                _ => "`rnaa run` ended without a result".into(),
            },
        }
    }
}

/// The last error that a command printed to its log, whose part begins at `from`.
pub(super) fn last_error(log: &Path, from: u64) -> Option<String> {
    let mut log = File::open(log).ok()?;
    log.seek(SeekFrom::Start(from)).ok()?;
    let mut text = Vec::new();
    log.read_to_end(&mut text).ok()?;
    let text = String::from_utf8_lossy(&text);
    let line = text.lines().rfind(|line| line.starts_with("error: "))?;
    Some(line["error: ".len()..].chars().take(600).collect())
}

/// How a counting command ended.
pub(super) struct Ended {
    pub used: Option<Value>,
    signal: Option<i32>,
    /// Its memory was used up by earlier runs, so that a fresh command goes on.
    pub goes_on: bool,
    pub reason: String,
}

const ILLEGAL_INSTRUCTION: i32 = 4;

impl Ended {
    /// Whether every other run would end the same way on this machine.
    pub fn is_hopeless(&self) -> bool {
        self.signal == Some(ILLEGAL_INSTRUCTION)
    }
}
