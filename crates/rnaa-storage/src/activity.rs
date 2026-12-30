//! What a command does at this moment, for `rnaa status` in another process.
//!
//! The states in the catalog are as they were written last. A command that was killed
//! leaves them behind, so only a fresh record here says that somebody works.
use crate::paths::ProjectPaths;
use serde::{Deserialize, Serialize};
use std::{
    fs,
    path::PathBuf,
    sync::{
        Mutex, PoisonError,
        mpsc::{RecvTimeoutError, Sender, channel},
    },
    thread::JoinHandle,
    time::Duration,
};

const EVERY: Duration = Duration::from_secs(5);
/// An older record belongs to a command that ended without removing it.
const FRESH_MS: i64 = 60_000;

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Activity {
    pub command: String,
    pub host: String,
    pub pid: u32,
    pub started_ms: i64,
    pub updated_ms: i64,
    /// Such as `verifying files`.
    pub step: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub done: Option<u64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub total: Option<u64>,
    /// Threads that count reads now.
    #[serde(default)]
    pub threads: usize,
}

type Step = (String, Option<(u64, u64)>);
static STEP: Mutex<Option<Step>> = Mutex::new(None);

fn step() -> std::sync::MutexGuard<'static, Option<Step>> {
    STEP.lock().unwrap_or_else(PoisonError::into_inner)
}

/// Say what this command does from now on, and how far it is.
pub fn set(name: &str, progress: Option<(u64, u64)>) {
    *step() = Some((name.into(), progress));
}

fn now_ms() -> i64 {
    chrono::Utc::now().timestamp_millis()
}

impl Activity {
    /// What a command of this project does now, on this computer or another one.
    pub fn read(paths: &ProjectPaths) -> Option<Self> {
        let known: Self = serde_json::from_slice(&fs::read(file(paths)).ok()?).ok()?;
        (known.age_ms().abs() <= FRESH_MS).then_some(known)
    }

    fn age_ms(&self) -> i64 {
        now_ms() - self.updated_ms
    }
}

impl std::fmt::Display for Activity {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "`rnaa {}` on {}: {}", self.command, self.host, self.step)?;
        if let (Some(done), Some(total)) = (self.done, self.total) {
            write!(f, " {done}/{total}")?;
        }
        write!(f, " ({} s ago)", self.age_ms().max(0) / 1000)
    }
}

fn file(paths: &ProjectPaths) -> PathBuf {
    paths.logs_dir.join("activity.json")
}

/// Writes the record while a command works. A failure is no reason to stop it.
pub struct Recorder {
    path: PathBuf,
    stop: Option<Sender<()>>,
    thread: Option<JoinHandle<()>>,
}

impl Recorder {
    pub fn start(paths: &ProjectPaths, command: &str) -> Self {
        set("starting", None);
        let path = file(paths);
        let mut record = Activity {
            command: command.into(),
            host: crate::util::host_name(),
            pid: std::process::id(),
            started_ms: now_ms(),
            updated_ms: 0,
            step: String::new(),
            done: None,
            total: None,
            threads: 0,
        };
        let target = path.clone();
        let (stop, stopped) = channel();
        let write = move || {
            let next = target.with_extension("json.new");
            loop {
                if let Some((name, progress)) = step().clone() {
                    record.step = name;
                    (record.done, record.total) = progress.unzip();
                }
                record.threads = rnaa_runtime::usage::PROCESSORS.level();
                record.updated_ms = now_ms();
                let written = serde_json::to_vec(&record)
                    .map_err(anyhow::Error::from)
                    .and_then(|text| Ok(fs::write(&next, text)?))
                    .and_then(|()| Ok(fs::rename(&next, &target)?));
                if let Err(error) = written {
                    tracing::debug!("cannot record the activity: {error:#}");
                }
                match stopped.recv_timeout(EVERY) {
                    Err(RecvTimeoutError::Timeout) => {}
                    _ => return,
                }
            }
        };
        let thread = std::thread::Builder::new()
            .name("rnaa-activity".into())
            .spawn(write)
            .ok();
        Self {
            path,
            stop: Some(stop),
            thread,
        }
    }
}

impl Drop for Recorder {
    fn drop(&mut self) {
        drop(self.stop.take());
        if let Some(thread) = self.thread.take() {
            let _ = thread.join();
        }
        let _ = fs::remove_file(&self.path);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_a_fresh_record_says_that_a_command_works() -> anyhow::Result<()> {
        let root = tempfile::tempdir()?;
        let paths = ProjectPaths::new(root.path());
        paths.ensure_layout()?;
        assert!(Activity::read(&paths).is_none());
        let recorder = Recorder::start(&paths, "run");
        while !file(&paths).exists() {
            std::thread::sleep(Duration::from_millis(5));
        }
        let mut record = Activity::read(&paths).expect("a fresh record");
        assert!(record.to_string().starts_with("`rnaa run` on "));
        drop(recorder);
        assert!(!file(&paths).exists());
        // Such as after a kill.
        record.updated_ms -= FRESH_MS + 1000;
        fs::write(file(&paths), serde_json::to_vec(&record)?)?;
        assert!(Activity::read(&paths).is_none());
        Ok(())
    }
}
