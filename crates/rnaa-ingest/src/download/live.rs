//! The measured speed of a running download, for `rnaa status` in another process.
use anyhow::Result;
use chrono::{DateTime, Utc};
use rnaa_runtime::usage::{self, RecentSpeed, recent_speed};
use rnaa_storage::paths::ProjectPaths;
use serde::{Deserialize, Serialize};
use std::{
    collections::BTreeMap,
    fs,
    path::PathBuf,
    time::{Duration, Instant},
};

const EVERY: Duration = Duration::from_secs(5);
/// An older record belongs to a command that ended without removing it.
const FRESH_SECONDS: i64 = 60;

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct LiveSpeed {
    /// Milliseconds since 1970, as `updated_ms`.
    started_ms: i64,
    updated_ms: i64,
    /// Files that may arrive at once.
    #[serde(default)]
    pub files: usize,
    /// Connections that are open.
    #[serde(default)]
    pub connections: usize,
    /// Bytes that are here of each run that is being fetched.
    #[serde(default)]
    pub arrived: BTreeMap<String, u64>,
    #[serde(flatten)]
    pub speed: RecentSpeed,
}

fn path(paths: &ProjectPaths) -> PathBuf {
    paths.logs_dir.join("download-speed.json")
}

impl LiveSpeed {
    pub fn new(started_at: DateTime<Utc>, speed: RecentSpeed, files: usize) -> Self {
        Self {
            started_ms: started_at.timestamp_millis(),
            updated_ms: Utc::now().timestamp_millis(),
            files,
            connections: usage::connections(),
            arrived: usage::arrivals::arrived(),
            speed,
        }
    }

    /// What a command measures at this moment, in this process or in another one.
    pub fn read(paths: &ProjectPaths) -> Option<Self> {
        let live: Self = serde_json::from_slice(&fs::read(path(paths)).ok()?).ok()?;
        let age = Utc::now().timestamp_millis() - live.updated_ms;
        (age.abs() <= FRESH_SECONDS * 1000).then_some(live)
    }

    pub fn started_at(&self) -> DateTime<Utc> {
        DateTime::from_timestamp_millis(self.started_ms).unwrap_or_default()
    }
}

/// Writes the record from time to time, and removes it at the end. It is only
/// advice, so a failure is not worth stopping a download for.
pub(super) struct Recorder {
    path: PathBuf,
    started_at: DateTime<Utc>,
    received_before: u64,
    written: Instant,
}

impl Recorder {
    pub fn new(paths: &ProjectPaths) -> Self {
        Self {
            path: path(paths),
            started_at: Utc::now(),
            received_before: recent_speed().received_bytes,
            written: Instant::now(),
        }
    }

    pub fn update(&mut self, files: usize) {
        if self.written.elapsed() >= EVERY {
            self.written = Instant::now();
            if let Err(error) = self.write(files) {
                tracing::debug!("cannot record the download speed: {error:#}");
            }
        }
    }

    fn write(&self, files: usize) -> Result<()> {
        let mut speed = recent_speed();
        speed.received_bytes -= self.received_before;
        let live = LiveSpeed::new(self.started_at, speed, files);
        let next = self.path.with_extension("json.new");
        fs::write(&next, serde_json::to_vec(&live)?)?;
        Ok(fs::rename(next, &self.path)?)
    }
}

impl Drop for Recorder {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.path);
    }
}
