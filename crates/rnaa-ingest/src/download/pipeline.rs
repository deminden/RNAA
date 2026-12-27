//! Downloads that share a command and its disk space with quantification.
use super::{storage, *};
use std::{
    collections::HashMap,
    sync::{
        Mutex,
        atomic::{AtomicBool, Ordering},
    },
    time::Instant,
};

/// What downloads need to know about the quantification beside them.
#[derive(Default)]
pub struct Pipeline {
    /// Runs are extracted, trimmed, counted or cleaned up, so space can become free.
    busy: AtomicBool,
    /// Sizes of the runs that are being downloaded.
    arriving: Mutex<HashMap<String, u64>>,
}

/// Room on the disk for one run until its download ends.
pub(super) struct Room<'a> {
    pipeline: &'a Pipeline,
    run: String,
}

impl Drop for Room<'_> {
    fn drop(&mut self) {
        self.pipeline.lock().remove(&self.run);
    }
}

impl Pipeline {
    pub fn set_busy(&self, busy: bool) {
        self.busy.store(busy, Ordering::Release);
    }

    fn lock(&self) -> std::sync::MutexGuard<'_, HashMap<String, u64>> {
        self.arriving
            .lock()
            .unwrap_or_else(|poison| poison.into_inner())
    }

    /// Take room when the project, the runs that arrive and this run fit under the
    /// limit. A run that never fits can start when nothing else needs the space.
    fn claim(&self, run: &str, bytes: u64, used: u64, limit: u64) -> bool {
        let mut arriving = self.lock();
        let others: u64 = arriving.values().sum();
        let fits = used.saturating_add(others).saturating_add(bytes) <= limit;
        let alone = arriving.is_empty() && !self.busy.load(Ordering::Acquire);
        let admitted = fits || alone && used < limit;
        if admitted {
            arriving.insert(run.into(), bytes);
        }
        admitted
    }

    /// Wait for room before the run is claimed. A waiting download must not hold the
    /// project, because the cleanup that frees space needs it. The time limit counts
    /// only while nothing else is at work that could free space.
    pub(super) fn wait<'a>(
        &'a self,
        db: &Database,
        paths: &ProjectPaths,
        config: &ProjectConfig,
        run: &str,
        control: &worker::Control,
    ) -> Result<Option<Room<'a>>> {
        let Some(limit) = config.storage.active_size_limit()? else {
            return Ok(None);
        };
        let bytes = db
            .get_run_for_ingest(run)?
            .map_or(0, |run| expected_bytes(&run, config.download.prefer));
        let patience = Duration::from_secs(config.resources.wait_seconds);
        let mut stuck: Option<Instant> = None;
        let mut reported = false;
        loop {
            control.check()?;
            let used = storage::used_bytes(paths, &Fence::for_probe(control))?;
            if self.claim(run, bytes, used, limit) {
                return Ok(Some(Room {
                    pipeline: self,
                    run: run.into(),
                }));
            }
            if self.busy.load(Ordering::Acquire) || !self.lock().is_empty() {
                stuck = None;
            } else if stuck.get_or_insert_with(Instant::now).elapsed() >= patience {
                return Err(storage::exceeded(used, limit, patience));
            }
            if !reported {
                db.append_event(
                    "download",
                    Some(run),
                    "waiting for active storage capacity",
                    json!({"limit_bytes":limit,"used_bytes":used,"run_bytes":bytes}),
                )?;
                tracing::info!(run, limit, used, "waiting for quantification to free space");
                reported = true;
            }
            control.wait(Duration::from_secs(1))?;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn runs_start_only_while_they_fit_and_a_large_one_starts_alone() {
        let pipeline = Pipeline::default();
        pipeline.set_busy(true);
        assert!(pipeline.claim("A", 40, 10, 100));
        assert!(!pipeline.claim("B", 60, 10, 100));
        assert!(pipeline.claim("C", 50, 10, 100));
        pipeline.lock().clear();
        assert!(!pipeline.claim("LARGE", 500, 10, 100));
        pipeline.set_busy(false);
        assert!(pipeline.claim("LARGE", 500, 10, 100));
        assert!(!pipeline.claim("LARGE2", 500, 10, 100));
        pipeline.lock().clear();
        assert!(!pipeline.claim("FULL", 1, 100, 100));
    }

    #[test]
    fn a_full_project_waits_for_quantification_and_not_for_ever() -> Result<()> {
        let root = tempfile::tempdir()?;
        let paths = ProjectPaths::new(root.path());
        paths.ensure_layout()?;
        let mut config = ProjectConfig::default();
        config.storage.max_active_size = "1KB".into();
        config.resources.wait_seconds = 1;
        config.save(&paths.config_path)?;
        let db = Database::create(root.path(), &config)?;
        let reads = paths.root.join("raw/reads");
        fs::write(&reads, vec![0; 4096])?;
        let pipeline = Arc::new(Pipeline::default());
        let control = worker::Control::default();
        let wait = || {
            let room = pipeline.wait(&db, &paths, &config, "RUN1", &control)?;
            Ok::<_, anyhow::Error>(room.is_some())
        };
        let error = wait().unwrap_err();
        assert!(error.to_string().contains("--trash-days 0"), "{error}");
        // The time limit does not count while a run is quantified.
        pipeline.set_busy(true);
        thread::scope(|scope| {
            scope.spawn(|| {
                thread::sleep(Duration::from_millis(1500));
                fs::remove_file(&reads).unwrap();
            });
            assert!(wait().unwrap());
        });
        Ok(())
    }
}
