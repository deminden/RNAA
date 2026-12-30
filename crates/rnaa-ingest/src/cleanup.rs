//! Automatic cleanup delegates proof, ownership and recoverable moves to storage.
use anyhow::{Result, bail};
use rnaa_storage::{
    CleanupMode, CleanupWhen, Database, ProjectConfig,
    generations::{CleanupPolicy, FileCleanupOptions},
};
use std::time::{Duration, Instant};

/// How long the last cleanup waits for readers of the project.
const PATIENCE: Duration = Duration::from_secs(10);

#[derive(Debug, Clone, Default)]
pub struct TrashCleaner;

impl TrashCleaner {
    pub fn after_command(
        &self,
        db: &Database,
        config: &ProjectConfig,
        succeeded: bool,
    ) -> Result<()> {
        let started = Instant::now();
        while !self.apply(db, config, succeeded, None)? {
            if started.elapsed() >= PATIENCE {
                // The results are complete, and nothing is lost.
                eprintln!(
                    "note: some input files are kept for now, because another command reads this project; `rnaa storage files clean --apply` removes them later"
                );
                break;
            }
            std::thread::sleep(PATIENCE / 50);
        }
        Ok(())
    }

    /// Delete the files of a run that is counted, while other runs are in work. A run
    /// that is in use is tried again at a later look.
    pub fn try_completed_run(
        &self,
        db: &Database,
        config: &ProjectConfig,
        run: &str,
    ) -> Result<bool> {
        self.apply(db, config, true, Some(run.into()))
    }

    fn apply(
        &self,
        db: &Database,
        config: &ProjectConfig,
        succeeded: bool,
        run: Option<String>,
    ) -> Result<bool> {
        if config.quant.cleanup == CleanupMode::None
            || config.quant.cleanup_on == CleanupWhen::Never
            || (config.quant.cleanup_on == CleanupWhen::Success && !succeeded)
        {
            return Ok(true);
        }
        // Files are first moved to the trash with a durable record. With no days in
        // the trash, a second pass deletes them.
        let passes: &[bool] = if config.quant.trash_days == 0 {
            &[false, true]
        } else {
            &[false]
        };
        for &purge_expired in passes {
            let options = FileCleanupOptions {
                mode: config.quant.cleanup,
                run: run.clone(),
                apply: true,
                purge_expired,
                trash_days: config.quant.trash_days,
                expected_policy: Some(CleanupPolicy::from_config(config)),
            };
            let report = match options.run {
                Some(_) => db.cleanup_idle_run(&options)?,
                None => db.cleanup_files(options)?,
            };
            if report.busy {
                return Ok(false);
            }
            if !report.errors.is_empty() {
                bail!("input cleanup held files: {}", report.errors.join("; "));
            }
        }
        Ok(true)
    }
}
