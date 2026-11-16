//! Actual source-free capacity waits, with private temp and project directory
//! substitutions. Neither replacement may receive payloads or catalog writes.
use super::*;
use rnaa_core::resources::{ExecutionResources, ReservationOwner, ResourceRequest};
use std::{
    path::PathBuf,
    process::Stdio,
    time::{Duration, Instant},
};
struct Worker(std::process::Child);
impl Drop for Worker {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}
struct Restore {
    root: PathBuf,
    saved: PathBuf,
}
impl Drop for Restore {
    fn drop(&mut self) {
        let _ = fs::remove_dir(&self.root);
        let _ = fs::rename(&self.saved, &self.root);
    }
}

#[test]
fn directory_substitution_during_capacity_wait_never_uses_replacement_destinations() -> Result<()> {
    for project in [false, true] {
        let f = fixture(false)?;
        let external = tempfile::tempdir()?;
        let path = ProjectPaths::new(f.root.path()).config_path;
        let mut config = ProjectConfig::load(&path)?;
        config.resources.pool_root = external.path().join("pool").display().to_string();
        config.save(&path)?;
        let resources = ExecutionResources::open(
            &config.resources,
            ReservationOwner {
                project_root: fs::canonicalize(f.root.path())?,
                attempt_id: "block-compute".into(),
                stage: "observer".into(),
                run_accession: None,
            },
        )?;
        let held = resources.reserve(
            "cpu",
            ResourceRequest {
                cpu_threads: 2,
                ..Default::default()
            },
            &|| Ok(()),
        )?;
        let a = external.path().join("scratch-a");
        let b = external.path().join("scratch-b");
        let alias = external.path().join("scratch");
        fs::create_dir(&a)?;
        fs::create_dir(&b)?;
        #[cfg(unix)]
        std::os::unix::fs::symlink(&a, &alias)?;
        let before = fs::read(f.db.path())?;
        let stderr = external.path().join("stderr");
        let mut worker = Worker(
            Command::new(env!("CARGO_BIN_EXE_rnaa"))
                .arg("--root")
                .arg(f.root.path())
                .args(["storage", "migrate-formats", "--apply"])
                .env("TMPDIR", &alias)
                .stdout(Stdio::null())
                .stderr(fs::File::create(&stderr)?)
                .spawn()?,
        );
        let start = Instant::now();
        loop {
            let snapshot = resources.pool().snapshot()?;
            if fs::read_to_string(&stderr)?.contains("waiting for format migration")
                && let Some(waiter) = snapshot
                    .reservations
                    .iter()
                    .find(|r| r.owner.stage.starts_with("format_migration."))
            {
                assert_eq!(waiter.requested.cpu_threads, 0);
                assert!(waiter.requested.memory_bytes < 4 * 1024 * 1024);
                break;
            }
            assert!(
                worker.0.try_wait()?.is_none(),
                "worker exited before capacity wait"
            );
            assert!(
                start.elapsed() < Duration::from_secs(20),
                "worker did not reach capacity wait"
            );
            std::thread::sleep(Duration::from_millis(10));
        }
        let restore = if project {
            let saved = external.path().join("saved-project");
            fs::rename(f.root.path(), &saved)?;
            fs::create_dir(f.root.path())?;
            Some(Restore {
                root: f.root.path().into(),
                saved,
            })
        } else {
            fs::remove_file(&alias)?;
            #[cfg(unix)]
            std::os::unix::fs::symlink(&b, &alias)?;
            None
        };
        drop(held);
        assert!(!worker.0.wait()?.success());
        let detail = fs::read_to_string(&stderr)?;
        assert!(
            detail.contains("destination changed"),
            "project substitution={project}: {detail}"
        );
        assert_eq!(fs::read_dir(&a)?.count(), 0);
        assert_eq!(fs::read_dir(&b)?.count(), 0);
        if project {
            assert_eq!(fs::read_dir(f.root.path())?.count(), 0);
        }
        drop(restore);
        assert_eq!(fs::read(f.db.path())?, before);
        assert!(local_rows(&f.db)?.is_empty());
        assert_eq!(resources.pool().snapshot()?.memory_bytes, 0);
        assert!(f.db.verify_generation_head(&f.head)?);
    }
    Ok(())
}
