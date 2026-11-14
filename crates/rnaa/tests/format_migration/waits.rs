//! Actual child processes, kernel locks and pool observations. A process killed
//! at an intent-backed blob wait must resume the same conversion operations.
use super::*;
use std::{
    process::{Child, Stdio},
    time::{Duration, Instant},
};
struct Worker(Child);
impl Drop for Worker {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}

#[test]
fn sharing_wait_releases_compute_and_cancel_kill_or_changed_source_remain_recoverable() -> Result<()>
{
    for outcome in ["release", "cancel", "kill", "source"] {
        let f = fixture(false)?;
        let initial = report(f.root.path(), &["--apply"])?;
        let first = conversions(&initial)[0];
        let operation = first["operation_id"].as_str().unwrap();
        let conn = Connection::open(f.db.path())?;
        let encoded: String = conn.query_row(
            "SELECT descriptor_json FROM generation_representations WHERE operation_id=?1",
            [operation],
            |r| r.get(0),
        )?;
        let descriptor: Value = serde_json::from_str(&encoded)?;
        let checksum = descriptor["conversion"]["derived"]["checksum"]
            .as_str()
            .unwrap();
        let identities = local_rows(&f.db)?;
        let shared = f.root.path().join("shared");
        let store = rnaa_core::shared_store::SharedStore::open(&shared)?;
        let lock = fs::OpenOptions::new()
            .read(true)
            .write(true)
            .create_new(true)
            .open(store.root().join(".locks").join(format!("{checksum}.lock")))?;
        lock.try_lock()?;
        let mut child = Worker(
            Command::new(env!("CARGO_BIN_EXE_rnaa"))
                .arg("--root")
                .arg(f.root.path())
                .args(["storage", "migrate-formats", "--apply", "--shared-root"])
                .arg(&shared)
                .stdout(Stdio::null())
                .stderr(Stdio::null())
                .spawn()?,
        );
        let resources = producer::resources(f.root.path())?;
        let start = Instant::now();
        loop {
            let snapshot = resources.pool().snapshot()?;
            if snapshot
                .reservations
                .iter()
                .any(|r| r.owner.stage == "representation_share.blob-wait")
            {
                assert_eq!(snapshot.cpu_threads, 0, "{outcome}");
                assert!(
                    snapshot.memory_bytes < 4 * 1024 * 1024,
                    "full metadata survived the wait"
                );
                assert!(
                    snapshot.reservations.iter().all(|r| r
                        .requested
                        .disks
                        .iter()
                        .all(|d| d.bytes <= 64 * 1024))
                );
                break;
            }
            assert!(
                child.0.try_wait()?.is_none(),
                "migration exited before its real sharing wait: {outcome}"
            );
            assert!(
                start.elapsed() < Duration::from_secs(20),
                "sharing never reached its real bounded wait: {outcome}"
            );
            std::thread::sleep(Duration::from_millis(10));
        }
        assert_eq!(
            conn.query_row(
                "SELECT state FROM generation_shared_representations WHERE operation_id=?1",
                [operation],
                |r| r.get::<_, String>(0)
            )?,
            "PREPARED"
        );
        let source = Path::new(first["original"]["path"].as_str().unwrap());
        let original = fs::read(source)?;
        match outcome {
            "cancel" => {
                assert_eq!(
                    unsafe { libc::kill(child.0.id() as libc::pid_t, libc::SIGTERM) },
                    0
                );
            }
            "kill" => child.0.kill()?,
            "source" => {
                let mut changed = original.clone();
                changed[0] ^= 1;
                fs::write(source, changed)?;
            }
            _ => {}
        }
        if outcome == "release" || outcome == "source" {
            drop(lock);
        } else {
            assert!(
                !child.0.wait()?.success(),
                "cancelled or killed migration succeeded"
            );
            drop(lock);
        }
        if outcome == "release" || outcome == "source" {
            assert_eq!(child.0.wait()?.success(), outcome == "release");
        }
        assert_eq!(resources.pool().snapshot()?.memory_bytes, 0);
        assert_eq!(local_rows(&f.db)?, identities);
        if outcome == "source" {
            assert!(!f.db.verify_generation_head(&f.head)?);
            fs::write(source, original)?;
        }
        let resumed = report(
            f.root.path(),
            &["--apply", "--shared-root", shared.to_str().unwrap()],
        )?;
        assert_eq!(conversions(&resumed)[0]["operation_id"], operation);
        assert_eq!(local_rows(&f.db)?, identities);
        assert!(f.db.verify_generation_head(&f.head)?);
        assert_eq!(conn.query_row("SELECT COUNT(*) FROM events WHERE stage='representations' AND message='project representation sharing committed'",[],|r|r.get::<_,i64>(0))?,2);
        assert_eq!(resources.pool().snapshot()?.cpu_threads, 0);
    }
    Ok(())
}
