use super::*;
use rnaa_core::resources::ResourcePool;
use rnaa_core::shared_store::SharedStore;
use std::time::{Duration, Instant};

#[test]
fn failed_shared_publication_preserves_old_heads_and_retry_releases_all_claims() {
    let root = tempfile::tempdir().unwrap();
    let shared = root.path().join("shared");
    let a = root.path().join("a");
    let b = root.path().join("b");
    let first = prepare(&a, &shared);
    let second = prepare(&b, &shared);
    quantify(&a, "180");
    let original = head(&first);
    let previous = head(&second);
    let conn = rusqlite::Connection::open(second.path()).unwrap();
    conn.execute_batch("CREATE TRIGGER reject_shared_result BEFORE INSERT ON artifacts WHEN NEW.kind='ABUNDANCE_H5' BEGIN SELECT RAISE(ABORT,'injected shared result registration failure'); END;").unwrap();
    assert!(
        !command(&b, &["quant", "--single-fragment-length", "180"])
            .status
            .success()
    );
    assert_eq!(head(&second), previous);
    assert!(second.verify_generation_head(&previous).unwrap());
    assert_eq!(head(&first), original);
    assert!(
        ResourcePool::open(&shared.join("pool"))
            .unwrap()
            .snapshot()
            .unwrap()
            .reservations
            .is_empty()
    );
    conn.execute_batch("DROP TRIGGER reject_shared_result")
        .unwrap();
    quantify(&b, "180");
    assert_eq!(
        manifest(&second).parameters["execution"],
        "shared_result_reuse"
    );
    assert!(second.verify_generation_head(&head(&second)).unwrap());
    let store = SharedStore::open(&shared).unwrap();
    assert!(
        store
            .gc(rnaa_core::shared_store::GcOptions {
                apply: true,
                purge_expired: false,
                trash_days: 7
            })
            .unwrap()
            .errors
            .is_empty()
    );
}

struct Worker(std::process::Child);
impl Drop for Worker {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}

#[test]
fn cancelled_cli_request_wait_holds_no_capacity_and_preserves_the_old_result() {
    use std::process::{Command, Stdio};
    let root = tempfile::tempdir().unwrap();
    let shared = root.path().join("shared");
    let a = root.path().join("a");
    let b = root.path().join("b");
    let first = prepare(&a, &shared);
    let second = prepare(&b, &shared);
    quantify(&a, "180");
    let original = head(&first);
    let previous = head(&second);
    let request = first
        .scientific_request(&original.request_sha256)
        .unwrap()
        .unwrap();
    let store = SharedStore::open(&shared).unwrap();
    let held = store
        .claim_result(OutputGroup::Quant, &request, &first, Duration::ZERO)
        .unwrap();
    let stderr = b.join("waiting.stderr");
    let mut worker = Worker(
        Command::new(env!("CARGO_BIN_EXE_rnaa"))
            .arg("--root")
            .arg(&b)
            .args(["quant", "--single-fragment-length", "180"])
            .env("RUST_LOG", "info")
            .stdout(Stdio::null())
            .stderr(Stdio::from(fs::File::create(&stderr).unwrap()))
            .spawn()
            .unwrap(),
    );
    let started = Instant::now();
    let attempt = loop {
        assert!(
            worker.0.try_wait().unwrap().is_none(),
            "{}",
            fs::read_to_string(&stderr).unwrap()
        );
        let logs = fs::read_to_string(b.join("logs/quant.log")).unwrap_or_default();
        let job = second
            .list_job_attempts(100)
            .unwrap()
            .into_iter()
            .find(|j| {
                j.stage == "quant"
                    && j.state == "RUNNING"
                    && j.request_sha256.as_deref() == Some(&original.request_sha256)
            });
        if logs.contains("waiting for shared scientific result producer")
            && let Some(job) = job
        {
            break job.attempt_id;
        }
        assert!(
            started.elapsed() < Duration::from_secs(15),
            "CLI did not reach shared request wait: {logs}"
        );
        std::thread::sleep(Duration::from_millis(10));
    };
    let pool = ResourcePool::open(&shared.join("pool")).unwrap();
    assert!(pool.snapshot().unwrap().reservations.is_empty());
    assert!(second.cancel_job(&attempt).unwrap());
    let started = Instant::now();
    loop {
        if let Some(status) = worker.0.try_wait().unwrap() {
            assert!(!status.success());
            break;
        }
        assert!(
            started.elapsed() < Duration::from_secs(5),
            "cancelled request wait did not stop"
        );
        std::thread::sleep(Duration::from_millis(10));
    }
    assert_eq!(head(&second), previous);
    assert!(pool.snapshot().unwrap().reservations.is_empty());
    drop(held);
    quantify(&b, "180");
    assert_eq!(
        manifest(&second).parameters["execution"],
        "shared_result_reuse"
    );
    assert!(second.verify_generation_head(&head(&second)).unwrap());
}
