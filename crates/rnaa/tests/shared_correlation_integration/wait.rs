use super::*;
use rnaa_core::{
    fingerprint::StageRequest,
    shared_store::{SharedResultKey, SharedStore},
};
use std::{
    process::{Command, Stdio},
    time::{Duration, Instant},
};
use support::shared_analysis::Worker;
#[test]
fn correlation_producer_wait_retains_no_capacity_and_fences_cancellation_or_metadata_changes() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let store_root = root.join("shared");
    let ar = root.join("producer");
    let br = root.join("consumer");
    let (a, adb) = project(&ar, &store_root, "producer");
    let (b, bdb) = project(&br, &store_root, "consumer");
    for dir in [&ar, &br] {
        success(dir, &["normalize"]);
    }
    let args = ["corr", "--adjust", "none", "--out", "edges:topk=5"];
    success(&ar, &args);
    success(&br, &["corr", "--adjust", "none", "--out", "edges:topk=3"]);
    let previous = head(&bdb);
    let request: StageRequest<Value> =
        serde_json::from_value(manifest(&a, &adb)["parameters"]["request"].clone()).unwrap();
    let key = SharedResultKey::from_request(&request).unwrap();
    drop(request);
    let store = SharedStore::open(&store_root).unwrap();
    let pool = rnaa_core::resources::ResourcePool::open(&root.join("pool")).unwrap();
    let saved = fs::read(b.samplesheet_path()).unwrap();
    let log = br.join("logs/corr.log");
    for mode in ["cancel", "metadata", "success"] {
        fs::write(b.samplesheet_path(), &saved).unwrap();
        fs::write(&log, "").unwrap();
        let held = store
            .claim_result_key(OutputGroup::Corr, &key, &bdb, Duration::ZERO)
            .unwrap();
        let stderr = br.join("waiting.stderr");
        let mut worker = Worker(
            Command::new(env!("CARGO_BIN_EXE_rnaa"))
                .arg("--root")
                .arg(&br)
                .args(args)
                .env("RUST_LOG", "info")
                .stdout(Stdio::null())
                .stderr(Stdio::from(fs::File::create(&stderr).unwrap()))
                .spawn()
                .unwrap(),
        );
        let start = Instant::now();
        let attempt = loop {
            let messages = fs::read_to_string(&log).unwrap_or_default();
            if messages.contains("waiting for shared scientific result producer") {
                break bdb
                    .list_job_attempts(100)
                    .unwrap()
                    .into_iter()
                    .find(|job| {
                        job.stage == "corr"
                            && job.state == "RUNNING"
                            && job.request_sha256.as_deref() == Some(key.digest())
                    })
                    .unwrap()
                    .attempt_id;
            }
            assert!(
                worker.0.try_wait().unwrap().is_none(),
                "worker exited before wait: {}",
                fs::read_to_string(&stderr).unwrap_or_default()
            );
            assert!(
                start.elapsed() < Duration::from_secs(20),
                "producer wait not reached: {messages}"
            );
            std::thread::sleep(Duration::from_millis(10));
        };
        let snapshot = pool.snapshot().unwrap();
        assert_eq!(snapshot.cpu_threads, 0);
        assert_eq!(snapshot.memory_bytes, 0);
        assert!(snapshot.reservations.is_empty());
        assert_eq!(head(&bdb), previous);
        match mode {
            "cancel" => assert!(bdb.cancel_job(&attempt).unwrap()),
            "metadata" => fs::write(
                b.samplesheet_path(),
                String::from_utf8(saved.clone())
                    .unwrap()
                    .replace("consumer", "modified"),
            )
            .unwrap(),
            _ => {}
        }
        drop(held);
        let start = Instant::now();
        let status = loop {
            if let Some(status) = worker.0.try_wait().unwrap() {
                break status;
            }
            assert!(
                start.elapsed() < Duration::from_secs(15),
                "worker did not stop: {}",
                fs::read_to_string(&stderr).unwrap_or_default()
            );
            std::thread::sleep(Duration::from_millis(10));
        };
        if mode == "success" {
            assert!(status.success(), "{}", fs::read_to_string(&stderr).unwrap());
            assert_ne!(head(&bdb), previous);
            assert_eq!(
                manifest(&b, &bdb)["parameters"]["execution"],
                "shared_result_reuse"
            );
        } else {
            assert!(!status.success(), "{mode} unexpectedly published");
            assert_eq!(head(&bdb), previous);
        }
        assert!(pool.snapshot().unwrap().reservations.is_empty());
    }
}
