//! Shared numerical analysis retains current local metadata and independent lineage.
use crate::support;
use rnaa_core::{
    Database, ProjectConfig, ProjectPaths,
    generations::{GenerationHead, OutputGroup},
    util::compute_sha256,
};
use serde_json::Value;
use std::{fs, path::Path};
use support::native::{command, success};
use support::shared_analysis::{Worker, project};
fn head(db: &Database) -> GenerationHead {
    db.generation_head(OutputGroup::De, db.project_id())
        .unwrap()
        .unwrap()
}
fn manifest(paths: &ProjectPaths, db: &Database) -> Value {
    let current = paths.with_generation_heads(db).unwrap();
    serde_json::from_slice(
        &fs::read(
            current
                .de_project_dir(db.project_id())
                .join("deseq2_manifest.json"),
        )
        .unwrap(),
    )
    .unwrap()
}
#[test]
fn normalization_and_de_reuse_all_numerical_outputs_but_keep_current_metadata_and_lineage() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let store = root.join("shared");
    let first = root.join("first");
    let second = root.join("second");
    let (a, adb) = project(&first, &store, "producer");
    let (b, bdb) = project(&second, &store, "consumer");
    for args in [
        vec!["normalize"],
        vec!["deseq2", "--contrast", "condition", "B", "A"],
    ] {
        success(&first, &args);
        let producer = head(&adb);
        success(&second, &args);
        let consumer = head(&bdb);
        let source = manifest(&a, &adb);
        let adopted = manifest(&b, &bdb);
        assert_eq!(
            producer.request_sha256, consumer.request_sha256,
            "same science has a project-independent request"
        );
        assert_eq!(
            adopted["parameters"]["execution"], "shared_result_reuse",
            "must actually reuse, not recompute equal values"
        );
        assert_eq!(
            adopted["parameters"]["shared_result"]["generation"]["generation_id"],
            producer.generation_id
        );
        assert_ne!(source["id"], adopted["id"]);
        assert_eq!(adopted["id"], bdb.project_id());
        let source_dir = a
            .with_generation_heads(&adb)
            .unwrap()
            .de_project_dir(adb.project_id());
        let target = b
            .with_generation_heads(&bdb)
            .unwrap()
            .de_project_dir(bdb.project_id());
        let mut names = vec![
            "gene_counts.h5",
            "gene_norm_counts.h5",
            "vst.h5",
            "size_factors.h5",
        ];
        if args[0] == "deseq2" {
            names.push("de_condition_B_vs_A.h5");
        }
        for name in names {
            for (db, directory) in [(&adb, &source_dir), (&bdb, &target)] {
                let path = directory.join(name);
                let record = db
                    .list_artifacts()
                    .unwrap()
                    .into_iter()
                    .find(|r| Path::new(&r.path) == path)
                    .unwrap();
                assert!(fs::metadata(&path).unwrap().permissions().readonly());
                let blob = record
                    .shared_path
                    .as_ref()
                    .expect("analysis must own its global payload");
                assert_eq!(
                    record.blob_id.as_deref(),
                    Some(format!("sha256:{}", record.checksum).as_str())
                );
                assert_eq!(compute_sha256(Path::new(blob)).unwrap(), record.checksum);
                assert!(fs::metadata(blob).unwrap().permissions().readonly());
                #[cfg(unix)]
                {
                    use std::os::unix::fs::MetadataExt;
                    let local = fs::metadata(&path).unwrap();
                    let shared = fs::metadata(blob).unwrap();
                    assert_eq!(local.nlink(), 1);
                    assert_eq!(shared.nlink(), 1);
                    assert_ne!((local.dev(), local.ino()), (shared.dev(), shared.ino()));
                }
            }
            assert_eq!(
                compute_sha256(&source_dir.join(name)).unwrap(),
                compute_sha256(&target.join(name)).unwrap()
            );
            #[cfg(unix)]
            {
                use std::os::unix::fs::MetadataExt;
                assert_ne!(
                    fs::metadata(source_dir.join(name)).unwrap().ino(),
                    fs::metadata(target.join(name)).unwrap().ino()
                );
            }
        }
        let model: Value =
            serde_json::from_slice(&fs::read(target.join("model_design.json")).unwrap()).unwrap();
        assert_eq!(
            model["metadata"]["schema"]["columns"]["notes"]["type"],
            "ignore"
        );
        let mut table = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .from_path(target.join("sample_metadata.tsv"))
            .unwrap();
        let header = table.headers().unwrap().clone();
        let note = header.iter().position(|v| v == "notes").unwrap();
        let read = header.iter().position(|v| v == "read1_path").unwrap();
        let rows = table.records().map(Result::unwrap).collect::<Vec<_>>();
        assert_eq!(rows.len(), 8);
        for row in rows {
            assert_eq!(&row[note], "consumer");
            assert!(row[read].starts_with("/consumer/"));
        }
        assert!(
            consumer
                .payload_path
                .join("support/shared_de_source.json")
                .is_file()
        );
        assert!(
            bdb.verify_generation(OutputGroup::De, bdb.project_id())
                .unwrap()
        );
        success(&second, &args);
        assert_eq!(head(&bdb), consumer, "healthy local reuse keeps its head");
    }
    let imported = head(&bdb);
    // Scientific inputs differ for a reversed contrast; it cannot adopt B-vs-A.
    success(&second, &["deseq2", "--contrast", "condition", "A", "B"]);
    assert_ne!(
        manifest(&b, &bdb)["parameters"]["execution"],
        "shared_result_reuse"
    );
    success(&second, &["deseq2", "--contrast", "condition", "B", "A"]);
    assert_eq!(
        head(&bdb),
        imported,
        "restore the actually imported generation before removing its source"
    );
    fs::rename(&first, root.join("first-unavailable")).unwrap();
    let exported = command(&second, &["export", "--what", "de", "--require-current"]);
    assert!(
        exported.status.success(),
        "{}",
        String::from_utf8_lossy(&exported.stderr)
    );
    assert!(
        bdb.verify_generation(OutputGroup::De, bdb.project_id())
            .unwrap()
    );
}

#[test]
fn shared_analysis_producer_wait_holds_no_capacity_and_fences_cancellation_or_changed_metadata() {
    use rnaa_core::{
        fingerprint::StageRequest,
        resources::ResourcePool,
        shared_store::{SharedResultKey, SharedStore},
    };
    use std::{
        process::{Command, Stdio},
        time::{Duration, Instant},
    };
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let store_path = root.join("shared");
    let first = root.join("producer");
    let second = root.join("consumer");
    let (a, adb) = project(&first, &store_path, "producer");
    let (b, bdb) = project(&second, &store_path, "consumer");
    success(&first, &["normalize"]);
    success(&second, &["normalize", "--design", "~ 1"]);
    let previous = head(&bdb);
    let saved_sheet = fs::read(b.samplesheet_path()).unwrap();
    let source: StageRequest<Value> =
        serde_json::from_value(manifest(&a, &adb)["parameters"]["request"].clone()).unwrap();
    let key = SharedResultKey::from_request(&source).unwrap();
    let store = SharedStore::open(&store_path).unwrap();
    let pool = ResourcePool::open(&root.join("pool")).unwrap();
    for mode in ["cancel", "metadata", "success"] {
        fs::write(b.samplesheet_path(), &saved_sheet).unwrap();
        let held = store
            .claim_result_key(OutputGroup::De, &key, &bdb, Duration::ZERO)
            .unwrap();
        let stderr = root.join(format!("{mode}.stderr"));
        let command_log = b.logs_dir.join("normalize.log");
        let _ = fs::remove_file(&command_log);
        let mut worker = Worker(
            Command::new(env!("CARGO_BIN_EXE_rnaa"))
                .arg("--root")
                .arg(&second)
                .args(["normalize", "--design", "~ condition"])
                .env("RUST_LOG", "info")
                .stdout(Stdio::null())
                .stderr(Stdio::from(fs::File::create(&stderr).unwrap()))
                .spawn()
                .unwrap(),
        );
        let start = Instant::now();
        let attempt = loop {
            let log = fs::read_to_string(&command_log).unwrap_or_default();
            if log.contains("waiting for shared scientific result producer") {
                let active = bdb
                    .list_job_attempts(100)
                    .unwrap()
                    .into_iter()
                    .find(|job| {
                        job.stage == "normalize"
                            && job.state == "RUNNING"
                            && job.request_sha256.as_deref() == Some(key.digest())
                    })
                    .unwrap();
                break active.attempt_id;
            }
            assert!(
                worker.0.try_wait().unwrap().is_none(),
                "worker exited before key wait: {log}"
            );
            assert!(
                start.elapsed() < Duration::from_secs(20),
                "key wait not reached: {log}; stderr: {}",
                fs::read_to_string(&stderr).unwrap_or_default()
            );
            std::thread::sleep(Duration::from_millis(10));
        };
        assert_eq!(pool.snapshot().unwrap().cpu_threads, 0);
        assert_eq!(pool.snapshot().unwrap().memory_bytes, 0);
        assert!(pool.snapshot().unwrap().reservations.is_empty());
        assert_eq!(head(&bdb), previous);
        match mode {
            "cancel" => assert!(bdb.cancel_job(&attempt).unwrap()),
            "metadata" => fs::write(
                b.samplesheet_path(),
                String::from_utf8(saved_sheet.clone())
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
                fs::read_to_string(&stderr).unwrap()
            );
            std::thread::sleep(Duration::from_millis(10));
        };
        let log = fs::read_to_string(&stderr).unwrap();
        if mode == "success" {
            assert!(status.success(), "{log}");
            assert_eq!(
                manifest(&b, &bdb)["parameters"]["execution"],
                "shared_result_reuse"
            );
            assert_ne!(head(&bdb), previous);
        } else {
            assert!(!status.success(), "{mode} unexpectedly succeeded: {log}");
            assert_eq!(head(&bdb), previous);
        }
        assert!(pool.snapshot().unwrap().reservations.is_empty());
    }
}

#[path = "shared_analysis_integration/concurrency.rs"]
mod concurrency;
#[path = "shared_analysis_integration/failures.rs"]
mod failures;
