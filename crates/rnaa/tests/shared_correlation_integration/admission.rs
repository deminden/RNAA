//! Different request keys must not each retain a source while waiting for memory.
use super::*;
use rnaa_core::{
    ArtifactKind, ArtifactRecord, ManifestArtifact, ProjectConfig,
    fingerprint::StageRequest,
    generations::Generation,
    jobs::{JobLease, JobOutcome},
    resources::{Admission, ExecutionResources, ReservationOwner, ResourceRequest},
    shared_store::{SharedResultKey, SharedStore},
    util::now_rfc3339,
};
use std::{
    collections::BTreeMap,
    process::{Command, Stdio},
    time::{Duration, Instant},
};
use support::shared_analysis::Worker;

fn args(mode: &str) -> [&str; 7] {
    [
        "corr",
        "--adjust",
        "none",
        "--geneset",
        "topvar:100",
        "--out",
        mode,
    ]
}
fn retained_history(db: &Database) {
    // Unrelated, valid sealed history exercises the real source-catalog budget.
    // Its refs subject is the project UUID, distinct from the native reference ID.
    for n in 0..9 {
        let mut lease = JobLease::try_acquire_reference(db, db.project_id())
            .unwrap()
            .unwrap();
        let owned = lease.database();
        let request = StageRequest {
            schema_version: 1,
            stage: "refs".into(),
            algorithm_version: 1,
            engines: BTreeMap::new(),
            parameters: serde_json::json!({"history":n}),
            inputs: vec![],
            dependencies: BTreeMap::new(),
        };
        owned.set_job_request(&request.digest().unwrap()).unwrap();
        let mut generation = Generation::begin(&owned, OutputGroup::Refs, "refs").unwrap();
        let file = generation.head().payload_path.join("history.json");
        fs::write(
            &file,
            serde_json::to_vec(&serde_json::json!({"note":"x".repeat(128*1024)})).unwrap(),
        )
        .unwrap();
        let witness = ManifestArtifact::snapshot("HISTORY", &file).unwrap();
        let records = [ArtifactRecord {
            project_id: db.project_id().into(),
            run_accession: None,
            kind: ArtifactKind::Manifest,
            path: witness.path,
            blob_id: None,
            shared_path: None,
            checksum_type: witness.checksum_type,
            checksum: witness.checksum,
            bytes: witness.bytes,
            created_at: now_rfc3339(),
        }];
        generation.seal_request(&[file], &request, &[]).unwrap();
        generation.commit(&records, |_| Ok(())).unwrap();
        lease.finish(JobOutcome::Succeeded, None).unwrap();
    }
}
#[test]
fn different_correlation_requests_release_source_metadata_before_shared_capacity_waits() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let store_root = root.join("shared");
    let pr = root.join("producer");
    let ar = root.join("a");
    let br = root.join("b");
    let (p, pdb) = project(&pr, &store_root, "producer");
    let (a, adb) = project(&ar, &store_root, "consumer");
    let (b, bdb) = project(&br, &store_root, "consumer");
    for dir in [&pr, &ar, &br] {
        success(dir, &["normalize"]);
    }
    success(&pr, &args("dense"));
    let first = head(&pdb);
    let first_request: StageRequest<Value> =
        serde_json::from_value(manifest(&p, &pdb)["parameters"]["request"].clone()).unwrap();
    success(&pr, &args("edges:topk=5"));
    let second = head(&pdb);
    let second_request: StageRequest<Value> =
        serde_json::from_value(manifest(&p, &pdb)["parameters"]["request"].clone()).unwrap();
    let keys = [
        SharedResultKey::from_request(&first_request).unwrap(),
        SharedResultKey::from_request(&second_request).unwrap(),
    ];
    assert_ne!(keys[0], keys[1]);
    retained_history(&pdb);
    for paths in [&a, &b] {
        let mut config = ProjectConfig::load(&paths.config_path).unwrap();
        config.resources.wait_seconds = 10;
        config.save(&paths.config_path).unwrap();
    }
    let store = SharedStore::open(&store_root).unwrap();
    let gates = [
        store
            .claim_result_key(OutputGroup::Corr, &keys[0], &adb, Duration::ZERO)
            .unwrap(),
        store
            .claim_result_key(OutputGroup::Corr, &keys[1], &bdb, Duration::ZERO)
            .unwrap(),
    ];
    let config = ProjectConfig::load(&a.config_path).unwrap();
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner {
            project_root: fs::canonicalize(&ar).unwrap(),
            attempt_id: "controlled-planner".into(),
            stage: "test".into(),
            run_accession: None,
        },
    )
    .unwrap();
    let retained = gates
        .iter()
        .map(|gate| {
            let source = gate.find(&adb, &resources).unwrap().unwrap();
            source.retained_memory_bytes()
        })
        .collect::<Vec<_>>();
    // Every correlation copy has at least64MiB request decode +64MiB workspace.
    // Retaining both sources would leave too little capacity even for that minimum.
    assert!(
        retained.iter().sum::<u64>() + 128 * 1024 * 1024 > resources.limits().memory_bytes,
        "history must exercise real retained-reader fragmentation: {retained:?}"
    );
    assert!(resources.pool().snapshot().unwrap().reservations.is_empty());
    let roots = [&ar, &br];
    let modes = ["dense", "edges:topk=5"];
    let mut workers = roots
        .iter()
        .zip(modes)
        .map(|(root, mode)| {
            Worker(
                Command::new(env!("CARGO_BIN_EXE_rnaa"))
                    .arg("--root")
                    .arg(root)
                    .args(args(mode))
                    .env("RUST_LOG", "info")
                    .stdout(Stdio::null())
                    .stderr(Stdio::from(
                        fs::File::create(root.join("worker.stderr")).unwrap(),
                    ))
                    .spawn()
                    .unwrap(),
            )
        })
        .collect::<Vec<_>>();
    let start = Instant::now();
    loop {
        if roots.iter().all(|root| {
            fs::read_to_string(root.join("logs/corr.log"))
                .unwrap_or_default()
                .contains("waiting for shared scientific result producer")
        }) {
            break;
        }
        assert!(
            workers
                .iter_mut()
                .all(|worker| worker.0.try_wait().unwrap().is_none())
        );
        assert!(
            start.elapsed() < Duration::from_secs(20),
            "consumers did not reach producer waits"
        );
        std::thread::sleep(Duration::from_millis(10));
    }
    assert!(resources.pool().snapshot().unwrap().reservations.is_empty());
    let blocker = match resources
        .try_reserve(
            "cpu-blocker",
            ResourceRequest {
                cpu_threads: 1,
                ..Default::default()
            },
        )
        .unwrap()
    {
        Admission::Granted(held) => held,
        Admission::Wait(_) => panic!("unexpected CPU contention"),
    };
    drop(gates);
    let start = Instant::now();
    loop {
        if roots.iter().all(|root| {
            let log = fs::read_to_string(root.join("logs/corr.log")).unwrap_or_default();
            log.contains("corr.shared_result.inspect")
                && log.contains("waiting for shared resource capacity")
        }) {
            break;
        }
        assert!(
            workers
                .iter_mut()
                .all(|worker| worker.0.try_wait().unwrap().is_none())
        );
        assert!(
            start.elapsed() < Duration::from_secs(10),
            "consumers did not reach source inspection waits"
        );
        std::thread::sleep(Duration::from_millis(10));
    }
    let snapshot = resources.pool().snapshot().unwrap();
    assert_eq!(
        snapshot.reservations.len(),
        1,
        "only the external blocker may remain"
    );
    assert_eq!(
        snapshot.memory_bytes, 0,
        "source metadata must not be a retained prefix"
    );
    drop(blocker);
    let start = Instant::now();
    let mut done = [false; 2];
    while !done.iter().all(|v| *v) {
        for (index, worker) in workers.iter_mut().enumerate() {
            if !done[index]
                && let Some(status) = worker.0.try_wait().unwrap()
            {
                assert!(
                    status.success(),
                    "{}",
                    fs::read_to_string(roots[index].join("worker.stderr")).unwrap()
                );
                done[index] = true;
            }
        }
        assert!(
            start.elapsed() < Duration::from_secs(30),
            "different requests did not finish"
        );
        std::thread::sleep(Duration::from_millis(10));
    }
    for ((paths, db), original) in [(&a, &adb), (&b, &bdb)].into_iter().zip([first, second]) {
        let local = manifest(paths, db);
        assert_eq!(local["parameters"]["execution"], "shared_result_reuse");
        assert_eq!(
            local["parameters"]["shared_result"]["generation"]["generation_id"],
            original.generation_id
        );
        assert!(
            db.verify_generation(OutputGroup::Corr, db.project_id())
                .unwrap()
        );
    }
    assert!(resources.pool().snapshot().unwrap().reservations.is_empty());
}
