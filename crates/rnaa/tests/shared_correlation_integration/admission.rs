//! Different request keys must not each retain a source while waiting for memory.
use super::*;
use crate::support::commands::corr_unadjusted;
use crate::support::project::edit_project_config;
use crate::support::worker::assert_no_reservations;
use rnaa_storage::{
    ProjectConfig,
    fingerprint::StageRequest,
    resources::{Admission, ExecutionResources, ReservationOwner, ResourceRequest},
    shared_store::{SharedResultKey, SharedStore},
};
use std::time::Duration;
use support::worker::ObservedWorker;

fn args(mode: &str) -> [&str; 7] {
    corr_unadjusted("topvar:100", mode)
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
    for paths in [&a, &b] {
        edit_project_config(paths, |config| {
            config.resources.wait_seconds = 10;
            config.resources.memory_mb = 256;
        });
    }
    let store = SharedStore::open(&store_root).unwrap();
    let gates = [
        store
            .claim_result_key(
                OutputGroup::Corr,
                &keys[0],
                &adb,
                Duration::ZERO,
                &rnaa_storage::Fence::never(),
                None,
            )
            .unwrap(),
        store
            .claim_result_key(
                OutputGroup::Corr,
                &keys[1],
                &bdb,
                Duration::ZERO,
                &rnaa_storage::Fence::never(),
                None,
            )
            .unwrap(),
    ];
    let config = ProjectConfig::load(&a.config_path).unwrap();
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner::new(
            fs::canonicalize(&ar).unwrap(),
            "test",
            "controlled-planner",
            None,
        ),
    )
    .unwrap();
    let retained = gates
        .iter()
        .map(|gate| {
            let source = gate
                .find(
                    &adb,
                    &resources,
                    0,
                    &rnaa_storage::Fence::never(),
                    |source| Ok(Some(source)),
                    None,
                )
                .unwrap()
                .unwrap();
            source.retained_memory_bytes()
        })
        .collect::<Vec<_>>();
    // Each correlation copy needs at least 128 MiB for its request and workspace.
    // Retaining both sources would leave too little capacity even for that minimum.
    assert!(
        retained.iter().sum::<u64>() + 128 * 1024 * 1024 > resources.limits().memory_bytes,
        "the pool must expose retained-reader fragmentation: {retained:?}"
    );
    assert_no_reservations(resources.pool());
    let roots = [&ar, &br];
    let observed = [(&ar, "dense"), (&br, "edges:topk=5")].map(|(root, mode)| {
        ObservedWorker::start(
            root,
            "worker",
            support::commands::root_command(root).args(args(mode)),
            &[
                &["waiting for shared scientific result producer"],
                &[
                    "corr.shared_result.inspect",
                    "waiting for shared resource bundle",
                ],
            ],
        )
    });
    for worker in &observed {
        worker.wait(Duration::from_secs(20), "correlation producer wait");
    }
    assert_no_reservations(resources.pool());
    let blocker = match resources
        .try_reserve("cpu-blocker", ResourceRequest::compute(1, 0))
        .unwrap()
    {
        Admission::Granted(held) => held,
        Admission::Wait(_) => panic!("unexpected CPU contention"),
    };
    drop(gates);
    for worker in &observed {
        worker.wait(
            Duration::from_secs(10),
            "correlation source inspection wait",
        );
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
    crate::support::worker::finish_workers(
        &mut observed.map(|worker| worker.process),
        roots.map(|root| root.as_path()),
        Duration::from_secs(30),
        "different correlation requests",
    );
    for ((paths, db), original) in [(&a, &adb), (&b, &bdb)].into_iter().zip([first, second]) {
        support::shared_analysis::assert_reused_from(&manifest(paths, db), &original);
        assert!(
            db.verify_generation(OutputGroup::Corr, db.project_id())
                .unwrap()
        );
    }
    assert_no_reservations(resources.pool());
}
