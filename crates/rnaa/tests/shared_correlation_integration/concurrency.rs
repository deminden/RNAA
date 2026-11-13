use super::*;
use std::{
    process::{Command, Stdio},
    time::{Duration, Instant},
};
use support::shared_analysis::Worker;
#[test]
fn concurrent_correlation_projects_compute_one_network_and_publish_complete_local_results() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let store = root.join("shared");
    let ar = root.join("a");
    let br = root.join("b");
    let (a, adb) = project(&ar, &store, "producer");
    let (b, bdb) = project(&br, &store, "consumer");
    for (dir, paths) in [(&ar, &a), (&br, &b)] {
        let mut config = rnaa_core::ProjectConfig::load(&paths.config_path).unwrap();
        config.resources.cpu_threads = 2;
        config.resources.memory_mb = 1024;
        config.save(&paths.config_path).unwrap();
        success(dir, &["normalize"]);
    }
    let spawn = |root: &Path| {
        Worker(
            Command::new(env!("CARGO_BIN_EXE_rnaa"))
                .arg("--root")
                .arg(root)
                .args(["corr", "--adjust", "none", "--out", "dense"])
                .stdout(Stdio::null())
                .stderr(Stdio::from(
                    fs::File::create(root.join("worker.stderr")).unwrap(),
                ))
                .spawn()
                .unwrap(),
        )
    };
    let mut workers = [spawn(&ar), spawn(&br)];
    let mut done = [false; 2];
    let start = Instant::now();
    while !done.iter().all(|v| *v) {
        for (index, worker) in workers.iter_mut().enumerate() {
            if !done[index]
                && let Some(status) = worker.0.try_wait().unwrap()
            {
                assert!(
                    status.success(),
                    "{}",
                    fs::read_to_string([&ar, &br][index].join("worker.stderr")).unwrap()
                );
                done[index] = true;
            }
        }
        assert!(
            start.elapsed() < Duration::from_secs(30),
            "correlation workers did not finish"
        );
        std::thread::sleep(Duration::from_millis(10));
    }
    let ah = head(&adb);
    let bh = head(&bdb);
    assert_eq!(ah.request_sha256, bh.request_sha256);
    let av = manifest(&a, &adb);
    let bv = manifest(&b, &bdb);
    assert_eq!(
        [&av, &bv]
            .iter()
            .filter(|v| v["parameters"]["execution"] == "shared_result_reuse")
            .count(),
        1
    );
    let (reused, native) = if av["parameters"]["execution"] == "shared_result_reuse" {
        (&av, &bh)
    } else {
        (&bv, &ah)
    };
    assert_eq!(
        reused["parameters"]["shared_result"]["generation"]["generation_id"],
        native.generation_id
    );
    let outputs = [(&a, &adb), (&b, &bdb)].map(|(paths, db)| {
        assert!(
            db.verify_generation(OutputGroup::Corr, db.project_id())
                .unwrap()
        );
        paths
            .with_generation_heads(db)
            .unwrap()
            .corr_project_dir(db.project_id())
            .join("corr_dense.h5")
    });
    assert_eq!(
        compute_sha256(&outputs[0]).unwrap(),
        compute_sha256(&outputs[1]).unwrap()
    );
    assert!(
        rnaa_core::resources::ResourcePool::open(&root.join("pool"))
            .unwrap()
            .snapshot()
            .unwrap()
            .reservations
            .is_empty()
    );
}
