use super::*;
#[test]
fn competing_projects_fit_once_and_publish_independent_complete_analysis_generations() {
    use std::{
        process::{Command, Stdio},
        time::{Duration, Instant},
    };
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let store = root.join("shared");
    let ar = root.join("a");
    let br = root.join("b");
    let (a, adb) = project(&ar, &store, "producer");
    let (b, bdb) = project(&br, &store, "consumer");
    for paths in [&a, &b] {
        let mut config = ProjectConfig::load(&paths.config_path).unwrap();
        config.resources.cpu_threads = 2;
        config.resources.memory_mb = 1024;
        config.save(&paths.config_path).unwrap();
    }
    let spawn = |root: &Path| {
        Worker(
            Command::new(env!("CARGO_BIN_EXE_rnaa"))
                .arg("--root")
                .arg(root)
                .arg("normalize")
                .stdout(Stdio::null())
                .stderr(Stdio::from(
                    fs::File::create(root.join("worker.stderr")).unwrap(),
                ))
                .spawn()
                .unwrap(),
        )
    };
    let mut workers = [spawn(&ar), spawn(&br)];
    let started = Instant::now();
    let mut done = [false; 2];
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
            started.elapsed() < Duration::from_secs(30),
            "competing analysis workers did not finish"
        );
        std::thread::sleep(Duration::from_millis(10));
    }
    let ah = head(&adb);
    let bh = head(&bdb);
    assert_eq!(ah.request_sha256, bh.request_sha256);
    let av = manifest(&a, &adb);
    let bv = manifest(&b, &bdb);
    let shared = [&av, &bv]
        .iter()
        .filter(|v| v["parameters"]["execution"] == "shared_result_reuse")
        .count();
    assert_eq!(shared, 1, "exactly one native fit and one complete reuse");
    let (copied, native) = if av["parameters"]["execution"] == "shared_result_reuse" {
        (&av, &bh)
    } else {
        (&bv, &ah)
    };
    assert_eq!(
        copied["parameters"]["shared_result"]["generation"]["generation_id"],
        native.generation_id
    );
    for (paths, db) in [(&a, &adb), (&b, &bdb)] {
        assert!(
            db.verify_generation(OutputGroup::De, db.project_id())
                .unwrap()
        );
        assert!(
            paths
                .with_generation_heads(db)
                .unwrap()
                .de_project_dir(db.project_id())
                .join("size_factors.h5")
                .is_file()
        );
    }
    assert!(
        rnaa_core::resources::ResourcePool::open(&root.join("pool"))
            .unwrap()
            .snapshot()
            .unwrap()
            .reservations
            .is_empty()
    );
}
