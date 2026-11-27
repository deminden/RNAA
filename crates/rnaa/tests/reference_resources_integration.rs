//! Reference admission and planning cancellation in real CLI processes.
use crate::support::commands;
use crate::support::worker::assert_no_reservations;
use rnaa_storage::{
    Database, ProjectConfig, ProjectPaths, generations::OutputGroup, resources::ResourcePool,
};
use std::{fs, io::Write, path::Path, time::Duration};
fn sort_files(paths: &ProjectPaths) -> Vec<std::path::PathBuf> {
    let mut stack = vec![paths.generations_dir.clone()];
    let mut found = Vec::new();
    while let Some(directory) = stack.pop() {
        let Ok(entries) = fs::read_dir(directory) else {
            continue;
        };
        for entry in entries.flatten() {
            let path = entry.path();
            if entry.file_type().is_ok_and(|t| t.is_dir()) {
                stack.push(path);
            } else if path.extension().is_some_and(|e| e == "keys") && path.is_file() {
                found.push(path);
            }
        }
    }
    found
}
use crate::support::worker::{ObservedWorker, block_single_cpu, cancel_waiting_peer};
fn setup(root: &Path, pool: &Path) -> (ProjectPaths, Database) {
    let crate::support::project::TestProject {
        paths,
        db,
        mut config,
    } = crate::support::project::TestProject::new(root);
    crate::support::project::write_reference_sources(
        root,
        &mut config,
        &format!(">tx1\n{}\n", "ACGT".repeat(150)),
        "chr1\ttest\ttranscript\t1\t600\t.\t+\t.\tgene_id \"G1\"; transcript_id \"tx1\";\n",
    );
    config.refs.index_threads = 8;
    config.resources = crate::support::worker::test_resources(pool, 1, 256, 15);
    crate::support::project::save_config(&paths, &db, &config);
    (paths, db)
}
fn prepare_command(root: &Path) -> std::process::Command {
    let scratch = root.join("scratch");
    fs::create_dir_all(&scratch).unwrap();
    let mut command = commands::root_command(root);
    command.args(["refs", "prepare"]).env("TMPDIR", scratch);
    command
}
fn observe_planner(root: &Path, message: &str) -> ObservedWorker {
    let mut command = prepare_command(root);
    command.env("RUST_LOG", "info,rnaa_ingest::refs::planning::unique=debug");
    let worker = ObservedWorker::start(root, "worker", &mut command, &[&[message]]);
    worker.wait(Duration::from_secs(15), message);
    worker
}
fn attempt(db: &Database) -> Option<String> {
    crate::support::catalog::running_attempt_id(db, "refs")
}
fn large_source(root: &Path) {
    let mut file = std::io::BufWriter::new(fs::File::create(root.join("source.fa")).unwrap());
    writeln!(file, ">tx1").unwrap();
    let mut random = 59_u64;
    let mut chunk = vec![0_u8; 60000];
    for _ in 0..300 {
        for byte in &mut chunk {
            random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
            *byte = b"ACGT"[((random >> 32) & 3) as usize];
        }
        file.write_all(&chunk).unwrap();
        file.write_all(b"\n").unwrap();
    }
    file.flush().unwrap();
    drop(file);
}
#[test]
fn independent_reference_commands_wait_without_claims_and_cancellation_does_not_block_survivor() {
    let root = tempfile::tempdir().unwrap();
    let a = root.path().join("a");
    let b = root.path().join("b");
    fs::create_dir_all(&a).unwrap();
    fs::create_dir_all(&b).unwrap();
    let pool_root = root.path().join("pool");
    let (pa, da) = setup(&a, &pool_root);
    let (pb, db) = setup(&b, &pool_root);
    let pool = ResourcePool::open(&pool_root).unwrap();
    let config = ProjectConfig::load(&pa.config_path).unwrap();
    let held = block_single_cpu(&pool, &config, root.path());
    cancel_waiting_peer(
        [
            (&a, &da, prepare_command(&a)),
            (&b, &db, prepare_command(&b)),
        ],
        "refs",
        "waiting for shared resource capacity",
        &pool,
        held,
        || (),
    );
    let selection = db.selected_reference().unwrap().unwrap();
    assert!(db.verify_generation_head(&selection.generation).unwrap());
    let current = selection.generation.paths(&pb).unwrap();
    let manifest: serde_json::Value =
        crate::support::tables::read_json(current.manifest_path("refs", &selection.reference_id));
    assert_eq!(
        manifest["parameters"]["resource_execution"]["build_reservation"]["owner"]["stage"],
        "refs.build"
    );
    assert_eq!(manifest["parameters"]["index_threads"], 1);
    assert_eq!(manifest["parameters"]["requested_index_threads"], 8);
    assert_no_reservations(&pool);
    assert_eq!(fs::read_dir(b.join("scratch")).unwrap().count(), 0);
    assert!(sort_files(&pb).is_empty());
}
#[test]
fn cancellation_during_external_planning_removes_sort_runs_and_never_publishes() {
    let root = tempfile::tempdir().unwrap();
    let pool_root = root.path().join("pool");
    let (paths, db) = setup(root.path(), &pool_root);
    large_source(root.path());
    let pool = ResourcePool::open(&pool_root).unwrap();
    let mut worker = observe_planner(root.path(), "admitted reference k-mer planning");
    assert!(
        pool.snapshot()
            .unwrap()
            .reservations
            .iter()
            .any(|r| r.owner.stage == "refs.fasta_plan")
    );
    assert!(db.cancel_job(&attempt(&db).unwrap()).unwrap());
    worker.assert_status(Duration::from_secs(30), false);
    assert!(db.selected_reference().unwrap().is_none());
    assert!(
        db.generation_heads()
            .unwrap()
            .iter()
            .all(|h| h.output_group != OutputGroup::Refs)
    );
    assert_no_reservations(&pool);
    assert_eq!(fs::read_dir(paths.root.join("scratch")).unwrap().count(), 0);
    assert!(sort_files(&paths).is_empty());
}

#[test]
fn killed_planner_scratch_is_owned_and_recoverable_by_unpublished_cleanup() {
    let root = tempfile::tempdir().unwrap();
    let pool_root = root.path().join("pool");
    let (paths, db) = setup(root.path(), &pool_root);
    large_source(root.path());
    let pool = ResourcePool::open(&pool_root).unwrap();
    let mut worker = observe_planner(root.path(), "wrote first reference k-mer run");
    let attempt = attempt(&db).unwrap();
    worker.process.0.kill().unwrap();
    worker.assert_status(Duration::from_secs(30), false);
    assert!(!sort_files(&paths).is_empty());
    assert_no_reservations(&pool);
    crate::support::catalog::recover_dead_attempt(&db, &attempt);
    let gc = |extra: &[&str]| crate::support::commands::unpublished_gc(root.path(), extra);
    let preview = gc(&[]);
    let id = preview["entries"]
        .as_array()
        .unwrap()
        .iter()
        .find(|e| e["action"] == "trash")
        .expect("dead planner must be a tracked cleanup candidate")["generation_id"]
        .as_str()
        .unwrap()
        .to_string();
    let trashed = gc(&["--apply", "--trash-days", "0"]);
    assert!(
        trashed["entries"]
            .as_array()
            .unwrap()
            .iter()
            .any(|e| e["generation_id"] == id && e["state"] == "TRASHED")
    );
    assert!(sort_files(&paths).is_empty());
    let purged = gc(&["--apply", "--purge-expired"]);
    assert!(
        purged["entries"]
            .as_array()
            .unwrap()
            .iter()
            .any(|e| e["generation_id"] == id && e["state"] == "PURGED")
    );
    assert!(root.path().join("source.fa").is_file());
    assert!(db.selected_reference().unwrap().is_none());
}
