use super::*;
use crate::support::catalog::published_paths;

#[cfg(unix)]
#[test]
fn next_export_preserves_a_tracked_interrupted_directory() {
    use rnaa_runtime::file_identity::InodeIdentity;
    use rnaa_storage::jobs::{JobLease, JobOutcome};
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    success(root, &["normalize", "--design", "~ condition"]);
    let mut lease = JobLease::try_acquire(&db, rnaa_storage::jobs::JobStage::Export, None, &[])
        .unwrap()
        .unwrap();
    let attempt = lease.attempt_id().to_owned();
    let name = format!(".rnaa-export-{attempt}-fixture");
    let staged = paths.exports_dir.join(&name);
    fs::create_dir(&staged).unwrap();
    fs::write(staged.join("partial"), b"diagnostic data").unwrap();
    let meta = fs::metadata(&staged).unwrap();
    lease
        .database()
        .register_export_stage(&name, InodeIdentity::of(&meta))
        .unwrap();
    lease
        .finish(JobOutcome::Interrupted, Some("test interruption"))
        .unwrap();
    drop(lease);

    let output = exported(root, &["export", "--what", "counts"]);
    assert!(output.join("de/gene_counts.tsv").exists());
    let catalog = rusqlite::Connection::open(&paths.db_path).unwrap();
    let (old_state, new_state): (String, i64) = catalog.query_row("SELECT (SELECT state FROM export_publications WHERE attempt_id=?1), (SELECT count(*) FROM export_publications p JOIN job_attempts j ON j.attempt_id=p.attempt_id WHERE p.state='PUBLISHED' AND j.state='SUCCEEDED')",[&attempt],|row| Ok((row.get(0)?,row.get(1)?))).unwrap();
    assert_eq!(old_state, "RECOVERED");
    assert_eq!(new_state, 1);
    let recovered_name = format!(".rnaa-recovered-{}", &name[1..]);
    assert_eq!(
        fs::read(paths.exports_dir.join(&recovered_name).join("partial")).unwrap(),
        b"diagnostic data"
    );
    assert!(!staged.exists());
    let events = db.list_events(100).unwrap();
    assert!(
        events
            .iter()
            .any(|event| event.message == "interrupted export reconciled"
                && event.context["attempt_id"] == attempt
                && event.context["exports_relative_path"] == recovered_name)
    );
}

#[test]
fn sealed_tables_export_with_provenance_and_failed_replacements_preserve_results() {
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    success(root, &["normalize", "--design", "~ condition"]);
    success(
        root,
        &crate::support::commands::corr_unadjusted("topvar:40", "edges:topk=5"),
    );
    let current = published_paths(&paths, &db);
    let source = current
        .de_project_dir(db.project_id())
        .join("gene_counts.h5");
    let first = exported(root, &["export", "--what", "counts", "--format", "csv"]);
    let table = first.join("de/gene_counts.csv");
    assert_eq!(rows(&source, b'\t'), rows(&table, b','));
    let manifest: serde_json::Value =
        crate::support::tables::read_json(first.join("export-manifest.json"));
    assert_eq!(manifest["format"], "csv");
    let entry = manifest["files"]
        .as_array()
        .unwrap()
        .iter()
        .find(|entry| entry["output"] == "de/gene_counts.csv")
        .unwrap();
    assert_eq!(entry["rows"], 500);
    assert_eq!(entry["columns"], 9);
    assert!(manifest["files"].as_array().unwrap().iter().any(|entry| {
        entry["output"]
            .as_str()
            .unwrap()
            .starts_with("provenance/de/")
    }));
    let second = exported(
        root,
        &["export", "--what", "correlation", "--format", "tsv"],
    );
    assert!(second.join("corr/edges_topk.tsv").exists());
    let complete = exported(root, &["export", "--what", "all", "--format", "tsv"]);
    let inventory: serde_json::Value =
        crate::support::tables::read_json(complete.join("export-manifest.json"));
    assert_eq!(inventory["generations"].as_array().unwrap().len(), 2);
    assert!(complete.join("de/gene_counts.tsv").exists());
    assert!(complete.join("corr/edges_topk.tsv").exists());
    for entry in inventory["files"].as_array().unwrap() {
        let path = complete.join(entry["output"].as_str().unwrap());
        assert_eq!(entry["output_sha256"], compute_sha256(&path).unwrap());
        assert_eq!(entry["output_bytes"], fs::metadata(&path).unwrap().len());
    }
    let first_hash = compute_sha256(&table).unwrap();
    let before = fs::read_dir(&paths.exports_dir).unwrap().count();
    assert!(
        !command(root, &["export", "--format", "bogus"])
            .status
            .success()
    );
    assert!(
        !command(root, &["export", "--what", "bogus"])
            .status
            .success()
    );
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    let original_config = fs::read(&paths.config_path).unwrap();
    config.resources.memory_mb = 1;
    config.save(&paths.config_path).unwrap();
    assert!(
        !command(root, &["export", "--what", "counts"])
            .status
            .success()
    );
    fs::write(&paths.config_path, original_config).unwrap();
    let mut corrupted = fs::read(&source).unwrap();
    corrupted[0] ^= 1;
    crate::support::shared_analysis::make_writable(&source);
    fs::write(&source, corrupted).unwrap();
    assert!(
        !command(root, &["export", "--what", "counts"])
            .status
            .success()
    );
    assert_eq!(fs::read_dir(&paths.exports_dir).unwrap().count(), before);
    assert_eq!(compute_sha256(&table).unwrap(), first_hash);
    assert!(fs::read_dir(&paths.exports_dir).unwrap().all(|entry| {
        !entry
            .unwrap()
            .file_name()
            .to_string_lossy()
            .starts_with(".rnaa-export-")
    }));
}

#[test]
fn export_refuses_cancellation_and_a_changed_unexported_matrix_during_capacity_waits() {
    use rnaa_formats::matrix_h5::MatrixProjection;
    use rnaa_storage::resources::ResourceRequest;
    use support::worker::{block, fail_capacity_wait, private_pool, waiting_for_capacity};

    let (temp, paths, db) = support::native::temporary_project();
    let root = temp.path();
    success(root, &["normalize", "--design", "~ condition"]);
    // The counts projection never reads the VST. Complete generation
    // verification must still reject a changed VST before writing the export.
    let matrix = published_paths(&paths, &db)
        .de_project_dir(db.project_id())
        .join("vst.h5");
    let (config, pool) = private_pool(&paths, root, 1, 512);
    let inspection = db.analysis_metadata_plan(false).unwrap().memory_bytes
        + MatrixProjection::INSPECTION_MEMORY;
    let changed = || {
        let mut bytes = fs::read(&matrix).unwrap();
        bytes[0] ^= 1;
        support::shared_analysis::make_writable(&matrix);
        fs::write(&matrix, bytes).unwrap();
    };
    let remaining = config.resources.limits().unwrap().memory_bytes - inspection;
    for (phase, request, change) in [
        ("export.inspect", ResourceRequest::compute(1, 0), None),
        (
            "export.write",
            ResourceRequest::compute(0, remaining),
            Some(changed),
        ),
    ] {
        let held = block(&pool, &config, root, request);
        let metrics = root.join(format!("{phase}.json"));
        let worker = waiting_for_capacity(
            &db,
            root,
            "export",
            phase,
            support::commands::measured_command(root, &metrics)
                .args(["export", "--what", "counts"]),
        );
        fail_capacity_wait(worker, (&db, &pool), held, &metrics, change);
        assert_eq!(fs::read_dir(&paths.exports_dir).unwrap().count(), 0);
    }
}
