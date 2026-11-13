//! Complete native results reused between independently owned projects.
#[path = "support/commands.rs"]
mod commands;
#[path = "support/recovery_fixture.rs"]
mod fixture;
use commands::{command, success};
use rnaa_core::generations::{GenerationHead, OutputGroup};
use rnaa_core::util::compute_sha256;
use rnaa_core::{ArtifactKind, Database, ProjectConfig, StageManifest};
use std::{fs, path::Path};

fn configure(root: &Path, shared: &Path) {
    let path = root.join("rnaa.toml");
    let mut config = ProjectConfig::load(&path).unwrap();
    config.storage.shared_root = shared.display().to_string();
    config.resources.pool_root = shared.join("pool").display().to_string();
    config.resources.cpu_threads = 2;
    config.resources.memory_mb = 1024;
    config.resources.disk_headroom_mb = 0;
    config.resources.wait_seconds = 20;
    config.save(&path).unwrap();
    Database::open(root)
        .unwrap()
        .set_project_config(&config)
        .unwrap();
}
fn prepare(root: &Path, shared: &Path) -> Database {
    fs::create_dir_all(root).unwrap();
    let (_, db) = fixture::setup(root, None, "both");
    configure(root, shared);
    db
}
fn manifest(db: &Database) -> StageManifest {
    let path = db
        .list_artifacts()
        .unwrap()
        .into_iter()
        .find(|a| {
            a.run_accession.as_deref() == Some("RUN1")
                && a.kind == ArtifactKind::Manifest
                && a.path.ends_with("rnaa_quant_manifest.json")
        })
        .unwrap()
        .path;
    serde_json::from_slice(&fs::read(path).unwrap()).unwrap()
}
fn hashes(db: &Database) -> Vec<(String, String)> {
    let mut values = db
        .list_artifacts()
        .unwrap()
        .into_iter()
        .filter(|a| {
            matches!(
                a.kind,
                ArtifactKind::QuantAbundanceH5 | ArtifactKind::QuantRunInfo
            )
        })
        .map(|a| {
            (
                a.kind.as_str().into(),
                compute_sha256(Path::new(&a.path)).unwrap(),
            )
        })
        .collect::<Vec<_>>();
    values.sort();
    values
}
fn quantify(root: &Path, fragment: &str) {
    success(root, &["quant", "--single-fragment-length", fragment]);
}
fn head(db: &Database) -> GenerationHead {
    fixture::head(db, OutputGroup::Quant)
}

#[test]
fn complete_native_result_reuses_across_projects_and_resource_changes_keep_its_head() {
    let root = tempfile::tempdir().unwrap();
    let shared = root.path().join("shared");
    let a = root.path().join("a");
    let b = root.path().join("b");
    let first = prepare(&a, &shared);
    let second = prepare(&b, &shared);
    quantify(&a, "180");
    let original = head(&first);
    let expected = hashes(&first);
    quantify(&b, "180");
    let reused = head(&second);
    let m = manifest(&second);
    assert_eq!(m.parameters["execution"], "shared_result_reuse");
    assert_eq!(
        m.parameters["shared_result"]["generation"]["generation_id"],
        original.generation_id
    );
    assert!(
        m.parameters.get("index_execution").is_none(),
        "cache reuse must not claim a native index load"
    );
    assert_eq!(hashes(&second), expected);
    assert!(
        !reused
            .paths(&rnaa_core::ProjectPaths::new(&b))
            .unwrap()
            .quant_run_dir("RUN1", "kallistors")
            .join("abundance.tsv")
            .exists()
    );
    assert!(m.input_artifacts.iter().all(|f| {
        fs::canonicalize(&f.path)
            .unwrap()
            .starts_with(fs::canonicalize(&b).unwrap())
    }));
    assert!(second.verify_generation_head(&reused).unwrap());
    success(
        &b,
        &[
            "lineage",
            "--group",
            "quant",
            "--subject",
            "RUN1",
            "--verify",
        ],
    );
    let mut config = ProjectConfig::load(&b.join("rnaa.toml")).unwrap();
    config.quant.threads = 2;
    config.quant.worker_budget = 2;
    config.save(&b.join("rnaa.toml")).unwrap();
    quantify(&b, "180");
    assert_eq!(head(&second), reused);
    quantify(&b, "170");
    assert_ne!(head(&second), reused);
    assert!(manifest(&second).parameters.get("shared_result").is_none());
    // The consumer owns independent payload inodes, so source loss cannot remove it.
    fs::remove_dir_all(original.payload_path.parent().unwrap()).unwrap();
    assert!(second.verify_generation_head(&reused).unwrap());
}

#[test]
fn corrupt_or_incomplete_shared_source_is_skipped_before_native_recomputation() {
    for remove in [false, true] {
        let root = tempfile::tempdir().unwrap();
        let shared = root.path().join("shared");
        let a = root.path().join("a");
        let b = root.path().join("b");
        let first = prepare(&a, &shared);
        let second = prepare(&b, &shared);
        quantify(&a, "180");
        let original = head(&first);
        let file = first
            .list_artifacts()
            .unwrap()
            .into_iter()
            .find(|a| a.kind == ArtifactKind::QuantAbundanceH5)
            .unwrap()
            .path;
        if remove {
            fs::remove_file(file).unwrap();
        } else {
            let bytes = fs::metadata(&file).unwrap().len();
            make_writable(Path::new(&file));
            fs::write(file, vec![b'X'; bytes as usize]).unwrap();
        }
        quantify(&b, "180");
        let m = manifest(&second);
        assert!(m.parameters.get("shared_result").is_none());
        assert!(m.parameters.get("index_execution").is_some());
        assert!(second.verify_generation_head(&head(&second)).unwrap());
        assert!(original.payload_path.exists());
    }
}

#[test]
fn concurrent_identical_requests_compute_once_and_publish_two_complete_local_generations() {
    let root = tempfile::tempdir().unwrap();
    let shared = root.path().join("shared");
    let a = root.path().join("a");
    let b = root.path().join("b");
    let first = prepare(&a, &shared);
    let second = prepare(&b, &shared);
    let one = std::thread::spawn(move || {
        let output = command(&a, &["quant", "--single-fragment-length", "180"]);
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
    });
    let two = std::thread::spawn(move || {
        let output = command(&b, &["quant", "--single-fragment-length", "180"]);
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
    });
    one.join().unwrap();
    two.join().unwrap();
    let executions = [manifest(&first), manifest(&second)];
    assert_eq!(
        executions
            .iter()
            .filter(|m| m.parameters["execution"] == "shared_result_reuse")
            .count(),
        1
    );
    assert_eq!(hashes(&first), hashes(&second));
    assert!(first.verify_generation_head(&head(&first)).unwrap());
    assert!(second.verify_generation_head(&head(&second)).unwrap());
    let store = rnaa_core::shared_store::SharedStore::open(&shared).unwrap();
    let gc = store
        .gc(rnaa_core::shared_store::GcOptions {
            apply: true,
            purge_expired: false,
            trash_days: 7,
        })
        .unwrap();
    assert!(gc.errors.is_empty());
    assert!(
        store
            .status()
            .unwrap()
            .iter()
            .all(|b| b.owners >= 2 && b.prepared_owners == 0)
    );
}

#[path = "shared_result_integration/failures.rs"]
mod failures;
#[path = "shared_result_integration/identity.rs"]
mod identity;

fn make_writable(path: &Path) {
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let mode = fs::metadata(path).unwrap().permissions().mode() | 0o200;
        fs::set_permissions(path, fs::Permissions::from_mode(mode)).unwrap();
    }
    #[cfg(not(unix))]
    {
        let mut permissions = fs::metadata(path).unwrap().permissions();
        permissions.set_readonly(false);
        fs::set_permissions(path, permissions).unwrap();
    }
}

#[test]
fn native_and_reused_count_views_are_read_only_and_private_corruption_cannot_reach_peers() {
    let root = tempfile::tempdir().unwrap();
    let shared = root.path().join("shared");
    let a = root.path().join("a");
    let b = root.path().join("b");
    let first = prepare(&a, &shared);
    let second = prepare(&b, &shared);
    quantify(&a, "180");
    quantify(&b, "180");
    let artifact = |db: &Database| {
        db.list_artifacts()
            .unwrap()
            .into_iter()
            .find(|f| f.kind == ArtifactKind::QuantAbundanceH5)
            .unwrap()
    };
    let one = artifact(&first);
    let two = artifact(&second);
    let blob = Path::new(one.shared_path.as_ref().unwrap());
    assert_eq!(one.blob_id, two.blob_id);
    assert_eq!(one.shared_path, two.shared_path);
    for path in [Path::new(&one.path), Path::new(&two.path), blob] {
        assert!(fs::metadata(path).unwrap().permissions().readonly());
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let identities = [&one.path, &two.path, one.shared_path.as_ref().unwrap()].map(|path| {
            let metadata = fs::metadata(path).unwrap();
            assert_eq!(metadata.nlink(), 1);
            (metadata.dev(), metadata.ino())
        });
        assert_eq!(
            identities
                .into_iter()
                .collect::<std::collections::BTreeSet<_>>()
                .len(),
            3
        );
    }
    let expected = compute_sha256(blob).unwrap();
    make_writable(Path::new(&one.path));
    fs::write(&one.path, vec![b'X'; one.bytes as usize]).unwrap();
    assert!(!first.verify_generation_head(&head(&first)).unwrap());
    assert!(second.verify_generation_head(&head(&second)).unwrap());
    assert_eq!(compute_sha256(blob).unwrap(), expected);
    assert_eq!(compute_sha256(Path::new(&two.path)).unwrap(), expected);
    for db in [&first, &second] {
        let connection = rusqlite::Connection::open(db.path()).unwrap();
        let data: String = connection.query_row("SELECT context_json FROM events WHERE stage='quant' AND message='quantification completed' ORDER BY rowid DESC LIMIT 1", [], |row| row.get(0)).unwrap();
        let event: serde_json::Value = serde_json::from_str(&data).unwrap();
        assert!(matches!(
            event["shared_view_method"].as_str(),
            Some("reflink" | "copy")
        ));
    }
    assert!(
        rnaa_core::resources::ResourcePool::open(&shared.join("pool"))
            .unwrap()
            .snapshot()
            .unwrap()
            .reservations
            .is_empty()
    );
}
