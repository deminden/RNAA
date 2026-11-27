//! Complete native results reused between independently owned projects.
use crate::support::commands;
use crate::support::project::configure_project;
use crate::support::recovery_fixture as fixture;
use crate::support::shared_analysis::{assert_independent_read_only, make_writable};
use crate::support::worker::assert_empty_pool;
use commands::{command, success};
use rnaa_storage::generations::{GenerationHead, OutputGroup};
use rnaa_storage::util::compute_sha256;
use rnaa_storage::{ArtifactKind, ArtifactRecord, Database, ProjectConfig, StageManifest};
use std::{
    fs,
    path::{Path, PathBuf},
};

fn prepare(root: &Path, shared: &Path) -> Database {
    fs::create_dir_all(root).unwrap();
    let (paths, db) = fixture::setup(root, None, "both");
    configure_project(&paths, &db, |config| {
        config.storage.shared_root = shared.display().to_string();
        config.resources =
            crate::support::worker::test_resources(&shared.join("pool"), 2, 1024, 20);
    });
    db
}
fn prepare_pair() -> (tempfile::TempDir, PathBuf, [(PathBuf, Database); 2]) {
    let root = tempfile::tempdir().unwrap();
    let shared = root.path().join("shared");
    let pair = ["a", "b"].map(|name| {
        let path = root.path().join(name);
        let db = prepare(&path, &shared);
        (path, db)
    });
    (root, shared, pair)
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
    crate::support::tables::read_json(path)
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

fn abundance(db: &Database) -> ArtifactRecord {
    db.list_artifacts()
        .unwrap()
        .into_iter()
        .find(|file| file.kind == ArtifactKind::QuantAbundanceH5)
        .unwrap()
}

#[test]
fn complete_native_result_reuses_across_projects_and_resource_changes_keep_its_head() {
    let (_root, _, [(a, first), (b, second)]) = prepare_pair();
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
            .paths(&rnaa_storage::ProjectPaths::new(&b))
            .unwrap()
            .quant_run_dir("RUN1")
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
        let (_root, _, [(a, first), (b, second)]) = prepare_pair();
        quantify(&a, "180");
        let original = head(&first);
        let file = abundance(&first).path;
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
    let (_root, shared, [(a, first), (b, second)]) = prepare_pair();
    let one = std::thread::spawn(move || quantify(&a, "180"));
    let two = std::thread::spawn(move || quantify(&b, "180"));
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
    let store = rnaa_storage::shared_store::SharedStore::open(&shared).unwrap();
    let gc = store
        .gc(rnaa_storage::shared_store::GcOptions {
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

#[test]
fn native_and_reused_count_views_are_read_only_and_private_corruption_cannot_reach_peers() {
    let (_root, shared, [(a, first), (b, second)]) = prepare_pair();
    quantify(&a, "180");
    quantify(&b, "180");
    let one = abundance(&first);
    let two = abundance(&second);
    let blob = Path::new(one.shared_path.as_ref().unwrap());
    assert_eq!(one.blob_id, two.blob_id);
    assert_eq!(one.shared_path, two.shared_path);
    assert_independent_read_only([Path::new(&one.path), Path::new(&two.path), blob]);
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
    assert_empty_pool(&shared.join("pool"));
}
