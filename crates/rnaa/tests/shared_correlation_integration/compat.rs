//! Exercise the exact old auxiliary registry contract without rewriting data/seals.
use super::*;
use rnaa_core::{ArtifactKind, ArtifactRecord};

fn rewrite_selection_registry(db: &Database, store: &Path, remove: bool) -> PathBuf {
    let selected = db
        .list_artifacts()
        .unwrap()
        .into_iter()
        .find(|r| r.kind == ArtifactKind::SelectedMatrix)
        .unwrap();
    let current = head(db);
    let mut project = rusqlite::Connection::open(db.path()).unwrap();
    let original_seal: String = project
        .query_row(
            "SELECT inventory_json FROM artifact_generations WHERE generation_id=?1",
            [&current.generation_id],
            |row| row.get(0),
        )
        .unwrap();
    let encoded: String = project
        .query_row(
            "SELECT artifacts_json FROM artifact_generations WHERE generation_id=?1",
            [&current.generation_id],
            |row| row.get(0),
        )
        .unwrap();
    let mut records: Vec<ArtifactRecord> = serde_json::from_str(&encoded).unwrap();
    if remove {
        records.retain(|r| r.path != selected.path);
    } else {
        records
            .iter_mut()
            .find(|r| r.path == selected.path)
            .unwrap()
            .kind = ArtifactKind::Manifest;
    }
    let tx = project.transaction().unwrap();
    if remove {
        tx.execute(
            "DELETE FROM artifacts WHERE project_id=?1 AND path=?2",
            rusqlite::params![db.project_id(), selected.path],
        )
        .unwrap();
    } else {
        tx.execute(
            "UPDATE artifacts SET kind='MANIFEST' WHERE project_id=?1 AND path=?2",
            rusqlite::params![db.project_id(), selected.path],
        )
        .unwrap();
    }
    tx.execute(
        "UPDATE artifact_generations SET artifacts_json=?1 WHERE generation_id=?2",
        rusqlite::params![
            serde_json::to_string(&records).unwrap(),
            current.generation_id
        ],
    )
    .unwrap();
    tx.commit().unwrap();
    if remove {
        // Older producers never registered global ownership of this private file.
        let catalog = rusqlite::Connection::open(store.join("catalog.sqlite3")).unwrap();
        catalog
            .execute(
                "DELETE FROM owners WHERE project_db=?1 AND artifact_path=?2",
                rusqlite::params![
                    fs::canonicalize(db.path()).unwrap().display().to_string(),
                    selected.path
                ],
            )
            .unwrap();
    }
    let after: String = project
        .query_row(
            "SELECT inventory_json FROM artifact_generations WHERE generation_id=?1",
            [&current.generation_id],
            |row| row.get(0),
        )
        .unwrap();
    assert_eq!(
        after, original_seal,
        "the original file inventory and scientific seal stay exact"
    );
    assert!(
        db.verify_generation(OutputGroup::Corr, db.project_id())
            .unwrap()
    );
    PathBuf::from(selected.path)
}
use std::path::PathBuf;
#[test]
fn old_private_selection_is_adopted_with_current_typed_ownership_without_changing_the_source() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let store = root.join("shared");
    let ar = root.join("old");
    let br = root.join("new");
    let (a, adb) = project(&ar, &store, "producer");
    let (b, bdb) = project(&br, &store, "consumer");
    let args = [
        "corr",
        "--adjust",
        "none",
        "--geneset",
        "topvar:80",
        "--out",
        "dense",
    ];
    for dir in [&ar, &br] {
        success(dir, &["normalize"]);
    }
    success(&ar, &args);
    let selection = rewrite_selection_registry(&adb, &store, true);
    let original = head(&adb);
    let bytes = fs::read(&selection).unwrap();
    let project_before = fs::read(adb.path()).unwrap();
    success(&br, &args);
    assert_eq!(
        manifest(&b, &bdb)["parameters"]["execution"],
        "shared_result_reuse"
    );
    assert_eq!(
        manifest(&b, &bdb)["parameters"]["shared_result"]["generation"]["generation_id"],
        original.generation_id
    );
    let target = b
        .with_generation_heads(&bdb)
        .unwrap()
        .corr_dir
        .join("selected_matrix.h5");
    assert_eq!(fs::read(&target).unwrap(), bytes);
    let record = support::shared_analysis::assert_immutable_view(&bdb, &target);
    assert_eq!(record.kind, ArtifactKind::SelectedMatrix);
    assert_eq!(fs::read(&selection).unwrap(), bytes);
    assert_eq!(head(&adb), original);
    assert_eq!(
        fs::read(adb.path()).unwrap(),
        project_before,
        "source inspection is read-only"
    );
    assert!(
        !adb.list_artifacts()
            .unwrap()
            .iter()
            .any(|r| r.path == selection.display().to_string())
    );
    let source_manifest = read(
        a.with_generation_heads(&adb)
            .unwrap()
            .manifest_path("corr", adb.project_id()),
    );
    assert!(
        !source_manifest["output_artifacts"]
            .as_array()
            .unwrap()
            .iter()
            .any(|f| f["path"] == selection.display().to_string())
    );
}
#[test]
fn an_auxiliary_record_with_the_wrong_role_is_rejected_without_repairing_the_source() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let store = root.join("shared");
    let ar = root.join("bad");
    let br = root.join("new");
    let (a, adb) = project(&ar, &store, "producer");
    let (b, bdb) = project(&br, &store, "consumer");
    let args = [
        "corr",
        "--adjust",
        "none",
        "--geneset",
        "topvar:80",
        "--out",
        "dense",
    ];
    for dir in [&ar, &br] {
        success(dir, &["normalize"]);
    }
    success(&ar, &args);
    let output = a
        .with_generation_heads(&adb)
        .unwrap()
        .corr_project_dir(adb.project_id())
        .join("corr_dense.h5");
    let checksum = compute_sha256(&output).unwrap();
    let selection = rewrite_selection_registry(&adb, &store, false);
    let project_before = fs::read(adb.path()).unwrap();
    success(&br, &args);
    assert_ne!(
        manifest(&b, &bdb)["parameters"]["execution"],
        "shared_result_reuse"
    );
    assert_eq!(
        compute_sha256(
            &b.with_generation_heads(&bdb)
                .unwrap()
                .corr_project_dir(bdb.project_id())
                .join("corr_dense.h5")
        )
        .unwrap(),
        checksum
    );
    assert!(
        adb.list_artifacts()
            .unwrap()
            .iter()
            .any(|r| r.path == selection.display().to_string() && r.kind == ArtifactKind::Manifest)
    );
    assert_eq!(fs::read(adb.path()).unwrap(), project_before);
}
