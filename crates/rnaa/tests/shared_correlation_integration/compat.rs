//! Reject shared selections without a current typed registration.
use super::*;
use crate::support::catalog::published_paths;
use crate::support::commands::corr_unadjusted;
use rnaa_storage::{ArtifactKind, ArtifactRecord};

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
fn a_selection_requires_the_current_role_before_shared_reuse() {
    for missing in [false, true] {
        let temp = tempfile::tempdir().unwrap();
        let store = temp.path().join("shared");
        let [(a, adb), (b, bdb)] =
            crate::support::shared_analysis::project_pair(&store, ["old", "new"]);
        let args = corr_unadjusted("topvar:80", "dense");
        for paths in [&a, &b] {
            success(&paths.root, &["normalize"]);
        }
        success(&a.root, &args);
        let original = head(&adb);
        let selection = rewrite_selection_registry(&adb, &store, missing);
        let current = published_paths(&a, &adb);
        let dense = current
            .corr_project_dir(adb.project_id())
            .join("corr_dense.h5");
        let checksum = compute_sha256(&dense).unwrap();
        let project_before = fs::read(adb.path()).unwrap();
        success(&b.root, &args);
        assert!(manifest(&b, &bdb)["parameters"]["shared_result"].is_null());

        let output = published_paths(&b, &bdb);
        let target = output.corr_dir.join("selected_matrix.h5");
        let record = support::shared_analysis::assert_immutable_view(&bdb, &target);
        assert_eq!(record.kind, ArtifactKind::SelectedMatrix);
        assert_eq!(
            compute_sha256(&target).unwrap(),
            compute_sha256(&selection).unwrap()
        );
        assert_eq!(
            compute_sha256(
                &output
                    .corr_project_dir(bdb.project_id())
                    .join("corr_dense.h5")
            )
            .unwrap(),
            checksum
        );
        assert_eq!(head(&adb), original);
        assert_eq!(fs::read(adb.path()).unwrap(), project_before);
        assert!(adb.verify_generation_head(&original).unwrap());
    }
}
