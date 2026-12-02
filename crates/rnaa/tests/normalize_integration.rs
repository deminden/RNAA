use crate::support::catalog::assert_run_failure_conditions;
use crate::support::commands::fails_with_condition;
use crate::support::project::{TestProject, mock_run_metadata};
use std::fs;

use std::path::Path;

use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::state::RunState;
use rnaa_storage::{Database, error::Condition};
use tempfile::TempDir;

fn setup_project(root: &Path, include_batch: bool) -> (ProjectPaths, String) {
    let TestProject { paths, db, .. } = TestProject::new(root)
        .with_reference_sources(2)
        .with_runs(2, "SRPTEST", RunState::QuantDone, |run| {
            mock_run_metadata(run);
            let (condition, batch) = if run.run_accession == "RUN1" {
                ("A", "B1")
            } else {
                ("B", "B2")
            };
            run.metadata = [
                ("condition".into(), condition.into()),
                ("batch".into(), batch.into()),
            ]
            .into();
        })
        .with_mock_counts(
            &[[100, 50], [120, 60]],
            "external underpowered statistical fixture",
        );
    let samplesheet = if include_batch {
        "project_id\tstudy_accession\trun_accession\tcondition\tbatch\n\
         test\tSRPTEST\tRUN1\tA\tB1\n\
         test\tSRPTEST\tRUN2\tB\tB2\n"
    } else {
        "project_id\tstudy_accession\trun_accession\tcondition\n\
         test\tSRPTEST\tRUN1\tA\n\
         test\tSRPTEST\tRUN2\tB\n"
    };
    fs::write(paths.samplesheet_path(), samplesheet).expect("failed to write samplesheet");

    (paths, db.project_id().to_owned())
}

#[track_caller]
fn reject_batch_design(root: &Path) -> Database {
    fails_with_condition(
        root,
        &["normalize", "--design", "~ batch + condition"],
        Condition::InvalidInput,
    );
    Database::open(root).expect("failed to reopen db")
}

#[test]
fn normalize_excludes_and_demotes_runs_with_invalid_quant_outputs() {
    let temp = TempDir::new().expect("failed to create tempdir");
    let root = temp.path();
    let (paths, _project_id) = setup_project(root, true);

    fs::remove_file(paths.quant_run_dir("RUN2").join("abundance.tsv"))
        .expect("failed to remove broken abundance");

    let db = reject_batch_design(root);
    let run2 = db
        .get_run_for_ingest("RUN2")
        .unwrap()
        .expect("missing RUN2");
    assert_eq!(run2.state, RunState::QuantFailed);
    assert_run_failure_conditions(&db, 0, "deseq2", &["RUN2"], Condition::InputChanged);
}

#[test]
fn normalize_rejects_confounded_design_before_advancing_runs() {
    let temp = TempDir::new().expect("failed to create tempdir");
    let root = temp.path();
    let (paths, project_id) = setup_project(root, true);

    let db = reject_batch_design(root);
    let runs = db.list_runs().expect("failed to list runs");
    assert!(runs.iter().all(|run| run.state == RunState::QuantDone));
    assert!(
        !paths
            .de_project_dir(&project_id)
            .join("deseq2_manifest.json")
            .exists()
    );
}

#[test]
fn normalize_fails_when_design_references_missing_column() {
    let temp = TempDir::new().expect("failed to create tempdir");
    let root = temp.path();
    setup_project(root, false);

    let db = reject_batch_design(root);
    let runs = db.list_runs().expect("failed to list runs");
    assert!(runs.iter().all(|run| run.state == RunState::QuantDone));
}
