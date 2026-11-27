use crate::support::commands::{assert_failure_condition, command};
use crate::support::project::{TestProject, mock_run_metadata};
use crate::support::tables::read_json;
use rnaa_storage::{error::Condition, state::RunState};
use std::fs;
use tempfile::TempDir;

#[test]
fn normalize_rejects_a_degenerate_fixture_with_a_rust_dispersion_error() {
    let temp = TempDir::new().expect("failed to create tempdir");
    let root = temp.path();
    let (paths, _) = TestProject::new(root)
        .with_reference_sources(2)
        .with_runs(3, "SRPTEST", RunState::QuantDone, |run| {
            mock_run_metadata(run);
            let condition = if run.run_accession == "RUN2" {
                "B"
            } else {
                "A"
            };
            run.metadata = [("condition".into(), condition.into())].into();
        })
        .with_mock_counts(
            &[[100, 180], [120, 200], [120, 180]],
            "external underpowered module fixture",
        )
        .parts();
    let samplesheet = "project_id\tstudy_accession\trun_accession\tcondition\tbatch\n\
                      test\tSRPTEST\tRUN1\tA\tB1\n\
                      test\tSRPTEST\tRUN2\tB\tB1\n\
                      test\tSRPTEST\tRUN3\tA\tB2\n";
    fs::write(paths.samplesheet_path(), samplesheet).expect("failed to write samplesheet");

    let metrics = root.join("metrics.json");
    let output = command(
        root,
        &[
            "--metrics-json",
            metrics.to_str().unwrap(),
            "normalize",
            "--design",
            "~ condition",
        ],
    );
    assert_failure_condition(output.status, &metrics, Condition::InvalidInput);
    let report: serde_json::Value = read_json(metrics);
    assert_eq!(report["metrics"]["phases"]["de.fit"]["calls"], 1);
}
