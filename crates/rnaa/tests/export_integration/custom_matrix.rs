use super::*;
use crate::support::catalog::assert_no_generation;
use crate::support::catalog::{project_head, published_paths};
use crate::support::commands::{
    corr_on_matrix, corr_residualized, corr_unadjusted, fails_with_condition,
};
use crate::support::project::{configure_project, save_config};
use rnaa_storage::{Database, ProjectPaths, error::Condition, generations::OutputGroup};

#[test]
fn strict_custom_matrix_export_does_not_require_a_de_result() {
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    let base = fs::read(&paths.config_path).unwrap();
    let input = support::native::workflow_counts_path();
    success(
        root,
        &corr_on_matrix(&input, corr_unadjusted("topvar:40", "edges:topk=5")),
    );
    assert_eq!(fs::read(&paths.config_path).unwrap(), base);
    crate::support::commands::failure(root, crate::support::commands::EXPORT_CURRENT_CORRELATION);
    let head = project_head(&db, OutputGroup::Corr);
    support::native::configure_current_correlation(&paths, &db);
    success(root, &["corr"]);
    assert_eq!(project_head(&db, OutputGroup::Corr), head);
    assert_no_generation(&db, OutputGroup::De, db.project_id());
    let output = exported(root, crate::support::commands::EXPORT_CURRENT_CORRELATION);
    let manifest: serde_json::Value =
        crate::support::tables::read_json(output.join("export-manifest.json"));
    assert_eq!(
        manifest["current_request_validation"]["requests"]
            .as_array()
            .unwrap()
            .len(),
        1
    );
    assert_eq!(
        manifest["current_request_validation"]["external_matrix"]["bytes_match_request"],
        true
    );
    assert_eq!(
        manifest["current_request_validation"]["external_matrix"]["upstream_provenance_verified"],
        false
    );
}

#[test]
fn strict_custom_matrix_rebuilds_residualization_against_current_metadata() {
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    let input = support::native::workflow_counts_path();
    let subset = root.join("subset.tsv");
    let mut reader = crate::support::tables::tsv_reader()
        .from_path(input)
        .unwrap();
    let mut writer = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_path(&subset)
        .unwrap();
    writer
        .write_record(reader.headers().unwrap().iter().take(7))
        .unwrap();
    for row in reader.records() {
        writer.write_record(row.unwrap().iter().take(7)).unwrap();
    }
    writer.flush().unwrap();
    success(
        root,
        &corr_on_matrix(
            &subset,
            corr_residualized("~ condition", "topvar:40", "edges:topk=5"),
        ),
    );
    support::native::configure_current_correlation(&paths, &db);
    assert!(exported(root, crate::support::commands::EXPORT_CURRENT_CORRELATION).exists());
    let original = fs::read(&subset).unwrap();
    let mut changed_values = original.clone();
    let body = changed_values
        .iter()
        .position(|byte| *byte == b'\n')
        .unwrap()
        + 1;
    let first_value = body
        + changed_values[body..]
            .iter()
            .position(|byte| *byte == b'\t')
            .unwrap()
        + 1;
    changed_values[first_value] = if changed_values[first_value] == b'9' {
        b'8'
    } else {
        b'9'
    };
    fs::write(&subset, changed_values).unwrap();
    assert!(
        exported(
            root,
            &[
                "export",
                "--what",
                "correlation",
                "--require-current-design"
            ]
        )
        .exists()
    );
    crate::support::commands::failure(root, crate::support::commands::EXPORT_CURRENT_CORRELATION);
    fs::write(&subset, original).unwrap();
    let sheet = fs::read_to_string(paths.samplesheet_path()).unwrap();
    fs::write(
        paths.samplesheet_path(),
        sheet.replace("RUN1\tA", "RUN1\tB"),
    )
    .unwrap();
    fails_with_condition(
        root,
        crate::support::commands::EXPORT_CURRENT_CORRELATION,
        Condition::InputChanged,
    );
}

#[test]
fn strict_custom_matrix_with_module_analysis_checks_both_external_inputs() {
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    let matrix = crate::support::native::copy_workflow_matrix(root);
    let mut reader = crate::support::tables::tsv_reader()
        .from_path(&matrix)
        .unwrap();
    let genes = reader
        .records()
        .map(|row| row.unwrap()[0].to_owned())
        .collect::<Vec<_>>();
    let gmt = root.join("pathways.gmt");
    fs::write(
        &gmt,
        format!(
            "FIRST\tfixture\t{}\nSECOND\tfixture\t{}\n",
            genes[..50].join("\t"),
            genes[50..100].join("\t")
        ),
    )
    .unwrap();
    let selected = root.join("selected.txt");
    fs::write(&selected, format!("{}\n", genes[..100].join("\n"))).unwrap();
    let geneset = format!("genes:{}", selected.display());
    use crate::support::commands::{corr_unadjusted, module_options};
    let request = corr_unadjusted(&geneset, "edges:topk=5");
    let mut args = corr_on_matrix(&matrix, request);
    args.extend(module_options(&gmt));
    success(root, &args);
    support::native::configure_current_correlation(&paths, &db);
    assert!(exported(root, crate::support::commands::EXPORT_CURRENT_CORRELATION).exists());
    fs::write(&gmt, b"CHANGED\tfixture\tG0001\tG0002\n").unwrap();
    crate::support::commands::failure(root, crate::support::commands::EXPORT_CURRENT_CORRELATION);
}

fn custom_matrix_result(root: &Path, matrix: &Path) -> (ProjectPaths, Database) {
    let (paths, db) = setup(root);
    success(
        root,
        &corr_on_matrix(matrix, corr_unadjusted("topvar:40", "edges:topk=5")),
    );
    support::native::configure_current_correlation(&paths, &db);
    (paths, db)
}

fn native_workflow_matrix(root: &Path) -> PathBuf {
    let fixture = support::native::workflow_counts_path();
    let matrix = rnaa_formats::matrix::fixture::read_matrix_tsv(&fixture).unwrap();
    let input = root.join("external.h5");
    rnaa_formats::matrix::fixture::write_expression_hdf5(&input, &matrix, None).unwrap();
    input
}

#[test]
fn strict_export_detects_a_grown_custom_tsv_in_a_128_mib_pool() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let matrix = crate::support::native::copy_workflow_matrix(root);
    let (paths, db) = custom_matrix_result(root, &matrix);
    configure_project(&paths, &db, |config| {
        config.resources.pool_root = root.join("limited-pool").display().to_string();
        config.resources.memory_mb = 128;
        config.resources.disk_headroom_mb = 0;
    });
    fs::OpenOptions::new()
        .write(true)
        .open(&matrix)
        .unwrap()
        .set_len(8 * 1024 * 1024)
        .unwrap();
    fails_with_condition(
        root,
        crate::support::commands::EXPORT_CURRENT_CORRELATION,
        Condition::InputChanged,
    );
    assert_eq!(fs::read_dir(&paths.exports_dir).unwrap().count(), 0);
}

#[test]
fn growing_external_matrix_while_export_waits_is_rejected_before_publication() {
    use rnaa_storage::{
        ArtifactKind,
        resources::{ResourcePool, ResourceRequest},
    };
    use std::time::Duration;
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let matrix = native_workflow_matrix(root);
    let (paths, db) = custom_matrix_result(root, &matrix);
    let original = fs::read(&matrix).unwrap();
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    let pool_root = root.join("private-pool");
    config.resources = crate::support::worker::test_resources(&pool_root, 1, 512, 30);
    save_config(&paths, &db, &config);
    let pool = ResourcePool::open(&pool_root).unwrap();
    let edge_bytes = db
        .largest_native_artifact_bytes(ArtifactKind::CorrEdges)
        .unwrap();
    let matrix_inspection = rnaa_formats::matrix_h5::MatrixReader::inspection_memory(
        fs::metadata(&matrix).unwrap().len(),
    );
    let inspection = rnaa_formats::edge_h5::inspection_memory(edge_bytes).max(matrix_inspection);
    let held = crate::support::worker::block_as(
        &pool,
        &config,
        root,
        "matrix-budget-blocker",
        "test.blocker",
        ResourceRequest::compute(
            0,
            512 * 1024 * 1024
                - db.analysis_metadata_plan(true)
                    .unwrap()
                    .with_config_file(&paths.config_path)
                    .unwrap()
                    .memory_bytes
                - inspection,
        ),
    );
    let mut worker = crate::support::worker::ObservedWorker::start(
        root,
        "worker",
        crate::support::commands::root_command(root).args([
            "export",
            "--what",
            "correlation",
            "--require-current",
        ]),
        &[&["export.write", "waiting for shared resource capacity"]],
    );
    worker.wait(Duration::from_secs(20), "export write admission wait");
    let waiting = pool.snapshot().unwrap();
    assert_eq!(
        waiting.cpu_threads, 0,
        "waiting must not retain the inspection CPU claim"
    );
    assert_eq!(
        waiting.reservations.len(),
        1,
        "only the external blocker should remain"
    );
    fs::OpenOptions::new()
        .write(true)
        .open(&matrix)
        .unwrap()
        .set_len(original.len() as u64 + 1)
        .unwrap();
    drop(held);
    worker.assert_status(Duration::from_secs(20), false);
    assert_eq!(fs::read_dir(&paths.exports_dir).unwrap().count(), 0);
    fs::write(&matrix, original).unwrap();
    assert!(exported(root, crate::support::commands::EXPORT_CURRENT_CORRELATION).exists());
}

#[test]
fn native_hdf5_custom_matrix_supports_selection_adjustment_and_strict_export() {
    let root = tempfile::tempdir().unwrap();
    let (paths, db) = setup(root.path());
    let input = native_workflow_matrix(root.path());
    success(
        root.path(),
        &corr_on_matrix(
            &input,
            corr_residualized("~ condition", "topvar:40", "dense"),
        ),
    );
    support::native::configure_current_correlation(&paths, &db);
    let current = published_paths(&paths, &db);
    assert!(current.corr_dir.join("selected_matrix.h5").is_file());
    assert!(current.corr_dir.join("adjusted_matrix.h5").is_file());
    assert!(
        current
            .corr_project_dir(db.project_id())
            .join("corr_dense.h5")
            .is_file()
    );
    assert!(!current.corr_dir.join("adjusted_matrix.tsv").exists());
    let output = exported(
        root.path(),
        &[
            "export",
            "--what",
            "correlation",
            "--format",
            "csv",
            "--require-current",
        ],
    );
    assert!(output.join("corr/adjusted_matrix.csv").is_file());
    assert!(output.join("corr/corr_dense.csv").is_file());
}
