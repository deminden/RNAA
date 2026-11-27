//! Active selections must constrain every consumer without deleting old results.
use self::support::tables::matrix as read_matrix_tsv;
use crate::support;
use crate::support::catalog::project_stage;
use crate::support::catalog::published_paths;
use crate::support::catalog::{project_head, run_state};
use crate::support::commands::{checked_output, fails_with_condition, json_output};
use crate::support::project::select_initial_cohort;
use rnaa_storage::{
    InputType, ProjectStageState, RunState, error::Condition, generations::OutputGroup,
};
use support::native::{command, success};

#[test]
fn narrower_cohort_blocks_old_matrix_and_rebuilds_only_selected_samples() {
    let (temp, paths, db) = support::native::temporary_correlated_project();
    let root = temp.path();
    let previous = project_head(&db, OutputGroup::De);
    select_initial_cohort(&db, &["RUN1", "RUN8"]);
    for id in ["RUN1", "RUN8"] {
        db.set_run_state(id, RunState::DownloadFailed, Some("historical failure"))
            .unwrap();
    }
    assert_eq!(
        project_stage(&db, "normalize").state,
        ProjectStageState::Pending
    );
    fails_with_condition(root, &["corr", "--adjust", "none"], Condition::InputChanged);
    success(root, &["normalize"]);
    let current = published_paths(&paths, &db);
    let matrix = read_matrix_tsv(&current.de_project_dir(db.project_id()).join("vst.h5")).unwrap();
    assert_eq!(
        matrix.col_ids,
        ["BIO1", "BIO2", "BIO3", "BIO4", "BIO5", "BIO6"]
    );
    assert_eq!(db.list_runs().unwrap().len(), 8);
    assert_eq!(db.list_active_runs().unwrap().len(), 6);
    assert!(db.verify_generation_head(&previous).unwrap());
    let status = command(root, &["status"]);
    assert!(status.status.success());
    let status = String::from_utf8_lossy(&status.stdout);
    assert!(status.contains("runs_total\t6"));
    assert!(status.contains("runs_catalog_total\t8"));
    assert!(status.contains("cohort_member\tRUN2\tBIO1\tSampleAccession"));
    assert!(!status.contains("DOWNLOAD_FAILED\t2"));
    let mut historical = db.get_run("RUN1").unwrap().unwrap();
    historical.run_accession = "RUN9".into();
    historical.state = RunState::QuantDone;
    db.upsert_run(&historical).unwrap();
    success(root, &["status"]);
    assert!(
        db.eligibility("RUN9").unwrap().is_none(),
        "inactive history must not cause unrelated QC invalidation"
    );
    assert_eq!(
        project_stage(&db, "normalize").state,
        ProjectStageState::Done
    );
    success(root, support::native::CORR_TOPK_DEFAULT_GENES);
    let count = db.list_job_attempts(1000).unwrap().len();
    success(root, &["download"]);
    assert_eq!(
        db.list_job_attempts(1000).unwrap().len(),
        count,
        "inactive failed downloads must not be retried"
    );
    assert_eq!(run_state(&db, "RUN1"), RunState::DownloadFailed);
}

#[test]
fn technical_runs_pool_into_one_sample_and_conflicting_metadata_cannot_publish() {
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    success(root, &["normalize"]);
    let previous = project_head(&db, OutputGroup::De);
    let mut duplicate = db.get_run("RUN2").unwrap().unwrap();
    duplicate.sample_accession = db.get_run("RUN1").unwrap().unwrap().sample_accession;
    db.upsert_run(&duplicate).unwrap();
    let previous_counts = read_matrix_tsv(
        &previous
            .paths(&paths)
            .unwrap()
            .de_project_dir(db.project_id())
            .join("gene_counts.h5"),
    )
    .unwrap();
    success(root, &["normalize"]);
    let pooled = project_head(&db, OutputGroup::De);
    let counts = read_matrix_tsv(
        &pooled
            .paths(&paths)
            .unwrap()
            .de_project_dir(db.project_id())
            .join("gene_counts.h5"),
    )
    .unwrap();
    assert_eq!(
        counts.col_ids,
        ["BIO0", "BIO2", "BIO3", "BIO4", "BIO5", "BIO6", "BIO7"]
    );
    for (row, old) in counts.values.iter().zip(&previous_counts.values) {
        assert_eq!(
            row[0],
            old[0] + old[1],
            "fractional contributions must be pooled before biological-sample fitting"
        );
    }
    let descriptor: serde_json::Value = serde_json::from_slice(
        &std::fs::read(
            pooled
                .paths(&paths)
                .unwrap()
                .de_project_dir(db.project_id())
                .join("rnaa_deseq2_request.json"),
        )
        .unwrap(),
    )
    .unwrap();
    assert_eq!(
        descriptor["request"]["parameters"]["sample_plan"]["samples"][0]["runs"],
        serde_json::json!(["RUN1", "RUN2"])
    );
    success(root, &["normalize"]);
    assert_eq!(
        project_head(&db, OutputGroup::De).generation_id,
        pooled.generation_id
    );
    success(
        root,
        &crate::support::commands::corr_with_default_genes("~ condition", "edges:topk=5"),
    );
    let sheet = std::fs::read_to_string(paths.samplesheet_path()).unwrap();
    let biological_matrix = pooled
        .paths(&paths)
        .unwrap()
        .de_project_dir(db.project_id())
        .join("vst.h5");
    let custom_biological_matrix = root.join("custom_biological_samples.tsv");
    self::support::tables::export_matrix(&biological_matrix, &custom_biological_matrix).unwrap();
    success(
        root,
        &[
            "corr",
            "--matrix",
            custom_biological_matrix.to_str().unwrap(),
            "--adjust",
            "residualize",
            "--model",
            "~ condition",
        ],
    );
    let mut run_matrix = previous_counts.clone();
    run_matrix.col_ids = (1..=8).map(|i| format!("RUN{i}")).collect();
    let run_matrix_path = root.join("custom_runs.tsv");
    rnaa_formats::matrix::fixture::write_matrix_tsv(&run_matrix_path, &run_matrix).unwrap();
    fails_with_condition(
        root,
        &[
            "corr",
            "--matrix",
            run_matrix_path.to_str().unwrap(),
            "--adjust",
            "none",
        ],
        Condition::InvalidInput,
    );
    std::fs::write(
        paths.samplesheet_path(),
        sheet.replace("RUN2\tA", "RUN2\tB"),
    )
    .unwrap();
    fails_with_condition(root, &["normalize"], Condition::InvalidInput);
    assert_eq!(
        project_head(&db, OutputGroup::De).generation_id,
        pooled.generation_id
    );
    std::fs::write(paths.samplesheet_path(), sheet).unwrap();
    duplicate
        .metadata
        .insert("biological_sample_id".into(), "independent RUN2".into());
    db.upsert_run(&duplicate).unwrap();
    success(root, &["normalize"]);
    db.add_input("condition=A", InputType::FilterInclude)
        .unwrap();
    let before = project_head(&db, OutputGroup::De);
    assert!(!command(root, &["normalize"]).status.success());
    let status = checked_output(root, &["status"]);
    assert!(String::from_utf8_lossy(&status.stdout).contains("cohort_ready\tno"));
    let report = json_output(root, &["status", "--json"]);
    assert_eq!(report["cohort"]["ready"], false);
    assert!(report["cohort"]["reason"].as_str().is_some());
    assert!(report["progress"].is_null());
    assert!(report["active_runs"].is_null());
    assert!(report["state_counts"].is_null());
    assert!(report["qc_failed"].is_null());
    assert_eq!(
        project_head(&db, OutputGroup::De).generation_id,
        before.generation_id
    );
}

#[test]
fn explicit_current_matrix_uses_its_proven_contributors_despite_inactive_same_sample_history() {
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    let mut run = db.get_run("RUN2").unwrap().unwrap();
    run.sample_accession = db.get_run("RUN1").unwrap().unwrap().sample_accession;
    run.metadata
        .insert("archive_note".into(), "n".repeat(2 * 1024 * 1024));
    db.upsert_run(&run).unwrap();
    select_initial_cohort(&db, &["RUN2"]);
    success(root, &["normalize"]);
    let matrix = crate::support::catalog::published_vst(&paths, &db);
    let samples = read_matrix_tsv(&matrix).unwrap().col_ids;
    assert_eq!(samples.len(), 7);
    assert!(samples.contains(&"BIO0".into()));
    success(
        root,
        &[
            "corr",
            "--matrix",
            matrix.to_str().unwrap(),
            "--adjust",
            "residualize",
            "--model",
            "~ condition",
            "--out",
            "edges:topk=5",
        ],
    );
    let custom = root.join("custom-vst.h5");
    std::fs::copy(&matrix, &custom).unwrap();
    fails_with_condition(
        root,
        &[
            "corr",
            "--matrix",
            custom.to_str().unwrap(),
            "--adjust",
            "none",
        ],
        Condition::InvalidInput,
    );
    assert_eq!(run_state(&db, "RUN2"), RunState::QuantDone);
}
