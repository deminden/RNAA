use crate::support::catalog::eligibility;
use crate::support::catalog::preprocess_qc;
use crate::support::catalog::project_stage;
use crate::support::commands::{checked_output, command, success};
use crate::support::project::{artifact_record, run_record};
use crate::support::qc::publish_report;
use std::fs;

use rnaa_storage::config::ProjectConfig;
use rnaa_storage::model::{ArtifactKind, RunRecord};
use rnaa_storage::state::{ProjectStageState, RunState};
use rnaa_storage::{Database, Fence, eligibility::assess};
use tempfile::TempDir;

#[test]
fn status_preserves_download_state_and_refreshes_qc_from_sealed_reports() -> anyhow::Result<()> {
    use rnaa_storage::eligibility::EligibilityState;

    let temp = TempDir::new()?;
    let root = temp.path();
    success(root, &["init"]);
    let db = Database::open(root)?;
    let config_path = root.join("rnaa.toml");
    let mut config = ProjectConfig::load(&config_path)?;
    config.quant.preprocess = true;
    config.save(&config_path)?;
    let runs = ["FASTQ", "ARCHIVE", "MISSING"]
        .map(|run| run_record(db.project_id(), "STUDY", run, RunState::Resolved));
    db.upsert_runs(&runs)?;
    db.set_run_state("ARCHIVE", RunState::DownloadFailed, Some("transfer failed"))?;
    success(root, &["status", "--json"]);
    let missing = eligibility(&db, "MISSING");
    assert_eq!(
        missing.descriptor.state,
        EligibilityState::PreprocessRequired
    );

    for (run, role, name, payload) in [
        (
            "FASTQ",
            ArtifactKind::FastqSingle,
            "reads.fastq",
            "@r1\nACGT\n+\n!!!!\n",
        ),
        (
            "ARCHIVE",
            ArtifactKind::Sra,
            "archive.sra",
            "registered archive",
        ),
        (
            "FASTQ",
            ArtifactKind::PreprocessReport,
            "qc.json",
            r#"{"mode":"single","passed_reads":100,"failed_reads":0}"#,
        ),
    ] {
        let path = root.join(name);
        fs::write(&path, payload)?;
        db.record_artifact(&artifact_record(db.project_id(), Some(run), role, &path))?;
    }
    success(root, &["status", "--json"]);
    assert_eq!(db.run_state("FASTQ")?.unwrap(), RunState::Resolved);
    let archive = db.get_run_for_ingest("ARCHIVE")?.unwrap();
    assert_eq!(archive.state, RunState::DownloadFailed);
    assert_eq!(archive.last_error.as_deref(), Some("transfer failed"));
    assert_eq!(db.run_state("MISSING")?.unwrap(), RunState::Resolved);
    assert_eq!(
        eligibility(&db, "FASTQ").descriptor.state,
        EligibilityState::PreprocessRequired
    );
    db.set_run_state("FASTQ", RunState::Verified, None)?;
    publish_report(
        &db,
        "FASTQ",
        &root.join("reads.fastq"),
        r#"{"mode":"single","passed_reads":100,"failed_reads":0}"#,
    )?;
    success(root, &["status", "--json"]);
    assert_eq!(
        eligibility(&db, "FASTQ").descriptor.state,
        EligibilityState::Eligible
    );
    assert_eq!(eligibility(&db, "MISSING").decision_id, missing.decision_id);

    config.quant.preprocess = false;
    config.save(&config_path)?;
    success(root, &["status", "--json"]);
    assert_eq!(
        eligibility(&db, "MISSING").descriptor.state,
        EligibilityState::Eligible
    );
    Ok(())
}

#[test]
fn qc_reevaluate_invalidates_downstream_when_gate_outcome_changes() {
    let temp = TempDir::new().expect("failed to create tempdir");
    let root = temp.path();

    success(root, &["init"]);

    let db = Database::open(root).expect("failed to open database");
    let project_id = db.project().expect("failed to load project").project_id;

    let run = RunRecord {
        sample_accession: Some("SAMP_RUN1".to_string()),
        experiment_accession: Some("EXP_RUN1".to_string()),
        instrument_platform: Some("ILLUMINA".to_string()),
        instrument_model: Some("TEST".to_string()),
        ..run_record(&project_id, "SRPTEST", "RUN1", RunState::QuantDone)
    };
    db.upsert_run(&run).expect("failed to upsert run");

    let raw = root.join("raw.fastq");
    fs::write(&raw, b"@r1\nACGT\n+\n!!!!\n").unwrap();
    db.record_artifact(&artifact_record(
        &project_id,
        Some("RUN1"),
        ArtifactKind::FastqSingle,
        &raw,
    ))
    .unwrap();
    let report_path = publish_report(
        &db,
        "RUN1",
        &raw,
        r#"{
          "mode":"single",
          "threads":16,
          "summary":{"before_filtering":{"total_reads":100},"after_filtering":{"total_reads":70}},
          "filtering_result":{
            "passed_filter_reads":70,
            "low_quality_reads":20,
            "low_complexity_reads":0,
            "too_many_N_reads":0,
            "too_short_reads":10,
            "too_long_reads":0
          },
          "duplicated_reads":5,
          "duplication":{"rate":0.05},
          "adapter_cutting":{"adapter_trimmed_reads":40,"adapter_trimmed_bases":120}
        }"#,
    )
    .expect("failed to write preprocess report");

    let quant_dir = root.join("quant").join("RUN1").join("kallistors");
    fs::create_dir_all(&quant_dir).expect("failed to create quant dir");
    let run_info = quant_dir.join("run_info.json");
    fs::write(&run_info, br#"{"run":"RUN1"}"#).expect("failed to write run info");
    db.record_artifact(&artifact_record(
        &project_id,
        Some("RUN1"),
        ArtifactKind::QuantRunInfo,
        &run_info,
    ))
    .unwrap();

    let mut config = ProjectConfig::load(&root.join("rnaa.toml")).expect("failed to load config");
    config.quant.preprocess = true;
    let initial = assess(&db, &config, "RUN1", &Fence::never()).unwrap();
    assert!(initial.descriptor.eligible());
    db.record_eligibility("RUN1", &initial).unwrap();

    db.set_project_stage_state("deseq2", ProjectStageState::Done, None)
        .expect("failed to seed deseq2 stage");
    db.set_project_stage_state("corr", ProjectStageState::Done, None)
        .expect("failed to seed corr stage");

    config.quant.qc_gate.min_pass_rate = Some(0.80);
    config
        .save(&root.join("rnaa.toml"))
        .expect("failed to save config");
    db.set_project_config(&config)
        .expect("failed to persist config");

    let output = checked_output(root, &["qc", "reevaluate"]);
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert!(stdout.contains("qc_failed\t1"));
    assert!(stdout.contains("project_outputs_invalidated\tyes"));

    let run = db
        .list_runs()
        .expect("failed to list runs")
        .into_iter()
        .find(|item| item.run_accession == "RUN1")
        .expect("missing RUN1");
    assert_eq!(run.state, RunState::QuantDone);
    assert!(run.last_error.is_none());
    assert_eq!(
        eligibility(&db, "RUN1").descriptor.state,
        rnaa_storage::eligibility::EligibilityState::Rejected
    );

    let qc = preprocess_qc(&db, "RUN1");
    assert!(!qc.gate_passed);

    let deseq2_stage = project_stage(&db, "deseq2");
    let corr_stage = project_stage(&db, "corr");
    assert_eq!(deseq2_stage.state, ProjectStageState::Pending);
    assert_eq!(corr_stage.state, ProjectStageState::Pending);

    let status_output = checked_output(root, &["status"]);
    let status_stdout = String::from_utf8_lossy(&status_output.stdout);
    assert!(status_stdout.contains("runs_skipped_qc\t1"));
    let previous = preprocess_qc(&db, "RUN1");
    crate::support::shared_analysis::overwrite(
        &report_path,
        r#"{"mode":"single","passed_reads":100,"failed_reads":0}"#,
    );
    let corrupt = command(root, &["qc", "reevaluate"]);
    assert!(
        !corrupt.status.success(),
        "sealed reports require their registered digest"
    );
    let current = preprocess_qc(&db, "RUN1");
    assert_eq!(current.updated_at, previous.updated_at);
    assert!(!current.gate_passed);
}
