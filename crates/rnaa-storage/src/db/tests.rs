use super::*;
use crate::test_support::project_stage;
use crate::{
    ArtifactRecord, LibraryLayout, ProjectStageState, RemoteFile, RemoteFileKind, RunRecord,
    RunState, test_support::run_record,
};
use std::collections::BTreeMap;
use std::fs;
use tempfile::TempDir;

fn paired_run(db: &Database) -> RunRecord {
    RunRecord {
        study_accession: "SRP1".to_string(),
        source_study_accession: Some("PRJNA1".to_string()),
        sample_accession: Some("SRS1".to_string()),
        experiment_accession: Some("SRX1".to_string()),
        library_layout: LibraryLayout::Paired,
        instrument_platform: Some("ILLUMINA".to_string()),
        instrument_model: Some("HiSeq".to_string()),
        ..run_record(db, "SRR1", RunState::Resolved)
    }
}

#[test]
fn run_state_transitions_are_persisted() {
    let temp = TempDir::new().unwrap();
    let config = ProjectConfig::default();
    let db = Database::create(temp.path(), &config).unwrap();
    let run = paired_run(&db);
    db.upsert_run(&run).unwrap();

    db.set_run_state("SRR1", RunState::Downloading, None)
        .unwrap();
    db.set_run_state("SRR1", RunState::Verified, None).unwrap();

    let persisted = db.get_run("SRR1").unwrap().unwrap();
    assert_eq!(persisted.state, RunState::Verified);
}

#[test]
fn analysis_invalidation_preserves_the_callers_stage_scope() -> Result<()> {
    use AnalysisInvalidation::{All, Completed, Existing};
    use ProjectStageState::{Done, Failed, Pending};

    let (_root, db) = crate::test_support::temp_project()?;
    db.set_project_stage_state("normalize", Done, None)?;
    db.set_project_stage_state("deseq2", Failed, Some("fit failed"))?;
    db.set_project_stage_state("refs", Done, None)?;
    let states = || {
        Ok::<_, anyhow::Error>(
            db.list_project_stage_states()?
                .into_iter()
                .map(|row| (row.stage, (row.state, row.last_error)))
                .collect::<BTreeMap<_, _>>(),
        )
    };
    assert!(db.invalidate_analysis(Completed, "reference unavailable")?);
    let current = states()?;
    assert_eq!(
        current["normalize"],
        (Pending, Some("reference unavailable".into()))
    );
    assert_eq!(current["deseq2"], (Failed, Some("fit failed".into())));
    assert!(!current.contains_key("corr"));
    assert!(!db.invalidate_analysis(Completed, "reference unavailable")?);
    db.invalidate_analysis(Existing, "inputs changed")?;
    let current = states()?;
    assert_eq!(current["deseq2"], (Pending, Some("inputs changed".into())));
    assert!(!current.contains_key("corr"));
    db.invalidate_analysis(All, "quantified cohort changed")?;
    let current = states()?;
    assert_eq!(
        current["corr"],
        (Pending, Some("quantified cohort changed".into()))
    );
    assert_eq!(current["refs"], (Done, None));
    Ok(())
}

#[test]
fn upsert_run_preserves_existing_state_for_resolve_refresh() {
    let temp = TempDir::new().unwrap();
    let config = ProjectConfig::default();
    let db = Database::create(temp.path(), &config).unwrap();
    let mut run = RunRecord {
        metadata: BTreeMap::from([("condition".to_string(), "A".to_string())]),
        ..paired_run(&db)
    };
    db.upsert_run(&run).unwrap();
    db.set_run_state("SRR1", RunState::QuantDone, None).unwrap();

    run.metadata
        .insert("condition".to_string(), "B".to_string());
    run.remote_files = vec![RemoteFile {
        url: "https://example.invalid/reads/SRR1_1.fastq.gz".into(),
        md5: Some("bf93681562b1c14af9238b36d7e1fa9d".into()),
        bytes: Some(1024),
        kind: RemoteFileKind::FastqR1,
        basename: "SRR1_1.fastq.gz".into(),
    }];
    run.state = RunState::Resolved;
    run.updated_at = now_rfc3339();
    db.upsert_run(&run).unwrap();

    let persisted = db.get_run("SRR1").unwrap().unwrap();
    assert_eq!(persisted.state, RunState::QuantDone);
    assert_eq!(persisted.remote_files, run.remote_files);
    assert_eq!(
        persisted.metadata.get("condition").map(String::as_str),
        Some("B")
    );
}

#[test]
fn normalized_run_metadata_is_persisted_and_queryable() -> anyhow::Result<()> {
    let temp = TempDir::new().unwrap();
    let config = ProjectConfig::default();
    let db = Database::create(temp.path(), &config).unwrap();
    let mut run = RunRecord {
        metadata: BTreeMap::from([
            ("condition".to_string(), "A".to_string()),
            ("batch".to_string(), "B1".to_string()),
            (
                "ena_library_source".to_string(),
                "TRANSCRIPTOMIC".to_string(),
            ),
        ]),
        ..paired_run(&db)
    };
    db.upsert_run(&run)?;

    let db = Database::open(temp.path()).unwrap();
    let persisted = db.get_run("SRR1").unwrap().unwrap();
    assert_eq!(
        persisted.metadata.get("condition").map(String::as_str),
        Some("A")
    );
    assert_eq!(
        persisted.metadata.get("batch").map(String::as_str),
        Some("B1")
    );
    assert_eq!(
        db.list_metadata_columns().unwrap(),
        vec![
            "batch".to_string(),
            "condition".to_string(),
            "ena_library_source".to_string()
        ]
    );
    run.metadata.clear();
    db.upsert_run(&run)?;
    assert!(db.get_run("SRR1")?.unwrap().metadata.is_empty());
    assert!(db.list_runs()?[0].metadata.is_empty());
    assert!(
        db.selected_runs(["SRR1"].into_iter())?[0]
            .metadata
            .is_empty()
    );
    Ok(())
}

#[test]
fn artifact_blob_linkage_is_persisted() {
    let temp = TempDir::new().unwrap();
    let config = ProjectConfig::default();
    let db = Database::create(temp.path(), &config).unwrap();
    let artifact_path = temp.path().join("quant").join("SRR1").join("abundance.h5");
    fs::create_dir_all(artifact_path.parent().unwrap()).unwrap();
    fs::write(&artifact_path, b"test").unwrap();

    db.record_artifact(&ArtifactRecord {
        project_id: db.project_id().to_string(),
        run_accession: Some("SRR1".to_string()),
        kind: crate::model::ArtifactKind::QuantAbundanceH5,
        path: artifact_path.display().to_string(),
        blob_id: Some("sha256:abc123".into()),
        shared_path: Some("/tmp/shared/blobs/sha256/ab/c1/abc123".into()),
        checksum_type: "sha256".to_string(),
        checksum: "abc123".to_string(),
        bytes: 4,
        created_at: now_rfc3339(),
    })
    .unwrap();

    let artifacts = db.list_artifacts_for_run(Some("SRR1")).unwrap();
    assert_eq!(artifacts.len(), 1);
    assert_eq!(artifacts[0].blob_id.as_deref(), Some("sha256:abc123"));
    assert_eq!(
        artifacts[0].shared_path.as_deref(),
        Some("/tmp/shared/blobs/sha256/ab/c1/abc123")
    );
}

#[test]
fn project_stage_states_are_persisted() {
    let temp = TempDir::new().unwrap();
    let config = ProjectConfig::default();
    let db = Database::create(temp.path(), &config).unwrap();

    db.set_project_stage_state("normalize", ProjectStageState::Running, None)
        .unwrap();
    db.set_project_stage_state("normalize", ProjectStageState::Failed, Some("interrupted"))
        .unwrap();

    let stage = project_stage(&db, "normalize").unwrap();
    assert_eq!(stage.state, ProjectStageState::Failed);
    assert_eq!(stage.last_error.as_deref(), Some("interrupted"));
}
