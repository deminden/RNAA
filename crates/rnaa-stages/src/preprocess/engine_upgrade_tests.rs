use super::*;

#[test]
fn upgraded_engine_cannot_reuse_prior_preprocessing_identity() -> anyhow::Result<()> {
    let run = RunRecord {
        project_id: "test".into(),
        study_accession: "study".into(),
        source_study_accession: None,
        run_accession: "RUN1".into(),
        sample_accession: None,
        experiment_accession: None,
        library_layout: LibraryLayout::Single,
        instrument_platform: None,
        instrument_model: None,
        remote_files: Vec::new(),
        metadata: Default::default(),
        state: rnaa_core::RunState::Verified,
        last_error: None,
        updated_at: String::new(),
    };
    let current = request_from_inputs(&run, &[], &ProjectConfig::default())?;
    assert_eq!(current.engines["fasterp"], "0.3.0+rnaa.1");
    for previous in ["0.2.1", "0.2.1+git.dcca6ad25e23"] {
        let mut old = current.clone();
        old.engines.insert("fasterp".into(), previous.into());
        assert_ne!(
            current.digest()?,
            old.digest()?,
            "engine identity alone must invalidate {previous}"
        );
    }
    let mut old_algorithm = current.clone();
    old_algorithm.algorithm_version = 3;
    assert_ne!(current.digest()?, old_algorithm.digest()?);

    let mut manifest = StageManifest {
        schema_version: 1,
        stage: "preprocess".into(),
        id: run.run_accession.clone(),
        started_at: String::new(),
        finished_at: String::new(),
        parameters: scientific_parameters(&run),
        tool_versions: Default::default(),
        input_artifacts: Vec::new(),
        output_artifacts: Vec::new(),
        notes: Vec::new(),
    };
    assert!(processing_identity_matches(&run, &manifest));
    for previous in ["0.2.1", "0.2.1+git.dcca6ad25e23"] {
        manifest.parameters["engine_version"] = serde_json::json!(previous);
        assert!(!processing_identity_matches(&run, &manifest));
    }
    manifest.parameters = scientific_parameters(&run);
    manifest.parameters["algorithm_version"] = serde_json::json!(3);
    assert!(!processing_identity_matches(&run, &manifest));
    Ok(())
}
