use super::*;

fn single_run(project_id: &str) -> RunRecord {
    crate::test_support::run_record(
        project_id,
        "RUN1",
        LibraryLayout::Single,
        rnaa_storage::RunState::Verified,
    )
}

#[test]
fn upgraded_engine_cannot_reuse_prior_preprocessing_identity() -> anyhow::Result<()> {
    let run = single_run("test");
    let config = ProjectConfig::default();
    let current = request_from_inputs(&run, &[], &config);
    assert_eq!(current.engines["fasterp"], "0.4.0+rnaa.1");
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
        finished_at: String::new(),
        parameters: serde_json::to_value(scientific_parameters(&run))?,
        ..StageManifest::completed("preprocess", run.run_accession.clone(), String::new())
    };
    manifest.parameters["resource_execution"] = serde_json::json!({"engine": "fixture"});
    assert!(processing_identity_matches(&run, &manifest));
    manifest.parameters["unknown_policy"] = serde_json::json!(true);
    assert!(!processing_identity_matches(&run, &manifest));
    manifest
        .parameters
        .as_object_mut()
        .unwrap()
        .remove("unknown_policy");
    for previous in ["0.2.1", "0.2.1+git.dcca6ad25e23"] {
        manifest.parameters["engine_version"] = serde_json::json!(previous);
        assert!(!processing_identity_matches(&run, &manifest));
    }
    manifest.parameters = serde_json::to_value(scientific_parameters(&run))?;
    manifest.parameters["algorithm_version"] = serde_json::json!(3);
    assert!(!processing_identity_matches(&run, &manifest));
    Ok(())
}

#[test]
fn bypass_records_metrics_and_cancellation_preserves_existing_outputs() -> Result<()> {
    use rnaa_storage::{
        Database, RunState,
        error::{Condition, condition},
        generations::{Generation, OutputGroup},
        jobs::{JobLease, JobStage},
    };
    let root = tempfile::tempdir()?;
    let mut config = ProjectConfig::default();
    config.quant.preprocess_strict = false;
    let db = Database::create(root.path(), &config)?;
    let run = single_run(db.project_id());
    db.upsert_run(&run)?;
    let lease = JobLease::try_acquire(
        &db,
        JobStage::Preprocess,
        Some(&run.run_accession),
        &[RunState::Verified],
    )?
    .context("acquire preprocessing lease")?;
    let generation = Generation::begin(&lease.database(), OutputGroup::Preprocess)?;
    let raw_path = root.path().join("original.fastq");
    fs::write(&raw_path, b"@read\nA\n+\nI\n")?;
    let inputs = [ManifestArtifact::snapshot("FASTQ_SINGLE", &raw_path)?];
    let output = generation.head().preprocess_dir();
    fs::create_dir_all(&output)?;
    let incomplete = output.join("trimmed.fastq.gz");
    fs::write(&incomplete, b"incomplete output")?;
    let published_output = bypass(
        &run,
        &generation,
        &config,
        &inputs,
        "engine failure",
        &Fence::never(),
    )?;
    let manifest_path = &published_output.manifest.path;
    let published = fs::read(manifest_path)?;
    assert!(!incomplete.exists());
    let manifest: StageManifest = serde_json::from_slice(&published)?;
    assert!(recorded_bypass(&manifest));
    assert_eq!(manifest.parameters["engine_error"], "engine failure");
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(&published_output.report.path)?)?;
    assert!(report.get("engine_error").is_none());
    assert_eq!(manifest.input_artifacts, inputs);
    assert_eq!(
        manifest.output_artifacts,
        std::slice::from_ref(&published_output.report)
    );
    for witness in [&published_output.report, &published_output.manifest] {
        assert!(witness.matches_file()?);
    }
    assert!(
        manifest.parameters["execution_metrics"]["wall_ns"]
            .as_u64()
            .unwrap()
            > 0
    );

    let cancelled = || Err(Condition::Cancelled.into());
    let result = bypass(
        &run,
        &generation,
        &config,
        &inputs,
        "another error",
        &Fence::new(&cancelled),
    );
    assert_eq!(condition(&result.unwrap_err()), Some(Condition::Cancelled));
    assert_eq!(fs::read(manifest_path)?, published);

    #[cfg(unix)]
    {
        let run_dir = output.parent().unwrap();
        let relocated = root.path().join("relocated");
        fs::rename(run_dir, &relocated)?;
        std::os::unix::fs::symlink(&relocated, run_dir)?;
        let error = bypass(
            &run,
            &generation,
            &config,
            &inputs,
            "another error",
            &Fence::never(),
        )
        .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InputChanged));
        assert_eq!(fs::read(manifest_path)?, published);
        fs::remove_file(run_dir)?;
        fs::rename(relocated, run_dir)?;
    }
    // Sealing writes the on-disk marker before changing the catalog state.
    fs::write(
        generation.head().payload_path.with_file_name("seal.json"),
        b"{}",
    )?;
    assert!(
        bypass(
            &run,
            &generation,
            &config,
            &inputs,
            "error",
            &Fence::never()
        )
        .is_err()
    );
    assert_eq!(fs::read(manifest_path)?, published);
    Ok(())
}
