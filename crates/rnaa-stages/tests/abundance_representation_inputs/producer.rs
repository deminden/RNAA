//! Controlled sealed legacy quantification records, not claimed quantifier runs.
use anyhow::{Context, Result};
use rnaa_core::{
    ArtifactKind, ArtifactRecord, Database, LibraryLayout, ManifestArtifact, RunRecord, RunState,
    StageManifest,
    generations::{Generation, GenerationHead, OutputGroup},
    jobs::{JobLease, JobOutcome},
    util::{now_rfc3339, write_json_pretty},
};
use std::{collections::BTreeMap, fs};

pub fn publish(db: &Database, run: &str, text: &str) -> Result<(GenerationHead, ManifestArtifact)> {
    db.upsert_run(&RunRecord {
        project_id: db.project_id().into(),
        study_accession: "controlled-reader-fixture".into(),
        source_study_accession: None,
        run_accession: run.into(),
        sample_accession: None,
        experiment_accession: None,
        library_layout: LibraryLayout::Single,
        instrument_platform: None,
        instrument_model: None,
        remote_files: vec![],
        metadata: Default::default(),
        state: RunState::Verified,
        last_error: None,
        updated_at: now_rfc3339(),
    })?;
    let request = rnaa_core::fingerprint::StageRequest {
        schema_version: 1,
        stage: "quant".into(),
        algorithm_version: 1,
        engines: BTreeMap::from([("kallistors".into(), "0.6.0".into())]),
        parameters: serde_json::json!({"controlled_storage_fixture":true,"run":run}),
        inputs: vec![],
        dependencies: BTreeMap::new(),
    };
    let mut lease = JobLease::try_acquire(
        db,
        rnaa_core::jobs::JobStage::Quant,
        Some(run),
        &[RunState::Verified],
    )?
    .context("fixture quant lease missing")?;
    let owned = lease.database();
    owned.set_job_request(&request.digest()?)?;
    let mut generation = Generation::begin(&owned, OutputGroup::Quant, "quant")?;
    let directory = generation.head().payload_path.join("quant");
    fs::create_dir_all(&directory)?;
    let data = directory.join("abundance.tsv");
    fs::write(&data, text)?;
    let original = ManifestArtifact::snapshot(ArtifactKind::QuantAbundanceTsv.as_str(), &data)?;
    let manifest = directory.join("rnaa_quant_manifest.json");
    write_json_pretty(
        &manifest,
        &StageManifest {
            schema_version: 1,
            stage: "quant".into(),
            id: run.into(),
            started_at: now_rfc3339(),
            finished_at: now_rfc3339(),
            parameters: serde_json::json!({"engine":"kallistors","engine_version":"0.6.0","request":request,"request_sha256":request.digest()?}),
            tool_versions: request.engines.clone(),
            input_artifacts: vec![],
            output_artifacts: vec![original.clone()],
            notes: vec![
                "Controlled storage/reader fixture; no quantifier execution inferred".into(),
            ],
        },
    )?;
    let records = [
        (ArtifactKind::QuantAbundanceTsv, data.clone()),
        (ArtifactKind::Manifest, manifest.clone()),
    ]
    .into_iter()
    .map(|(kind, path)| {
        let source = ManifestArtifact::snapshot(kind.as_str(), &path)?;
        Ok(ArtifactRecord {
            project_id: db.project_id().into(),
            run_accession: Some(run.into()),
            kind,
            path: source.path,
            blob_id: None,
            shared_path: None,
            checksum_type: source.checksum_type,
            checksum: source.checksum,
            bytes: source.bytes,
            created_at: now_rfc3339(),
        })
    })
    .collect::<Result<Vec<_>>>()?;
    generation.seal_request(&[data, manifest], &request, &[])?;
    generation.commit(&records, |_| Ok(()))?;
    let head = generation.head().clone();
    lease.finish(JobOutcome::Succeeded, None)?;
    Ok((head, original))
}
