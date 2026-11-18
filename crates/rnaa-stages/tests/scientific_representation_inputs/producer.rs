//! Controlled sealed legacy matrix records. These are storage fixtures, not a fitted DE result.
use anyhow::{Context, Result};
use rnaa_core::{
    ArtifactKind, ArtifactRecord, Database, ManifestArtifact, StageManifest,
    generations::{Generation, GenerationHead, OutputGroup},
    jobs::{JobLease, JobOutcome},
    util::{now_rfc3339, write_json_pretty},
};
use std::{collections::BTreeMap, fs};
pub fn publish(
    db: &Database,
    annotated: bool,
    text: &str,
) -> Result<(GenerationHead, ManifestArtifact)> {
    let request = rnaa_core::fingerprint::StageRequest {
        schema_version: 1,
        stage: "deseq2".into(),
        algorithm_version: 1,
        engines: BTreeMap::from([("rsdeseq2".into(), "0.4.0".into())]),
        parameters: serde_json::json!({"controlled_storage_fixture":true}),
        inputs: vec![],
        dependencies: BTreeMap::new(),
    };
    let mut lease = JobLease::try_acquire(db, rnaa_core::jobs::JobStage::Deseq2, None, &[])?
        .context("fixture lease missing")?;
    let owned = lease.database();
    owned.set_job_request(&request.digest()?)?;
    let mut generation = Generation::begin(&owned, OutputGroup::De, "deseq2")?;
    let data = generation
        .head()
        .payload_path
        .join("de")
        .join(if annotated {
            "vst_annotated.tsv"
        } else {
            "vst.tsv"
        });
    fs::write(&data, text)?;
    let original = ManifestArtifact::snapshot("VST", &data)?;
    let manifest = data.parent().unwrap().join("deseq2_manifest.json");
    write_json_pretty(
        &manifest,
        &StageManifest {
            schema_version: 1,
            stage: "deseq2".into(),
            id: db.project_id().into(),
            started_at: now_rfc3339(),
            finished_at: now_rfc3339(),
            parameters: serde_json::json!({"de_engine":"rsdeseq2","de_engine_version":"0.4.0","result_policies":{},"request":request,"request_sha256":request.digest()?}),
            tool_versions: request.engines.clone(),
            input_artifacts: vec![],
            output_artifacts: vec![ManifestArtifact::snapshot("DE_OUTPUT", &data)?],
            notes: vec![
                "Controlled scientific reader fixture; no new scientific fit inferred".into(),
            ],
        },
    )?;
    let records = [
        (ArtifactKind::Vst, data.clone()),
        (ArtifactKind::Manifest, manifest.clone()),
    ]
    .into_iter()
    .map(|(kind, path)| {
        let file = ManifestArtifact::snapshot(kind.as_str(), &path)?;
        Ok(ArtifactRecord {
            project_id: db.project_id().into(),
            run_accession: None,
            kind,
            path: file.path,
            blob_id: None,
            shared_path: None,
            checksum_type: file.checksum_type,
            checksum: file.checksum,
            bytes: file.bytes,
            created_at: now_rfc3339(),
        })
    })
    .collect::<Result<Vec<_>>>()?;
    generation.seal_request(&[data.clone(), manifest], &request, &[])?;
    generation.commit(&records, |_| Ok(()))?;
    let head = generation.head().clone();
    lease.finish(JobOutcome::Succeeded, None)?;
    drop(generation);
    drop(lease);
    Ok((head, original))
}
