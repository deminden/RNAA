//! Controlled byte/metadata fixtures for the core authority boundary. Actual
//! published historical native producers are qualified separately.
use anyhow::{Context, Result};
use rnaa_core::{
    ArtifactKind, ArtifactRecord, Database, ManifestArtifact, RunState, StageManifest,
    generations::{
        Generation, GenerationHead, OutputGroup, representations::RepresentationSession,
    },
    jobs::{JobLease, JobOutcome},
    resources::{ExecutionResources, ReservationOwner, ResourceConfig},
    util::{now_rfc3339, write_json_pretty},
};
use std::{collections::BTreeMap, fs, path::Path, sync::Arc};

pub(super) fn publish(db: &Database) -> Result<GenerationHead> {
    publish_evidence(db, true, true, None)
}
pub(super) fn publish_evidence(
    db: &Database,
    indexed: bool,
    embedded: bool,
    rows: Option<usize>,
) -> Result<GenerationHead> {
    let request = rnaa_core::fingerprint::StageRequest {
        schema_version: 1,
        stage: "deseq2".into(),
        algorithm_version: 1,
        engines: BTreeMap::from([("rsdeseq2".into(), "0.4.0".into())]),
        parameters: match rows {
            Some(rows) => serde_json::json!({"fixture":true,"rows":rows}),
            None => serde_json::json!({"fixture":true}),
        },
        inputs: vec![],
        dependencies: BTreeMap::new(),
    };
    let mut lease = JobLease::try_acquire(
        db,
        rnaa_core::jobs::JobStage::Deseq2,
        None,
        &[RunState::Verified],
    )?
    .context("fixture lease missing")?;
    let owned = lease.database();
    owned.set_job_request(&request.digest()?)?;
    let mut generation = Generation::begin(&owned, OutputGroup::De, "deseq2")?;
    let dir = generation.head().payload_path.join("de");
    let plain = dir.join("gene_counts.tsv");
    let annotated = dir.join("gene_counts_annotated.tsv");
    let extra = dir.join("selected_matrix.tsv");
    fs::write(
        &plain,
        "gene_id\tgene_symbol\tgene_biotype\tgene_id\ng\t1\t2\t3\n",
    )?;

    fs::write(
        &annotated,
        "gene_id\tgene_symbol\tgene_biotype\ts\ng\tname\tprotein\t1\n",
    )?;
    if let Some(rows) = rows {
        use std::io::Write;
        let mut plain = fs::File::create(&plain)?;
        let mut annotated = fs::File::create(&annotated)?;
        writeln!(plain, "gene_id\tgene_symbol\tgene_biotype\tgene_id")?;
        writeln!(annotated, "gene_id\tgene_symbol\tgene_biotype\ts")?;
        for row in 0..rows {
            writeln!(plain, "g{row}\t1\t2\t3")?;
            writeln!(annotated, "g{row}\tname\tprotein\t1")?;
        }
    }
    fs::write(&extra, "gene_id\ts\ng\t1\n")?;
    let manifest = dir.join("deseq2_manifest.json");
    let mut parameters = serde_json::json!({"de_engine":"rsdeseq2","de_engine_version":"0.4.0","result_policies":{}});
    if embedded {
        parameters["request"] = serde_json::to_value(&request)?;
        parameters["request_sha256"] = request.digest()?.into();
    }
    write_json_pretty(
        &manifest,
        &StageManifest {
            schema_version: 1,
            stage: "deseq2".into(),
            id: db.project_id().into(),
            started_at: now_rfc3339(),
            finished_at: now_rfc3339(),
            parameters,
            tool_versions: BTreeMap::from([("rsdeseq2".into(), "0.4.0".into())]),
            input_artifacts: vec![],
            output_artifacts: vec![
                ManifestArtifact::snapshot("DE_OUTPUT", &plain)?,
                ManifestArtifact::snapshot("DE_OUTPUT", &annotated)?,
            ],
            notes: vec!["Controlled core metadata fixture; not a scientific fit".into()],
        },
    )?;
    let paths = vec![plain.clone(), annotated.clone(), extra, manifest.clone()];
    let records = [
        (ArtifactKind::Counts, plain),
        (ArtifactKind::Counts, annotated),
        (ArtifactKind::Manifest, manifest),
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
    if indexed {
        generation.seal_request(&paths, &request, &[])?;
    } else {
        generation.seal(&paths, &request.digest()?)?;
    }
    generation.commit(&records, |_| Ok(()))?;
    lease.finish(JobOutcome::Succeeded, None)?;
    Ok(generation.head().clone())
}
pub(super) fn resources(root: &Path) -> Result<ExecutionResources> {
    ExecutionResources::open(
        &ResourceConfig {
            pool_root: root.join("pool").display().to_string(),
            cpu_threads: 2,
            memory_mb: 1024,
            disk_headroom_mb: 0,
            wait_seconds: 1,
        },
        ReservationOwner {
            project_root: fs::canonicalize(root)?,
            attempt_id: "representation-authority-test".into(),
            stage: "representation-authority".into(),
            run_accession: None,
        },
    )
}
pub(super) fn session(
    db: &Database,
    resources: &ExecutionResources,
) -> Result<RepresentationSession> {
    let plan = db.representation_metadata_plan()?;
    let work = resources.reserve("metadata", plan.request(), &|| Ok(()))?;
    db.representation_session(plan, Arc::new(work))?
        .context("unexpected busy fixture")
}
