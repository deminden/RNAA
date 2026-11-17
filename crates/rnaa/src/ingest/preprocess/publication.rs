//! Final input views, source verification and QC publication share one allowance.
use super::*;
use anyhow::Context;
use rnaa_core::{
    ManifestArtifact, PreprocessArtifacts,
    resources::{ExecutionResources, ReservationOwner, ResourceRequest},
};

pub(super) fn publish(
    ctx: crate::context::StageCtx<'_>,
    run: &RunRecord,
    generation: &mut Generation,
    source: &Source,
    inputs: &[ManifestArtifact],
    artifacts: PreprocessArtifacts,
) -> Result<bool> {
    let crate::context::StageCtx { paths, db, config } = ctx;
    let check = || db.check_job();
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner {
            project_root: std::fs::canonicalize(&paths.root)?,
            attempt_id: generation.head().attempt_id.clone(),
            stage: "preprocess".into(),
            run_accession: Some(run.run_accession.clone()),
        },
    )?;
    let request = rnaa_stages::preprocess::request_from_inputs(run, inputs, config)?;
    let outputs = artifacts
        .fastqs
        .iter()
        .map(|file| (file.artifact_kind, file.path.clone()))
        .chain([
            (
                ArtifactKind::PreprocessReport,
                artifacts.report_json.clone(),
            ),
            (
                ArtifactKind::Manifest,
                artifacts.out_dir.join("rnaa_preprocess_manifest.json"),
            ),
        ])
        .collect::<Vec<_>>();
    let source_control = source.publication_control_bytes(&check)?;
    let control = rnaa_core::util::json_size_checked(
        &(run, config, inputs, &artifacts, &outputs, &request),
        &check,
    )?
    .checked_mul(32)
    .and_then(|n| n.checked_add(source_control))
    .and_then(|n| n.checked_add(128 * 1024))
    .context("preprocessing publication control overflow")?;
    // Native processing has returned and released its buffers/capacity. Inspect
    // only bounded paths/scalar sizes here; decode QC after full final admission.
    let inspection = resources.reserve(
        "publication.inspect",
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: (64 * 1024 * 1024_u64)
                .checked_add(control)
                .context("preprocessing final inspection overflow")?,
            ..Default::default()
        },
        &check,
    )?;
    let publication = rnaa_stages::payload_publication::prepare(
        db,
        generation,
        paths,
        config,
        rnaa_stages::payload_publication::Payload {
            outputs: &outputs,
            resources: &resources,
            claims: vec![inspection],
            control_bytes: control,
        },
        &check,
        &|bounded, work| {
            let _source = source.verify_current_admitted(bounded, run, config, work.clone())?;
            verify_settings(bounded, config)
        },
    )?;
    let prepared = prepare_preprocess_success(
        &publication.db,
        config,
        &run.run_accession,
        artifacts,
        Some(generation.head().generation_id.clone()),
    )?;
    let required = publication
        .records
        .iter()
        .filter(|r| r.bytes > 0)
        .map(|r| PathBuf::from(&r.path))
        .collect::<Vec<_>>();
    generation.seal_request(&required, &request, inputs)?;
    let outcome = if prepared.qc.gate_passed {
        JobOutcome::Succeeded
    } else {
        JobOutcome::Failed
    };
    let source_guard =
        source.verify_current_admitted(&publication.db, run, config, publication.allowance())?;
    verify_settings(&publication.db, config)?;
    publication.validate()?;
    generation.commit_outcome(
        &publication.records,
        |db| publication.register(db),
        |db| {
            publication.validate()?;
            source_guard.verify_catalog(db, run, config)?;
            verify_catalog(db, config)?;
            complete_preprocess(db, &run.run_accession, &prepared)
        },
        outcome,
        prepared.qc.gate_reason.as_deref(),
    )?;
    publication.finish()?;
    Ok(prepared.qc.gate_passed)
}
