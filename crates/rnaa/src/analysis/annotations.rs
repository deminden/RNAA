//! Correlation sidecars have independent inspection and execution reservations.
use crate::context::{ProjectCtx, StageCtx};
use anyhow::{Context, Result};
use rnaa_stages::corr::{
    CorrelationAnnotationPlan, annotate_correlation_with_plan_checked,
    preflight_correlation_annotations_checked,
};
use rnaa_storage::{
    generations::{Generation, GenerationMetadataPlan},
    model::StageOutput,
    resources::ResourceRequest,
};
use std::path::{Path, PathBuf};

pub(crate) fn annotate_corr_outputs(
    ctx: StageCtx<'_>,
    outputs: &[PathBuf],
    annotation_path: &Path,
    generation: &Generation,
    resident_bytes: u64,
) -> Result<(Vec<StageOutput>, Vec<rnaa_storage::ManifestArtifact>)> {
    if !CorrelationAnnotationPlan::needed(outputs) {
        return Ok((Vec::new(), Vec::new()));
    }
    let StageCtx {
        project: ProjectCtx { db, .. },
        resources,
        fence,
    } = ctx;
    let inspection = resources.reserve(
        "annotation-inspect",
        ResourceRequest::compute(
            1,
            GenerationMetadataPlan::PROCESS_MEMORY_BYTES
                .checked_add(resident_bytes)
                .context("correlation annotation inspection memory overflow")?,
        ),
        fence,
    )?;
    let plan = preflight_correlation_annotations_checked(outputs, annotation_path, fence)?;
    drop(inspection);
    let Some(plan) = plan else {
        return Ok((Vec::new(), Vec::new()));
    };
    let memory = plan
        .memory_bytes()
        .checked_add(resident_bytes)
        .context("correlation annotation memory overflow")?;
    let _annotation = resources
        .reserve(
            "annotate",
            ResourceRequest::new(1, memory, plan.disk_requests()),
            fence,
        )
        .context("correlation annotation admission failed")?;
    db.append_event(
        "corr",
        None,
        "annotation resources admitted",
        serde_json::json!({
            "model":"correlation-sidecars-v1", "memory_bytes":memory,
            "output_bytes":plan.output_bytes(),
        }),
    )?;
    let outputs = annotate_correlation_with_plan_checked(&plan, fence)?;
    generation.protect_payload_files(outputs.iter().map(|(_, path)| path.as_path()), fence)?;
    let witnesses = outputs
        .iter()
        .map(|(_, path)| {
            rnaa_storage::ManifestArtifact::snapshot_checked("CORRELATION_ANNOTATION", path, fence)
        })
        .collect::<Result<Vec<_>>>()?;
    Ok((outputs, witnesses))
}
