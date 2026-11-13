//! Correlation sidecars have independent inspection and execution reservations.
use anyhow::{Context, Result};
use rnaa_core::{
    Database,
    resources::{ExecutionResources, ResourceRequest},
};
use rnaa_stages::corr::{
    CorrelationAnnotationPlan, annotate_correlation_with_plan_checked,
    preflight_correlation_annotations_checked,
};
use std::path::{Path, PathBuf};

pub(crate) fn annotate_corr_outputs(
    outputs: &[PathBuf],
    annotation_path: &Path,
    resources: &ExecutionResources,
    db: &Database,
) -> Result<(Vec<PathBuf>, Vec<rnaa_core::ManifestArtifact>)> {
    if !CorrelationAnnotationPlan::needed(outputs) {
        return Ok((Vec::new(), Vec::new()));
    }
    let inspection = resources.reserve(
        "annotation-inspect",
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: 64 * 1024 * 1024,
            disks: vec![],
        },
        &|| db.check_job(),
    )?;
    let plan =
        preflight_correlation_annotations_checked(outputs, annotation_path, &|| db.check_job())?;
    drop(inspection);
    let Some(plan) = plan else {
        return Ok((Vec::new(), Vec::new()));
    };
    let _annotation = resources
        .reserve(
            "annotate",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: plan.memory_bytes(),
                disks: plan.disk_requests(),
            },
            &|| db.check_job(),
        )
        .context("correlation annotation admission failed")?;
    db.append_event(
        "corr",
        None,
        "annotation resources admitted",
        serde_json::json!({
            "model":"correlation-sidecars-v1", "memory_bytes":plan.memory_bytes(),
            "output_bytes":plan.output_bytes(),
        }),
    )?;
    let paths = annotate_correlation_with_plan_checked(&plan, &|| db.check_job())?;
    let witnesses = paths
        .iter()
        .map(|path| {
            rnaa_core::ManifestArtifact::snapshot_checked("CORRELATION_ANNOTATION", path, || {
                db.check_job()
            })
        })
        .collect::<Result<Vec<_>>>()?;
    Ok((paths, witnesses))
}
