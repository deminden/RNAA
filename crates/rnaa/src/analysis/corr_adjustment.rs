//! Adjustment inspects and executes under independent shared reservations.
use anyhow::{Context, Result};
use rnaa_core::{
    AdjustedMatrix, Database, ProjectPaths,
    metadata::MetadataConfig,
    resources::{DiskRequest, ExecutionResources, ResourceRequest},
};
use rnaa_stages::matrix_io::{self, MatrixReadAdmission};
use rnaa_stages::{
    analysis_request::{AnalysisRequest, CorrOptions, FrozenCorrelationRequest},
    corr::{adjust_matrix_with_plan_checked, preflight_adjustment_source_checked},
};
use std::path::Path;
mod converted;

#[cfg(test)]
pub(super) fn adjust(
    resources: &ExecutionResources,
    matrix: &Path,
    sheet: &Path,
    request: &AnalysisRequest<CorrOptions>,
    schema: &MetadataConfig,
    paths: &ProjectPaths,
    db: &Database,
) -> Result<AdjustedMatrix> {
    adjust_source(
        resources,
        matrix,
        sheet,
        RequestSource::Resident(request),
        schema,
        paths,
        db,
    )
}

pub(super) fn adjust_frozen(
    resources: &ExecutionResources,
    matrix: &Path,
    sheet: &Path,
    request: &FrozenCorrelationRequest,
    schema: &MetadataConfig,
    paths: &ProjectPaths,
    db: &Database,
) -> Result<AdjustedMatrix> {
    adjust_source(
        resources,
        matrix,
        sheet,
        RequestSource::Frozen(request),
        schema,
        paths,
        db,
    )
}

enum RequestSource<'a> {
    #[cfg(test)]
    Resident(&'a AnalysisRequest<CorrOptions>),
    Frozen(&'a FrozenCorrelationRequest),
}
impl RequestSource<'_> {
    fn memory_bytes(&self) -> u64 {
        match self {
            #[cfg(test)]
            Self::Resident(_) => 0,
            Self::Frozen(request) => request.memory_bytes(),
        }
    }
    fn with<T>(
        &self,
        db: &Database,
        run: impl FnOnce(&AnalysisRequest<CorrOptions>) -> Result<T>,
    ) -> Result<T> {
        match self {
            #[cfg(test)]
            Self::Resident(request) => run(request),
            Self::Frozen(frozen) => {
                let request = frozen.load_checked(&|| db.check_job())?;
                run(&request)
            }
        }
    }
}
fn adjust_source(
    resources: &ExecutionResources,
    matrix: &Path,
    sheet: &Path,
    source: RequestSource<'_>,
    schema: &MetadataConfig,
    paths: &ProjectPaths,
    db: &Database,
) -> Result<AdjustedMatrix> {
    if let Some(adjusted) =
        converted::try_adjust(resources, matrix, sheet, &source, schema, paths, db)?
    {
        return Ok(adjusted);
    }
    let admission = MatrixReadAdmission::capture(matrix)?;
    let mut request = admission.request()?;
    request.memory_bytes = request
        .memory_bytes
        .checked_add(source.memory_bytes())
        .context("adjustment inspection memory overflow")?;
    let inspection = resources.reserve("adjust-inspect", request, &|| db.check_job())?;
    let matrix_source = admission.snapshot_checked("MATRIX", &|| db.check_job())?;
    let plan = source.with(db, |request| {
        let model = request.correlation_design();
        let plan =
            preflight_adjustment_source_checked(&matrix_source, sheet, model, schema, &|| {
                db.check_job()
            })?;
        if plan.genes() < 2 {
            anyhow::bail!("correlation requires at least two genes and two samples");
        }
        plan.verify_metadata_witness(&request.inputs)?;
        if !request.correlation_selects_genes() {
            let mut matrices = request.inputs.iter().filter(|input| input.kind == "MATRIX");
            let expected = matrices
                .next()
                .context("correlation request is missing its matrix witness")?;
            if matrices.next().is_some() {
                anyhow::bail!("correlation request has ambiguous matrix witnesses");
            }
            plan.verify_matrix_witness(expected)?;
        }
        Ok(plan)
    })?;
    let memory = plan
        .memory_bytes()
        .checked_add(source.memory_bytes())
        .context("adjustment execution memory overflow")?;
    db.append_event("corr", None, "adjustment resources planned", serde_json::json!({
        "model":"correlation-adjustment-v1", "memory_bytes":memory,
        "request_memory_bytes":source.memory_bytes(),
        "matrix_output_bytes":plan.matrix_output_bytes(), "model_output_bytes":plan.model_output_bytes(),
        "output_bytes":plan.output_bytes(),
    }))?;
    drop(inspection);
    let _adjustment = resources
        .reserve(
            "adjust",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: memory,
                disks: {
                    let mut disks = matrix_io::scratch_disks(plan.matrix_input());
                    disks.push(DiskRequest {
                        path: paths.corr_dir.clone(),
                        bytes: plan.output_bytes(),
                    });
                    disks
                },
            },
            &|| db.check_job(),
        )
        .context("correlation adjustment admission failed")?;
    db.append_event("corr", None, "adjustment resources admitted", serde_json::json!({
        "model":"correlation-adjustment-v1", "memory_bytes":memory,
        "request_memory_bytes":source.memory_bytes(),
        "matrix_output_bytes":plan.matrix_output_bytes(), "model_output_bytes":plan.model_output_bytes(),
        "output_bytes":plan.output_bytes(),
    }))?;
    let mut adjusted = source.with(db, |request| {
        adjust_matrix_with_plan_checked(&plan, request.correlation_design(), schema, paths, &|| {
            db.check_job()
        })
    })?;
    // Later stages consume by path. Release the ID allocations before their
    // reservation, rather than carrying them into the next admission wait.
    adjusted.genes = Vec::new();
    adjusted.samples = Vec::new();
    Ok(adjusted)
}

#[cfg(test)]
mod tests;
