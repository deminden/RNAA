//! Admit metadata and complete write work without retaining decoded plans
//! through a capacity wait.
use super::{MIB, Request, Selection, Validation, inspection};
use crate::context::{ProjectCtx, StageCtx};
use anyhow::{Context, Result};
use rnaa_formats::matrix_h5::MatrixReader;
use rnaa_stages::matrix_io::MatrixReadAdmission;
use rnaa_storage::{
    ArtifactKind, Database,
    error::Condition,
    generations::OutputGroup,
    resources::{ResourceRequest, ResourceReservation},
};

pub(super) struct Admitted {
    pub db: Database,
    pub work: ResourceReservation,
    pub plan: inspection::Plan,
}
pub(super) fn admit(ctx: StageCtx<'_>, request: &Request<'_>) -> Result<Admitted> {
    let StageCtx {
        project: ProjectCtx { paths, db, config },
        resources,
        fence,
    } = ctx;
    let check_cohort = request.validation >= Validation::Cohort;
    let mut metadata = if matches!(request.selection, Selection::Transcripts) {
        db.quant_metadata_plan()?
    } else {
        db.analysis_metadata_plan(check_cohort)?
    };
    if check_cohort {
        metadata = metadata.with_config_file(&paths.config_path)?;
    }
    let memory = metadata.memory_bytes;
    let largest_edge = if request.selection.includes(ArtifactKind::CorrEdges) {
        db.largest_native_artifact_bytes(ArtifactKind::CorrEdges)?
    } else {
        0
    };
    let mut estimates = inspection::ProjectionEstimates::new(largest_edge);
    let external_matrix = if request.validation >= Validation::Design
        && request.selection.groups().contains(&OutputGroup::Corr)
        && let Some(path) = config.corr.matrix.as_deref()
        && db
            .generation_head(OutputGroup::Corr, db.project_id())?
            .is_some()
    {
        Some(MatrixReadAdmission::capture(path)?)
    } else {
        None
    };
    let external_memory = external_matrix
        .as_ref()
        .and_then(MatrixReadAdmission::native_bytes)
        .map_or(0, MatrixReader::inspection_memory);
    let inspection_memory = memory
        .checked_add(
            request
                .selection
                .format_inspection_memory()
                .max(estimates.edge_inspection_memory)
                .max(external_memory),
        )
        .context("export inspection memory estimate overflow")?;
    let bounded = db.with_inspection_limits(metadata.limits)?;
    let project = ProjectCtx::new(paths, &bounded, config);
    let inspect = resources.reserve(
        "inspect",
        ResourceRequest::on_disk(1, inspection_memory, paths.root.clone(), 4 * MIB),
        fence,
    )?;
    let mut capture = |verify_payloads| {
        inspection::capture(
            project,
            request,
            memory,
            fence,
            &mut estimates,
            external_matrix.as_ref(),
            verify_payloads,
        )
    };
    let plan = capture(false)?;
    let fingerprint = plan.fingerprint(fence)?;
    let write_request = plan.resources.clone();
    // Keep the request, fingerprint and scalar projection bounds across the wait.
    drop(plan);
    drop(inspect);
    let work = resources.reserve("write", write_request.clone(), fence)?;
    let plan = capture(true)?;
    if plan.resources != write_request || plan.fingerprint(fence)? != fingerprint {
        return Err(Condition::InputChanged
            .with_message("export inspection changed during resource admission; retry"));
    }
    db.append_event(
        request.mode.stage().as_str(),
        None,
        "export resources admitted",
        serde_json::json!({
            "phase": "write",
            "memory_bytes": write_request.memory_bytes,
            "inspection_memory_bytes": inspection_memory,
        }),
    )?;
    Ok(Admitted {
        db: bounded,
        work,
        plan,
    })
}
