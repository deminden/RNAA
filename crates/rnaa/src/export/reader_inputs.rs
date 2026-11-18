//! Admit metadata and complete write work without retaining decoded plans
//! through a capacity wait.
use super::{MIB, Request, Selection, inspection};
use anyhow::{Result, bail};
use rnaa_core::{
    Database, ProjectConfig, ProjectPaths,
    resources::{DiskRequest, ExecutionResources, ResourceRequest, ResourceReservation},
};

pub(super) struct Admitted {
    pub db: Database,
    pub work: ResourceReservation,
    pub plan: inspection::Plan,
}
pub(super) fn admit(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    request: &Request<'_>,
    resources: &ExecutionResources,
) -> Result<Admitted> {
    let check = || db.check_job();
    let mut metadata = if matches!(request.selection, Selection::Transcripts) {
        db.quant_metadata_plan()?
    } else {
        db.analysis_metadata_plan_with_cohort(request.require_current_cohort)?
    };
    if request.require_current_cohort {
        metadata = metadata.with_config_file(&paths.config_path)?;
    }
    let memory = metadata.memory_bytes;
    let bounded = db.with_inspection_limits(metadata.limits)?;
    let inspect = resources.reserve(
        "inspect",
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: memory,
            disks: vec![DiskRequest {
                path: paths.root.clone(),
                bytes: 4 * MIB,
            }],
        },
        &check,
    )?;
    let plan = inspection::capture(paths, &bounded, config, request, memory)?;
    let fingerprint = plan.fingerprint()?;
    let write_request = plan.resources.clone();
    // Only the request and fingerprint survive the capacity wait, never
    // scientific rows or decoded manifests.
    drop(plan);
    drop(inspect);
    let work = resources.reserve("write", write_request.clone(), &check)?;
    let plan = inspection::capture(paths, &bounded, config, request, memory)?;
    if plan.resources != write_request || plan.fingerprint()? != fingerprint {
        bail!("export inspection changed during resource admission; retry");
    }
    Ok(Admitted {
        db: bounded,
        work,
        plan,
    })
}
