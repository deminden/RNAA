//! Module validation and computation never wait while retaining decoded inputs.
use anyhow::Result;
use rnaa_core::{
    Database, ProjectPaths,
    model::AdjustedMatrix,
    resources::{DiskRequest, ExecutionResources, ResourceRequest},
};
use rnaa_stages::corr::{
    CorrelationLimits, ModuleGseaParams, ModuleGseaPlan, preflight_module_gsea_source_checked,
    run_module_gsea_with_plan_checked, validate_module_gsea_plan_checked,
};
use rnaa_stages::matrix_io::{self, MatrixReadAdmission};
use std::path::PathBuf;

pub(super) fn inspect_and_validate(
    resources: &ExecutionResources,
    matrix: &AdjustedMatrix,
    params: &ModuleGseaParams,
    limits: CorrelationLimits,
    threads: usize,
    db: &Database,
) -> Result<ModuleGseaPlan> {
    let admission = MatrixReadAdmission::capture(&matrix.matrix_path)?;
    let inspect = resources.reserve("module-inspect", admission.request()?, &|| db.check_job())?;
    let input = admission.snapshot_checked("ADJUSTED_MATRIX", &|| db.check_job())?;
    let plan =
        preflight_module_gsea_source_checked(&input, params, limits, threads, &|| db.check_job())?;
    drop(inspect);
    let _validation = resources.reserve(
        "module-validate",
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: plan.memory_bytes(),
            disks: matrix_io::scratch_disks(plan.matrix_input()),
        },
        &|| db.check_job(),
    )?;
    validate_module_gsea_plan_checked(matrix, &plan, &|| db.check_job())?;
    Ok(plan)
}

pub(super) fn run(
    resources: &ExecutionResources,
    matrix: &AdjustedMatrix,
    paths: &ProjectPaths,
    db: &Database,
    plan: &ModuleGseaPlan,
) -> Result<Vec<PathBuf>> {
    let _execution = resources.reserve(
        "modules",
        ResourceRequest {
            cpu_threads: plan.threads() as u64,
            memory_bytes: plan.memory_bytes(),
            disks: {
                let mut disks = matrix_io::scratch_disks(plan.matrix_input());
                disks.push(DiskRequest {
                    path: paths.corr_project_dir(db.project_id()),
                    bytes: plan.output_bytes(),
                });
                disks
            },
        },
        &|| db.check_job(),
    )?;
    db.append_event(
        "corr",
        None,
        "module resources admitted",
        serde_json::json!({
            "model":"module-graph-pca-fgsea-v1", "threads":plan.threads(),
            "memory_bytes":plan.memory_bytes(), "output_bytes":plan.output_bytes(),
        }),
    )?;
    run_module_gsea_with_plan_checked(matrix, paths, db.project_id(), plan, &|| db.check_job())
}
