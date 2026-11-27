//! Validate and run modules under one work claim.
use crate::context::{ProjectCtx, StageCtx};
use anyhow::{Context, Result};
use rnaa_stages::corr::{ModuleGseaPlan, ProducedTables, run_module_gsea};
use rnaa_storage::{
    generations::{Generation, GenerationMetadataPlan},
    resources::ResourceRequest,
};

pub(super) fn run(
    ctx: StageCtx<'_>,
    plan: &ModuleGseaPlan,
    generation: &Generation,
) -> Result<ProducedTables> {
    let StageCtx {
        project: ProjectCtx { paths, db, .. },
        resources,
        fence,
    } = ctx;
    let retained_memory_bytes = GenerationMetadataPlan::retained_process_memory(0);
    let memory_bytes = plan
        .memory_bytes()
        .checked_add(retained_memory_bytes)
        .context("module enrichment memory overflow")?;
    let _execution = resources.reserve(
        "modules",
        ResourceRequest::on_disk(
            plan.threads() as u64,
            memory_bytes,
            paths.corr_project_dir(db.project_id()),
            plan.output_bytes(),
        ),
        fence,
    )?;
    db.append_event(
        "corr",
        None,
        "module resources admitted",
        serde_json::json!({
            "model":"module-graph-pca-fgsea-v1", "threads":plan.threads(),
            "memory_bytes":memory_bytes, "retained_memory_bytes":retained_memory_bytes,
            "output_bytes":plan.output_bytes(),
        }),
    )?;
    run_module_gsea(paths, db.project_id(), plan, Some(generation), fence)
}
