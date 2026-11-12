//! Current local analysis/history reuse and verified shared discovery backfill.
use super::inputs::bind_metadata;
use crate::{quality, reference};
use anyhow::Result;
use rnaa_core::{
    ContrastSpec, Database, ProjectConfig, ProjectPaths, RunRecord, generations::OutputGroup,
    references::ReferenceSelection,
};
use rnaa_stages::analysis_request::{AnalysisRequest, DeOptions, deseq_request_with_plan_checked};
use std::path::Path;

#[allow(clippy::too_many_arguments)]
pub(super) fn reconcile_current(
    paths: &ProjectPaths,
    db: &Database,
    runs: &[RunRecord],
    reference: &rnaa_core::model::ReferenceBundle,
    design: &str,
    contrasts: &[ContrastSpec],
    config: &ProjectConfig,
    store_contrasts: bool,
    samplesheet_path: &Path,
    eligibility: &quality::Snapshot,
    reference_guard: &ReferenceSelection,
    metadata_source: &rnaa_core::ManifestArtifact,
) -> Result<Option<(u64, u64)>> {
    let stage = if store_contrasts {
        "deseq2"
    } else {
        "normalize"
    };
    let input =
        rnaa_stages::corr::MetadataInputPlan::capture_checked(samplesheet_path, None, &|| {
            db.check_job()
        })?;
    let overhead = super::de_request::overhead(
        paths,
        reference,
        config,
        metadata_source,
        runs,
        eligibility,
        &|| db.check_job(),
    )?;
    if !super::de_request::cache_safe(&input, config, contrasts, overhead, &|| db.check_job())? {
        return Ok(None);
    }
    let mut request = deseq_request_with_plan_checked(
        paths,
        &input,
        reference,
        design,
        contrasts,
        config,
        stage,
        &|| db.check_job(),
    )?;
    eligibility.bind(&mut request)?;
    bind_metadata(&mut request, metadata_source)?;
    reference::bind(&mut request, reference_guard)?;
    reconcile_request(
        paths,
        db,
        runs,
        config,
        contrasts,
        stage,
        eligibility,
        reference_guard,
        &request,
    )
}

#[allow(clippy::too_many_arguments)]
pub(super) fn reconcile_request(
    paths: &ProjectPaths,
    db: &Database,
    runs: &[RunRecord],
    config: &ProjectConfig,
    contrasts: &[ContrastSpec],
    stage: &str,
    eligibility: &quality::Snapshot,
    reference_guard: &ReferenceSelection,
    request: &AnalysisRequest<DeOptions>,
) -> Result<Option<(u64, u64)>> {
    let data = super::shared_de::data_names(contrasts)?;
    let reused = super::reuse::AnalysisReuse {
        paths,
        db,
        config,
        runs,
        eligibility,
        reference: reference_guard,
        group: OutputGroup::De,
        stage,
    }
    .reconcile(request, |paths| {
        let directory = paths.de_project_dir(db.project_id());
        let scientific_manifest_path = directory.join("deseq2_manifest.json");
        let mut required = data
            .iter()
            .map(|name| directory.join(name))
            .collect::<Vec<_>>();
        required.extend([
            directory.join("model_design.json"),
            directory.join("sample_metadata.tsv"),
            scientific_manifest_path.clone(),
        ]);
        if directory.join("vst.rds").exists() {
            required.push(directory.join("vst.rds"));
        }
        super::reuse::OutputContract {
            descriptor: paths
                .de_project_dir(db.project_id())
                .join("rnaa_deseq2_request.json"),
            manifest: scientific_manifest_path,
            required,
        }
    })?;
    if reused.is_some() {
        let indexed = (|| -> Result<()> {
            if let Some(store) = super::shared_de::store(paths, config)?
                && let Some(head) = db.generation_head(OutputGroup::De, db.project_id())?
            {
                store.register_result(db, &head)?;
            }
            Ok(())
        })();
        if let Err(error) = indexed {
            tracing::warn!(%error,"local analysis is healthy but shared discovery registration is unavailable");
        }
    }
    Ok(reused)
}
