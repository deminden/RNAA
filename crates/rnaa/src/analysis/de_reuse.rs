//! Current local analysis/history reuse and verified shared discovery backfill.
use super::inputs::bind_metadata;
use crate::context::StageCtx;
use crate::{quality, reference};
use anyhow::Result;
use rnaa_core::{
    ContrastSpec, RunRecord, generations::OutputGroup, references::ReferenceSelection,
};
use rnaa_stages::analysis_request::DeModel;
use rnaa_stages::analysis_request::{AnalysisRequest, DeOptions, deseq_request_with_plan_checked};
use std::path::Path;

/// The validated cohort, reference and model one DE or normalisation stage
/// runs on.
pub(super) struct DeSelection<'a> {
    pub runs: &'a [RunRecord],
    pub reference: &'a rnaa_core::model::ReferenceBundle,
    pub reference_guard: &'a ReferenceSelection,
    pub eligibility: &'a quality::Snapshot,
    pub design: &'a str,
    pub contrasts: &'a [ContrastSpec],
    pub stage: &'a str,
    /// The filtered sample sheet and the metadata it was written from.
    pub samplesheet: &'a Path,
    pub metadata_source: &'a rnaa_core::ManifestArtifact,
}

pub(super) fn reconcile_current(
    ctx: StageCtx<'_>,
    selection: &DeSelection<'_>,
) -> Result<Option<(u64, u64)>> {
    let StageCtx { paths, db, config } = ctx;
    let DeSelection {
        runs,
        reference,
        reference_guard,
        eligibility,
        design,
        contrasts,
        stage,
        samplesheet: samplesheet_path,
        metadata_source,
    } = *selection;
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
        DeModel {
            reference,
            design,
            contrasts,
        },
        config,
        stage,
        &|| db.check_job(),
    )?;
    eligibility.bind(&mut request)?;
    bind_metadata(&mut request, metadata_source)?;
    reference::bind(&mut request, reference_guard)?;
    reconcile_request(ctx, selection, &request)
}

pub(super) fn reconcile_request(
    ctx: StageCtx<'_>,
    selection: &DeSelection<'_>,
    request: &AnalysisRequest<DeOptions>,
) -> Result<Option<(u64, u64)>> {
    let StageCtx { paths, db, config } = ctx;
    let DeSelection {
        runs,
        contrasts,
        stage,
        eligibility,
        reference_guard,
        ..
    } = *selection;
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
