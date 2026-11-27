//! Current and historical normalization/DE selection.
use super::Cohort;
use crate::analysis::{
    de_request::{self, Overhead},
    reuse::{AnalysisReuse, OutputContract},
    shared_de,
};
use crate::context::ProjectCtx;
use anyhow::Result;
use rnaa_stages::analysis_request::{AnalysisRequest, DeOptions};
use rnaa_storage::{Fence, generations::OutputGroup, jobs::JobStage};

impl Cohort {
    pub(super) fn reconcile_current(
        &self,
        ctx: ProjectCtx<'_>,
        overhead: Overhead,
        fence: &Fence<'_>,
    ) -> Result<Option<(u64, u64)>> {
        let ProjectCtx { paths, config, .. } = ctx;
        let input = &self.samplesheet;
        if !de_request::cache_safe(input, config, &self.contrasts, overhead, fence)? {
            return Ok(None);
        }
        self.reconcile_request(ctx, &self.request(paths, input, fence)?, fence)
    }

    pub(super) fn reconcile_request(
        &self,
        ctx: ProjectCtx<'_>,
        request: &AnalysisRequest<DeOptions>,
        fence: &Fence<'_>,
    ) -> Result<Option<(u64, u64)>> {
        let ProjectCtx { paths, db, config } = ctx;
        let default_lrt =
            config.deseq2.reduced_design_for(self.stage).is_some() && self.contrasts.is_empty();
        let data = shared_de::data_outputs(&self.contrasts, default_lrt)?;
        AnalysisReuse {
            paths,
            db,
            currency: &self.currency,
            runs: &self.runs,
            group: OutputGroup::De,
            stage: self.stage,
            contrasts: (self.stage == JobStage::Deseq2.as_str())
                .then_some(self.contrasts.as_slice()),
            fence,
        }
        .reconcile(
            request,
            |paths| {
                let directory = paths.de_project_dir(db.project_id());
                let manifest = directory.join("deseq2_manifest.json");
                let required = data
                    .iter()
                    .map(|(_, name)| directory.join(name))
                    .chain([
                        directory.join("model_design.json"),
                        directory.join("sample_metadata.tsv"),
                        manifest.clone(),
                    ])
                    .collect();
                OutputContract {
                    descriptor: directory.join("rnaa_deseq2_request.json"),
                    manifest,
                    required,
                }
            },
            None,
            None,
        )
    }
}
