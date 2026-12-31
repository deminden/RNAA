//! Fitting the model, or finding the same fit in the shared store.
use super::*;

/// The shared store, this request's claim on it, and a foreign result to copy
/// (with its admitted copy allowance) when one matches.
pub(super) struct SharedDe {
    pub(super) claim: Option<SharedResultClaim>,
    pub(super) foreign: Option<(SharedResult, super::super::reuse::CopyAdmission)>,
}

impl SharedDe {
    pub(super) fn find(
        ctx: StageCtx<'_>,
        frozen: &FrozenAnalysisRequest<DeOptions>,
        metadata: &rnaa_stages::corr::MetadataInputPlan,
        data: &[DataOutput],
    ) -> Result<Self> {
        let claim = super::super::reuse::claim(ctx, OutputGroup::De, frozen.result_key())?;
        let foreign = match &claim {
            Some(claim) => super::super::shared_de::find(ctx, claim, data)?
                .map(|source| {
                    super::super::shared_de::admit(
                        ctx,
                        source,
                        frozen,
                        metadata,
                        data,
                        claim.store(),
                    )
                })
                .transpose()?,
            None => None,
        };
        Ok(Self { claim, foreign })
    }
}

/// A sealed but unpublished generation and its frozen publication request.
pub(super) struct Fitted {
    pub(super) generation: Generation,
    pub(super) paths: ProjectPaths,
    pub(super) outputs: Vec<StageOutput>,
    pub(super) witnesses: Vec<ManifestArtifact>,
    pub(super) request: FrozenAnalysisRequest<DeOptions>,
    pub(super) retained_memory_bytes: u64,
}

impl PreparedDe {
    /// Fit or copy one DE result under its existing execution allowance.
    pub(super) fn fit(
        &self,
        ctx: StageCtx<'_>,
        allowance: u64,
        admit_shrinkage: impl FnMut(u64) -> Result<()>,
    ) -> Result<Fitted> {
        let StageCtx {
            project: ProjectCtx { paths, db, config },
            fence,
            ..
        } = ctx;
        let cohort = &self.cohort;
        let stage = cohort.stage;
        let mut request = self.frozen.load_and_remove(fence)?;
        cohort.currency.verify_current(db, &request, fence)?;

        let generation = Generation::begin(db, OutputGroup::De)?;
        let output_paths = generation.paths(paths)?;
        let paths = &output_paths;
        let samplesheet = paths
            .de_project_dir(db.project_id())
            .join("samplesheet_quantified.tsv");
        fs::create_dir_all(samplesheet.parent().context("DE directory has no parent")?)?;
        request.copy_input_checked("SAMPLESHEET", &samplesheet, fence)?;
        crate::analysis::inputs::freeze_metadata_source_checked(
            &mut request,
            &cohort.metadata_source,
            &generation.head().payload_path,
            fence,
        )?;
        db.set_project_stage_state(stage, ProjectStageState::Running, None)?;
        db.append_event(
            stage,
            None,
            super::super::DE_EVENTS[0],
            serde_json::json!({
                "design": cohort.currency.config.deseq2.design,
                "contrasts": cohort.contrasts,
                "runs": cohort.runs.len(),
            }),
        )?;
        let computation = if let Some((source, admission)) = &self.shared.foreign {
            super::super::shared_de::materialize(
                StageCtx {
                    project: ProjectCtx::new(paths, db, config),
                    ..ctx
                },
                source,
                admission,
                super::super::reuse::CopyRequest {
                    request: &request,
                    digest: self.frozen.digest(),
                },
                &cohort.samplesheet,
                &cohort.data,
                &generation.head().payload_path,
            )
        } else {
            DeseqJob {
                project_id: db.project_id(),
                reference: &cohort.currency.reference,
                request: &request,
                metadata: &cohort.samplesheet,
                threads: self.threads,
                memory_bytes: allowance,
            }
            .run(paths, config, Some(&generation), fence, admit_shrinkage)
        };
        let (outputs, witnesses) = super::super::computation_result(db, stage, computation)?;
        // Freeze the relocated request under the existing fitting/copy allowance,
        // then release both its decoded design and every foreign source claim before
        // the independent final publication wait.
        let request = request.freeze_checked(
            &cohort.work.path().join("publication_request.json"),
            allowance / 128,
            fence,
        )?;
        // Native fitting can leave resident allocator pages after its data drops.
        let retained_memory_bytes = if self.shared.foreign.is_none() {
            GenerationMetadataPlan::retained_process_memory(allowance)
        } else {
            0
        };
        Ok(Fitted {
            generation,
            paths: output_paths,
            outputs,
            witnesses,
            request,
            retained_memory_bytes,
        })
    }
}
