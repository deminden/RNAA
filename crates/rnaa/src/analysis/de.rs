//! Normalization and DE request snapshots, execution, reuse and publication.
mod fit;
use fit::*;
mod cohort;
use super::currency::{AnalysisCurrency, pin_reference};
use super::shared_de::DataOutput;
use crate::analysis::inputs::{
    CountQc, admission_process_overhead, quantified_runs, read_samplesheet_header,
    require_count_settings, validate_deseq2_quant_input, write_filtered_deseq2_samplesheet_checked,
};
use crate::cli::{Deseq2Args, NormalizeArgs, parse_cli_contrasts};
use crate::context::{ProjectCtx, StageCtx};
use crate::ingest::inputs::recover_interrupted_work;
use crate::quality;
use anyhow::{Context, Result, bail};
use cohort::*;
use rnaa_analysis::deseq2::warnings::FitWarning;
use rnaa_stages::analysis_request::DeModel;
use rnaa_stages::analysis_request::{
    AnalysisRequest, DeOptions, FrozenAnalysisRequest, PendingSettings, deseq_request_with_plan,
};
use rnaa_stages::deseq2::DeseqJob;
use rnaa_stages::deseq2::isoforms::IsoformFailure;
use rnaa_storage::config::{ProjectConfig, WaldThreshold};
use rnaa_storage::error::Condition;
use rnaa_storage::generations::{Generation, GenerationMetadataPlan, OutputGroup};
use rnaa_storage::jobs::{
    JobStage,
    lifecycle::{self, OwnedStage, Stage, Step},
};
use rnaa_storage::model::{ContrastSpec, StageOutput};
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::resources::ExecutionResources;
use rnaa_storage::state::ProjectStageState;
use rnaa_storage::{
    Database, Fence, ManifestArtifact,
    shared_store::{SharedResult, SharedResultClaim},
};
use std::{collections::BTreeMap, fs};
mod request;

pub(crate) fn cmd_deseq2(
    paths: &ProjectPaths,
    db: &Database,
    mut config: ProjectConfig,
    args: Deseq2Args,
) -> Result<()> {
    if let Some(design) = args.design {
        config.deseq2.design = design;
    }
    if let Some(alpha) = args.independent_filter_alpha {
        config.deseq2.independent_filter_alpha = Some(alpha);
    }
    if let Some(log2_fold_change) = args.lfc_threshold {
        let alternative = config
            .deseq2
            .wald_threshold
            .map(|settings| settings.alternative);
        config.deseq2.wald_threshold = Some(WaldThreshold {
            log2_fold_change,
            alternative: alternative.unwrap_or_default(),
        });
    }
    if let Some(alternative) = args.lfc_alternative {
        config
            .deseq2
            .wald_threshold
            .as_mut()
            .context("--lfc-alternative requires a fold-change threshold")?
            .alternative = alternative;
    }
    if let Some(reduced) = args.reduced_design {
        config.deseq2.reduced_design = Some(reduced);
    }
    if let Some(shrinkage) = args.lfc_shrinkage {
        config.deseq2.lfc_shrinkage = Some(shrinkage);
    }
    config.deseq2.isoforms &= !args.genes_only;
    config.deseq2.outlier_replacement &= !args.no_outlier_replacement;
    if let Some(directory) = &args.bootstrap_cache {
        config.storage.bootstrap_cache = directory.display().to_string();
    }
    config.deseq2.stagewise |= args.stagewise;
    config.deseq2.counts_from_abundance = args
        .counts_from_abundance
        .unwrap_or(config.deseq2.counts_from_abundance);
    config.validate()?;
    let contrasts = if args.contrast.is_empty() {
        db.list_contrasts()?
    } else {
        parse_cli_contrasts(&args.contrast)?
    };
    ContrastSpec::validate_all(&contrasts, &Fence::never())?;
    if args.dry_run {
        return crate::plan::deseq2(paths, db, &config, &contrasts);
    }
    crate::assay::warn(db, &config);
    let tested = contrasts.len();
    let lrt = config.deseq2.reduced_design.is_some();
    let counted = crate::design::variables(paths, &config, Some(&crate::design::counted_runs(db)?));
    for note in crate::design::contrast_notes(&counted, &contrasts) {
        eprintln!("note: {note}");
    }
    let command = DeCommand {
        config,
        contrasts,
        stage: JobStage::Deseq2,
    };
    let (outputs, failed) = match command.clone().run(paths, db) {
        Ok((outputs, _)) => (outputs, None),
        Err(error) => match error.downcast_ref::<IsoformFailure>() {
            None => return Err(error),
            // The tests of genes do not depend on those of isoforms.
            Some(IsoformFailure(reason)) => {
                eprintln!("note: isoforms could not be tested; the results of the genes are kept");
                let (outputs, _) = command.for_genes(reason.clone()).run(paths, db)?;
                let missing = format!("isoforms are missing: {reason}");
                let stage = JobStage::Deseq2.as_str();
                db.set_project_stage_state(stage, ProjectStageState::Done, Some(&missing))?;
                (outputs, Some(error))
            }
        },
    };
    println!("deseq2_contrasts\t{tested}");
    println!("deseq2_outputs\t{outputs}");
    if tested == 0 && !lrt {
        eprintln!(
            "note: no contrast was given, so nothing was tested and no differential expression table was written. \
             RNAA does not choose a control by itself; use `rnaa deseq2 --contrast <factor> <level> <control>`{}",
            crate::design::list_levels(&counted)
        );
    }
    print_fit_warnings(db)?;
    failed.map_or(Ok(()), |error| {
        Err(error
            .context("the results of the genes are complete, those of the isoforms are missing"))
    })
}

#[derive(serde::Deserialize)]
struct RecordedWarnings {
    parameters: WarningParameters,
}

#[derive(serde::Deserialize)]
struct WarningParameters {
    #[serde(default)]
    fit_warnings: Vec<FitWarning>,
    #[serde(default)]
    result_policies: BTreeMap<String, ShrinkageWarnings>,
}

#[derive(serde::Deserialize)]
struct ShrinkageWarnings {
    #[serde(default)]
    shrinkage_warnings: Vec<String>,
}

/// Print the warnings recorded with the selected result, fitted now or reused.
fn print_fit_warnings(db: &Database) -> Result<()> {
    let Some(head) = db.generation_head(OutputGroup::De, db.project_id())? else {
        return Ok(());
    };
    let path = head
        .payload_path
        .join("de")
        .join(&head.subject)
        .join(super::shared_de::MANIFEST);
    let file = fs::File::open(&path).with_context(|| format!("open {}", path.display()))?;
    let RecordedWarnings { parameters } = serde_json::from_reader(std::io::BufReader::new(file))
        .with_context(|| format!("read DE warnings from {}", path.display()))?;
    for warning in &parameters.fit_warnings {
        eprintln!("warning: {}", warning.message);
    }
    for (contrast, policy) in &parameters.result_policies {
        for warning in &policy.shrinkage_warnings {
            eprintln!("warning: fold-change shrinkage for {contrast}: {warning}");
        }
    }
    Ok(())
}

pub(crate) fn cmd_normalize(
    paths: &ProjectPaths,
    db: &Database,
    mut config: ProjectConfig,
    args: NormalizeArgs,
) -> Result<()> {
    if let Some(design) = args.design {
        config.deseq2.design = design;
    }
    config.validate()?;
    let (outputs, recorded) = DeCommand {
        config,
        contrasts: Vec::new(),
        stage: JobStage::Normalize,
    }
    .run(paths, db)?;
    println!("normalize_outputs\t{}", outputs);
    println!("normalize_recorded\t{}", recorded);
    Ok(())
}

/// What `deseq2` or `normalize` was asked to do.
#[derive(Clone)]
struct DeCommand {
    config: ProjectConfig,
    contrasts: Vec<ContrastSpec>,
    stage: JobStage,
}

impl DeCommand {
    /// The same without isoforms, which records why.
    fn for_genes(mut self, reason: String) -> Self {
        let deseq2 = &mut self.config.deseq2;
        (deseq2.isoforms, deseq2.stagewise) = (false, false);
        deseq2.isoforms_failed = Some(reason);
        self
    }

    fn run(self, paths: &ProjectPaths, db: &Database) -> Result<(u64, u64)> {
        recover_interrupted_work(db)?;
        lifecycle::run_project(paths, db, self.stage, self)
    }
}

struct PreparedDe {
    cohort: Cohort,
    resources: ExecutionResources,
    frozen: FrozenAnalysisRequest<DeOptions>,
    shape: super::de_inputs::Shape,
    shared: SharedDe,
    resident_bytes: u64,
    threads: usize,
}

impl Stage for DeCommand {
    type Ready = PreparedDe;
    type Computed = Fitted;
    type Output = (u64, u64);

    fn prepare(self, owned: &OwnedStage<'_>) -> Result<Step<PreparedDe, Self::Output>> {
        let OwnedStage {
            paths,
            db,
            attempt,
            fence,
        } = *owned;
        let cohort = Cohort::select(paths, db, self, fence)?;
        let config = &cohort.currency.config;
        let ctx = ProjectCtx::new(paths, db, config);
        let overhead = request::overhead(paths, &cohort, fence)?;
        let resident_bytes = admission_process_overhead();
        let threads = |resources: &ExecutionResources| {
            crate::resources::resolve_scheduler_budget(config)
                .deseq2_threads
                .min(usize::try_from(resources.limits().cpu_threads).unwrap_or(usize::MAX))
                .max(1)
        };
        // The request names the samples, so they come first.
        let drawing = if cohort.undrawn.is_empty() {
            None
        } else {
            let resources = ctx.open_resources(cohort.stage, attempt, None)?;
            let ctx = ctx.with_execution(&resources, fence);
            let drawn = cohort.undrawn.draw(ctx, threads(&resources));
            drawn.map_err(rnaa_stages::deseq2::isoforms::failure)?;
            Some(resources)
        };
        let has_history =
            db.has_generation_history(OutputGroup::De, cohort.stage, db.project_id())?;
        if has_history
            && resident_bytes == 0
            && let Some(result) = cohort.reconcile_current(ctx, overhead, fence)?
        {
            return Ok(Step::Complete(result));
        }
        let resources = match drawing {
            Some(resources) => resources,
            None => ctx.open_resources(cohort.stage, attempt, None)?,
        };
        let ctx = ctx.with_execution(&resources, fence);
        let threads = threads(&resources);
        let (frozen, shape) =
            match request::prepare(ctx, &cohort, overhead, resident_bytes, has_history)? {
                request::Prepared::Reused(result) => {
                    return Ok(Step::Complete(result));
                }
                request::Prepared::Fresh { frozen, shape } => (frozen, shape),
            };
        db.set_job_request(frozen.digest())?;
        let shared = SharedDe::find(ctx, &frozen, &cohort.samplesheet, &cohort.data)?;
        Ok(Step::Ready(PreparedDe {
            cohort,
            resources,
            frozen,
            shape,
            shared,
            resident_bytes,
            threads,
        }))
    }

    fn execute(
        owned: &OwnedStage<'_>,
        ready: &mut PreparedDe,
    ) -> Result<Step<Fitted, Self::Output>> {
        let OwnedStage {
            paths, db, fence, ..
        } = *owned;
        let cohort = &ready.cohort;
        let config = &cohort.currency.config;
        let ctx = ProjectCtx::new(paths, db, config).with_execution(&ready.resources, fence);
        let result = if let Some((_, admission)) = &ready.shared.foreign {
            ready.fit(ctx, admission.memory_bytes(), |_| {
                unreachable!("shared DE skips fitting")
            })
        } else {
            let output = paths.de_project_dir(db.project_id());
            let control = ready
                .frozen
                .decoded_memory_bytes()
                .checked_add(ready.resident_bytes)
                .context("DE retained process memory overflow")?
                .checked_add(super::de_inputs::control_bytes(
                    &(
                        config,
                        &cohort.currency.reference,
                        &cohort.runs,
                        &cohort.contrasts,
                        &cohort.metadata_source,
                    ),
                    fence,
                )?)
                .context("DE retained cohort and request memory overflow")?;
            super::de_inputs::Inputs {
                inputs: ready.frozen.inputs(),
                shape: ready.shape,
                contrasts: cohort.contrasts.len()
                    + usize::from(cohort.lrt && cohort.contrasts.is_empty()),
                lrt: cohort.lrt,
                control,
                output: &output,
                shared: ready
                    .shared
                    .claim
                    .as_ref()
                    .map(|claim| claim.store().root()),
                stage: cohort.stage,
                db,
                paths,
                resources: &ready.resources,
                threads: ready.threads,
            }
            // All decoded import state is consumed and the publication request
            // frozen before the fitting allowance is released.
            .run(fence, |memory_bytes, admit| {
                ready.fit(ctx, memory_bytes, admit)
            })
        };
        result.map(Step::Ready)
    }

    fn publish(owned: &OwnedStage<'_>, ready: PreparedDe, fitted: Fitted) -> Result<Self::Output> {
        let PreparedDe {
            cohort,
            resources,
            frozen,
            shared,
            ..
        } = ready;
        drop(frozen);
        let Fitted {
            mut generation,
            paths,
            outputs,
            witnesses,
            request: frozen,
            retained_memory_bytes,
        } = fitted;
        let paths = &paths;
        let OwnedStage { db, fence, .. } = *owned;
        let ctx =
            ProjectCtx::new(paths, db, &cohort.currency.config).with_execution(&resources, fence);
        let stage = cohort.stage;
        let SharedDe { claim, foreign } = shared;
        let suspended = foreign
            .map(|(source, copy)| {
                drop(copy);
                source.suspend(fence)
            })
            .transpose()?;
        let retained_memory_bytes = if suspended.is_some() {
            admission_process_overhead()
        } else {
            retained_memory_bytes
        };
        let store = claim.as_ref().map(SharedResultClaim::store);
        let directory = paths.de_project_dir(db.project_id());
        let publication = super::publication::admit(
            ctx,
            &mut generation,
            &frozen,
            cohort.currency.eligibility.cohort(),
            super::publication::Shared {
                root: store.map(|store| store.root()),
                source: suspended,
                view_paths: cohort
                    .data
                    .iter()
                    .map(|(_, name)| directory.join(name))
                    .collect(),
                producer_files: &witnesses,
                retained_memory_bytes,
                manifest: None,
            },
        )?;
        let request = frozen.load_and_remove(fence)?;
        let descriptor = directory.join(super::shared_de::DESCRIPTOR);
        let witnesses = publication.producer_witnesses(witnesses, fence)?;
        let recorded = publication.commit(
            &mut generation,
            &request,
            super::publication::Outputs {
                artifacts: outputs,
                witnesses,
                descriptor,
                claim: claim.as_ref(),
                contributing_runs: cohort.runs.len(),
                contrasts: (stage == JobStage::Deseq2.as_str())
                    .then_some(cohort.contrasts.as_slice()),
            },
            &cohort.currency,
            fence,
        )?;
        // Count the request descriptor too, as a reused result does.
        Ok((recorded, recorded))
    }
}
