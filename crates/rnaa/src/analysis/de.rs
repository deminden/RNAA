//! Normalization and DE request snapshots, execution, reuse and publication.
use super::currency::{AnalysisCurrency, pin_reference};
use super::shared_de::DataOutput;
use crate::analysis::inputs::{
    admission_process_overhead, quantified_runs, read_samplesheet_header,
    validate_deseq2_quant_inputs, write_filtered_deseq2_samplesheet_checked,
};
use crate::cli::{Deseq2Args, NormalizeArgs, parse_cli_contrasts};
use crate::context::{ProjectCtx, StageCtx};
use crate::ingest::inputs::recover_interrupted_work;
use crate::quality;
use anyhow::{Context, Result, bail};
use rnaa_stages::analysis_request::DeModel;
use rnaa_stages::analysis_request::{
    AnalysisRequest, DeOptions, FrozenAnalysisRequest, PendingSettings,
    deseq_request_with_plan_checked,
};
use rnaa_stages::deseq2::RustDeseq2Runner;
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
use std::{fs, path::PathBuf};
mod reuse;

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
    config.validate()?;
    let contrasts = if args.contrast.is_empty() {
        db.list_contrasts()?
    } else {
        parse_cli_contrasts(&args.contrast)?
    };
    ContrastSpec::validate_all(&contrasts, &Fence::never())?;
    DeCommand {
        config,
        contrasts,
        stage: JobStage::Deseq2,
    }
    .run(paths, db)
    .map(drop)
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
struct DeCommand {
    config: ProjectConfig,
    contrasts: Vec<ContrastSpec>,
    stage: JobStage,
}

impl DeCommand {
    fn run(self, paths: &ProjectPaths, db: &Database) -> Result<(u64, u64)> {
        recover_interrupted_work(db)?;
        lifecycle::run_project(paths, db, self.stage, self)
    }
}

/// The validated cohort, reference and model one DE or normalisation stage
/// runs on, with the private directory holding its filtered sample sheet.
struct Cohort {
    currency: AnalysisCurrency,
    stage: &'static str,
    contrasts: Vec<ContrastSpec>,
    runs: Vec<rnaa_storage::RunRecord>,
    work: tempfile::TempDir,
    samplesheet: rnaa_stages::corr::MetadataInputPlan,
    metadata_source: rnaa_storage::ManifestArtifact,
}

impl Cohort {
    /// Validate the command against the sample sheet, record source settings and
    /// select the quantified, QC-eligible runs. `None` when no
    /// run is quantified yet.
    fn select(
        paths: &ProjectPaths,
        db: &Database,
        command: DeCommand,
        fence: &Fence<'_>,
    ) -> Result<Option<Self>> {
        let DeCommand {
            config,
            contrasts,
            stage,
        } = command;
        let stage = stage.as_str();
        rnaa_storage::samplesheet::publication::recover_view(db, paths, Default::default(), fence)?;
        db.set_project_stage_state(stage, ProjectStageState::Pending, None)?;
        let runs = quantified_runs(db)?;
        if !runs.is_empty() {
            validate_model(paths, &config, &contrasts)?;
        }
        let settings = PendingSettings::begin_de(db, &config)?;
        if runs.is_empty() {
            println!("{stage}\tno_quantified_runs");
            return Ok(None);
        }
        let (reference, reference_guard) = pin_reference(paths, db, &config)?;
        let validated = validate_deseq2_quant_inputs(
            ProjectCtx::new(paths, db, &config),
            (&reference, &reference_guard),
            runs.iter().map(|run| run.run_accession.as_str()),
        )?;
        let (eligibility, runs) = quality::Snapshot::admit(db, &config, validated)?;
        if runs.is_empty() {
            return Err(Condition::InvalidInput.with_message(format!(
                "no valid quantified runs match current reference, scientific settings and QC policy for {stage}; inspect run errors"
            )));
        }
        if runs.len() < 2 {
            return Err(Condition::InvalidInput.with_message(format!(
                "need at least 2 valid quantified runs for {stage}; found {}",
                runs.len()
            )));
        }
        let work = tempfile::Builder::new()
            .prefix("rnaa-de-inputs-")
            .tempdir_in(&paths.support_dir)?;
        let samplesheet = work.path().join("samplesheet_quantified.tsv");
        let (metadata_source, samplesheet) =
            write_filtered_deseq2_samplesheet_checked(paths, &runs, &samplesheet, None, fence)?;
        Ok(Some(Self {
            currency: AnalysisCurrency {
                config,
                settings,
                reference,
                reference_guard,
                eligibility,
            },
            stage,
            contrasts,
            runs,
            work,
            samplesheet,
            metadata_source,
        }))
    }

    fn model(&self) -> DeModel<'_> {
        DeModel {
            reference: &self.currency.reference,
            design: &self.currency.config.deseq2.design,
            contrasts: &self.contrasts,
        }
    }

    fn request(
        &self,
        paths: &ProjectPaths,
        input: &rnaa_stages::corr::MetadataInputPlan,
        fence: &Fence<'_>,
    ) -> Result<AnalysisRequest<DeOptions>> {
        let mut request = deseq_request_with_plan_checked(
            paths,
            input,
            self.model(),
            &self.currency.config,
            self.stage,
            fence,
        )?;
        self.currency.bind(&mut request, &self.metadata_source)?;
        Ok(request)
    }
}

/// The design must name sample-sheet columns, and every contrast factor too.
fn validate_model(
    paths: &ProjectPaths,
    config: &ProjectConfig,
    contrasts: &[ContrastSpec],
) -> Result<()> {
    let sheet = paths.samplesheet_path();
    if !sheet.exists() {
        bail!(
            "samplesheet missing at {}; run `rnaa resolve` first",
            sheet.display()
        );
    }
    let header = read_samplesheet_header(&sheet)?;
    rnaa_storage::metadata::variables(&config.deseq2.design, &header, &config.metadata)?;
    if let Some(reduced) = &config.deseq2.reduced_design {
        rnaa_storage::metadata::variables(reduced, &header, &config.metadata)?;
    }
    for contrast in contrasts {
        if !header.contains(&contrast.factor) {
            bail!(
                "contrast factor '{}' not found in samplesheet columns",
                contrast.factor
            );
        }
    }
    Ok(())
}

struct PreparedDe {
    cohort: Cohort,
    resources: ExecutionResources,
    frozen: FrozenAnalysisRequest<DeOptions>,
    shape: super::de_request::Shape,
    data: Vec<DataOutput>,
    shared: SharedDe,
    resident_bytes: u64,
    threads: usize,
    lrt: bool,
    default_lrt: bool,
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
        let Some(cohort) = Cohort::select(paths, db, self, fence)? else {
            return Ok(Step::Complete((0, 0)));
        };
        let config = &cohort.currency.config;
        let ctx = ProjectCtx::new(paths, db, config);
        let overhead = super::de_request::overhead(
            paths,
            &cohort.currency.reference,
            config,
            &cohort.metadata_source,
            &cohort.runs,
            &cohort.currency.eligibility,
            fence,
        )?;
        let resident_bytes = admission_process_overhead();
        let has_history =
            db.has_generation_history(OutputGroup::De, cohort.stage, db.project_id())?;
        if has_history
            && resident_bytes == 0
            && let Some(result) = cohort.reconcile_current(ctx, overhead, fence)?
        {
            return Ok(Step::Complete(result));
        }
        let resources = ctx.open_resources(cohort.stage, attempt, None)?;
        let ctx = ctx.with_execution(&resources, fence);
        let threads = crate::resources::resolve_scheduler_budget(config)
            .deseq2_threads
            .min(usize::try_from(resources.limits().cpu_threads).unwrap_or(usize::MAX))
            .max(1);
        let (frozen, shape) =
            match plan_request(ctx, &cohort, overhead, resident_bytes, has_history)? {
                super::de_request::Prepared::Reused(result) => {
                    return Ok(Step::Complete(result));
                }
                super::de_request::Prepared::Fresh { frozen, shape } => (frozen, shape),
            };
        db.set_job_request(frozen.digest())?;
        let lrt = config.deseq2.reduced_design_for(cohort.stage).is_some();
        let default_lrt = lrt && cohort.contrasts.is_empty();
        let data = super::shared_de::data_outputs(&cohort.contrasts, default_lrt)?;
        let shared = SharedDe::find(ctx, &frozen, &cohort.samplesheet, &data)?;
        Ok(Step::Ready(PreparedDe {
            cohort,
            resources,
            frozen,
            shape,
            data,
            shared,
            resident_bytes,
            threads,
            lrt,
            default_lrt,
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
                contrasts: cohort.contrasts.len() + usize::from(ready.default_lrt),
                lrt: ready.lrt,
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
            data,
            ..
        } = ready;
        drop(frozen);
        publish(
            ProjectCtx::new(owned.paths, owned.db, &cohort.currency.config)
                .with_execution(&resources, owned.fence),
            &cohort,
            shared,
            &data,
            fitted,
        )
    }
}

/// Build and admit the frozen request, or find a current generation for it.
fn plan_request(
    ctx: StageCtx<'_>,
    cohort: &Cohort,
    overhead: super::de_request::Overhead,
    resident_bytes: u64,
    has_history: bool,
) -> Result<super::de_request::Prepared> {
    let StageCtx {
        project: ProjectCtx { paths, config, .. },
        resources,
        fence,
    } = ctx;
    let work = cohort.work.path().join("analysis_request.json");
    super::de_request::prepare(
        super::de_request::RequestInputs {
            input: &cohort.samplesheet,
            config,
            contrasts: &cohort.contrasts,
            overhead,
            resident_bytes,
            work: &work,
        },
        resources,
        fence,
        |input| cohort.request(paths, input, fence),
        has_history.then_some(|request: &AnalysisRequest<DeOptions>| {
            cohort.reconcile_request(ctx.project, request, fence)
        }),
    )
}

/// The shared store, this request's claim on it, and a foreign result to copy
/// (with its admitted copy allowance) when one matches.
struct SharedDe {
    claim: Option<SharedResultClaim>,
    foreign: Option<(SharedResult, super::reuse::CopyAdmission)>,
}

impl SharedDe {
    fn find(
        ctx: StageCtx<'_>,
        frozen: &FrozenAnalysisRequest<DeOptions>,
        metadata: &rnaa_stages::corr::MetadataInputPlan,
        data: &[DataOutput],
    ) -> Result<Self> {
        let claim = super::reuse::claim(ctx, OutputGroup::De, frozen.result_key())?;
        let foreign = match &claim {
            Some(claim) => super::shared_de::find(ctx, claim, data)?
                .map(|source| {
                    super::shared_de::admit(ctx, source, frozen, metadata, data, claim.store())
                })
                .transpose()?,
            None => None,
        };
        Ok(Self { claim, foreign })
    }
}

/// A sealed but unpublished generation and its frozen publication request.
struct Fitted {
    generation: Generation,
    paths: ProjectPaths,
    outputs: Vec<StageOutput>,
    witnesses: Vec<ManifestArtifact>,
    request: FrozenAnalysisRequest<DeOptions>,
    retained_memory_bytes: u64,
}

impl PreparedDe {
    /// Fit or copy one DE result under its existing execution allowance.
    fn fit(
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
        let mut request = self.frozen.load_checked(fence)?;
        self.frozen.remove_checked(fence)?;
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
            super::DE_EVENTS[0],
            serde_json::json!({
                "design": cohort.currency.config.deseq2.design,
                "contrasts": cohort.contrasts,
                "runs": cohort.runs.len(),
            }),
        )?;
        let computation = if let Some((source, admission)) = &self.shared.foreign {
            super::shared_de::materialize(
                StageCtx {
                    project: ProjectCtx::new(paths, db, config),
                    ..ctx
                },
                source,
                admission,
                super::reuse::CopyRequest {
                    request: &request,
                    digest: self.frozen.digest(),
                },
                &cohort.samplesheet,
                &self.data,
                &generation.head().payload_path,
            )
        } else {
            RustDeseq2Runner::with_threads(self.threads).deseq2(
                rnaa_stages::deseq2::DeseqJob {
                    project_id: db.project_id(),
                    reference: &cohort.currency.reference,
                    request: &request,
                    metadata: &cohort.samplesheet,
                },
                paths,
                config,
                Some(&generation),
                fence,
                admit_shrinkage,
            )
        };
        let sealed = computation.and_then(|(outputs, base)| {
            let witnesses = request.seal(
                &base,
                &super::output_paths(&outputs),
                self.shared
                    .foreign
                    .as_ref()
                    .map(|(_, admission)| admission.cap),
                fence,
            )?;
            Ok((outputs, witnesses))
        });
        let (outputs, witnesses) = super::computation_result(db, stage, sealed)?;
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

/// Admit, seal and commit a fitted generation, registering its shared views.
fn publish(
    ctx: StageCtx<'_>,
    cohort: &Cohort,
    shared: SharedDe,
    data: &[DataOutput],
    fitted: Fitted,
) -> Result<(u64, u64)> {
    let Fitted {
        mut generation,
        paths,
        outputs,
        witnesses,
        request: frozen,
        retained_memory_bytes,
    } = fitted;
    let paths = &paths;
    let StageCtx {
        project: ProjectCtx { db, config, .. },
        fence,
        ..
    } = ctx;
    let ctx = StageCtx {
        project: ProjectCtx::new(paths, db, config),
        ..ctx
    };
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
    let view_paths = data
        .iter()
        .map(|(_, name)| paths.de_project_dir(db.project_id()).join(name))
        .collect::<Vec<_>>();
    let publication = super::publication::admit(
        ctx,
        &mut generation,
        &frozen,
        cohort.currency.eligibility.cohort(),
        super::publication::Shared {
            root: store.map(|store| store.root()),
            source: suspended,
            view_paths: &view_paths,
            producer_files: &witnesses,
            retained_memory_bytes,
        },
    )?;
    let request = frozen.load_checked(fence)?;
    frozen.remove_checked(fence)?;
    let descriptor = paths
        .de_project_dir(db.project_id())
        .join("rnaa_deseq2_request.json");
    let output_count = outputs.len() as u64;
    let recorded = publication.commit(
        &mut generation,
        &request,
        super::publication::Outputs {
            artifacts: outputs,
            witnesses: witnesses
                .into_iter()
                .map(|file| (PathBuf::from(&file.path), file))
                .collect(),
            descriptor,
            view_paths: &view_paths,
            claim: claim.as_ref(),
            contributing_runs: cohort.runs.len(),
            contrasts: (stage == JobStage::Deseq2.as_str()).then_some(cohort.contrasts.as_slice()),
        },
        &cohort.currency,
        fence,
    )?;
    Ok((output_count, recorded))
}
