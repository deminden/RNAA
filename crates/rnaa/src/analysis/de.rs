//! Normalization and DE request snapshots, execution, reuse and publication.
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

/// The validated cohort, reference and model one DE or normalisation stage
/// runs on, with the private directory holding its filtered sample sheet.
struct Cohort {
    currency: AnalysisCurrency,
    stage: &'static str,
    contrasts: Vec<ContrastSpec>,
    data: Vec<DataOutput>,
    lrt: bool,
    /// Transcripts are tested too.
    isoforms: bool,
    undrawn: super::isoforms::Undrawn,
    runs: Vec<rnaa_storage::RunRecord>,
    work: tempfile::TempDir,
    samplesheet: rnaa_stages::corr::MetadataInputPlan,
    metadata_source: rnaa_storage::ManifestArtifact,
}

impl Cohort {
    /// Validate the command against the sample sheet, record source settings and
    /// select the quantified, QC-eligible runs.
    fn select(
        paths: &ProjectPaths,
        db: &Database,
        command: DeCommand,
        fence: &Fence<'_>,
    ) -> Result<Self> {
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
            // Validation below marks unusable counts as failed. Counts that only
            // need another setting in `rnaa.toml` must not get that far.
            require_count_settings(db, &config, &runs, stage)?;
        }
        let settings = PendingSettings::begin_de(db, &config)?;
        if runs.is_empty() {
            return Err(Condition::InvalidInput.with_message(format!(
                "no quantified runs for {stage}; run `rnaa quant` first"
            )));
        }
        let (reference, reference_guard) = pin_reference(paths, db, &config)?;
        let counted: Vec<_> = runs.iter().map(|run| run.run_accession.clone()).collect();
        let (eligibility, runs) = quality::Snapshot::admit(
            db,
            &config,
            runs.iter().map(|run| run.run_accession.as_str()),
            |db, run, fence| {
                validate_deseq2_quant_input(
                    ProjectCtx::new(paths, db, &config),
                    &reference_guard,
                    run,
                    CountQc::VerifiedUnderRunLock,
                    fence,
                )
            },
        )?;
        let left: Vec<_> = counted
            .iter()
            .filter(|&name| !runs.iter().any(|run| run.run_accession == *name))
            .map(String::as_str)
            .collect();
        if !left.is_empty() {
            eprintln!(
                "note: {} of {} counted runs are not used; `rnaa status` and `rnaa qc samples` say why: {}",
                left.len(),
                counted.len(),
                rnaa_storage::util::some_of(&left)
            );
        }
        if runs.is_empty() {
            return Err(Condition::InvalidInput.with_message(format!(
                "no valid quantified runs match current reference, scientific settings and QC policy for {stage}; run `rnaa quant` to update them, or see `rnaa status` for run errors"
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
        let lrt = config.deseq2.reduced_design_for(stage).is_some();
        let unique = rnaa_stages::abundance::unique_inputs(
            runs.iter().map(|run| {
                let run = run.run_accession.as_str();
                (run, paths.quant_run_dir(run))
            }),
            &reference_guard.mapping.checksum,
            fence,
        )?;
        let undrawn = if stage == JobStage::Deseq2.as_str() && !contrasts.is_empty() {
            super::isoforms::possible(paths, &config, &runs, lrt, fence)?
        } else {
            None
        };
        let isoforms = undrawn.is_some();
        if undrawn.as_ref().is_some_and(|undrawn| !undrawn.is_empty()) {
            // Before the work of an hour, and not only when the request is made.
            let runs = runs.iter().map(|run| run.run_accession.clone()).collect();
            crate::design::check_fit(paths, &config, &contrasts, Some(&runs))?;
        }
        let data = super::shared_de::data_outputs(
            &contrasts,
            lrt && contrasts.is_empty(),
            !unique.is_empty(),
            isoforms,
        )?;
        Ok(Self {
            currency: AnalysisCurrency {
                config,
                settings,
                reference,
                reference_guard,
                eligibility,
            },
            stage,
            contrasts,
            data,
            lrt,
            isoforms,
            undrawn: undrawn.unwrap_or_default(),
            runs,
            work,
            samplesheet,
            metadata_source,
        })
    }

    fn request(
        &self,
        paths: &ProjectPaths,
        fence: &Fence<'_>,
    ) -> Result<AnalysisRequest<DeOptions>> {
        let mut request = deseq_request_with_plan(
            paths,
            &self.samplesheet,
            DeModel {
                reference: &self.currency.reference,
                contrasts: &self.contrasts,
                isoforms: self.isoforms,
            },
            &self.currency.config,
            self.stage,
            fence,
        )?;
        let has_unique = request
            .inputs
            .iter()
            .any(|input| input.kind.starts_with(rnaa_stages::abundance::UNIQUE_ROLE));
        if has_unique
            != self
                .data
                .iter()
                .any(|(kind, _)| *kind == rnaa_storage::ArtifactKind::UniqueForward)
        {
            return Err(Condition::InputChanged
                .with_message("unique fragment tables changed while preparing the analysis"));
        }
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
        let (outputs, witnesses) = super::computation_result(db, stage, computation)?;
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
