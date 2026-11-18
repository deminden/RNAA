//! Normalization and DE request snapshots, execution, reuse and publication.
use crate::analysis::inputs::{
    bind_metadata, read_samplesheet_header, validate_deseq2_quant_inputs, validate_design_formula,
    write_filtered_deseq2_samplesheet,
};
use crate::analysis::prepare_analysis_artifacts;
use crate::cli::{Deseq2Args, NormalizeArgs, parse_cli_contrasts};
use crate::context::StageCtx;
use crate::ingest::inputs::recover_interrupted_work;
use crate::{quality, reference};
use anyhow::{Context, Result, bail};
use rnaa_core::Database;
use rnaa_core::config::ProjectConfig;
use rnaa_core::generations::{Generation, OutputGroup};
use rnaa_core::jobs::{JobLease, JobOutcome};
use rnaa_core::model::ContrastSpec;
use rnaa_core::paths::ProjectPaths;
use rnaa_core::references::ReferenceScope;
use rnaa_core::resources::{ExecutionResources, ReservationOwner};
use rnaa_core::state::{ProjectStageState, RunState};
use rnaa_stages::analysis_request::DeModel;
use rnaa_stages::analysis_request::{
    DeOptions, FrozenAnalysisRequest, deseq_request_with_plan_checked,
};
use rnaa_stages::deseq2::RustDeseq2Runner;
use rnaa_stages::refs::EnsemblReferenceManager;
use std::fs;

pub(crate) fn cmd_deseq2(
    paths: &ProjectPaths,
    db: &Database,
    config: ProjectConfig,
    args: Deseq2Args,
) -> Result<()> {
    recover_interrupted_work(db)?;
    let contrasts = if args.contrast.is_empty() {
        db.list_contrasts()?
    } else {
        parse_cli_contrasts(&args.contrast)?
    };
    let command = DeCommand {
        design: args.design,
        contrasts,
        stage: "deseq2",
        store_contrasts: true,
    };
    let (_outputs, _recorded) = run_deseq2_stage(paths, db, config, command)?;
    Ok(())
}

pub(crate) fn cmd_normalize(
    paths: &ProjectPaths,
    db: &Database,
    config: ProjectConfig,
    args: NormalizeArgs,
) -> Result<()> {
    recover_interrupted_work(db)?;
    let command = DeCommand {
        design: args.design,
        contrasts: Vec::new(),
        stage: "normalize",
        store_contrasts: false,
    };
    let (outputs, recorded) = run_deseq2_stage(paths, db, config, command)?;
    println!("normalize_outputs\t{}", outputs);
    println!("normalize_recorded\t{}", recorded);
    Ok(())
}

/// What `deseq2` or `normalize` was asked to do.
struct DeCommand {
    /// Design formula overriding the configured one.
    design: Option<String>,
    contrasts: Vec<ContrastSpec>,
    stage: &'static str,
    /// `deseq2` records its contrasts; `normalize` has none.
    store_contrasts: bool,
}

fn run_deseq2_stage(
    paths: &ProjectPaths,
    db: &Database,
    config: ProjectConfig,
    command: DeCommand,
) -> Result<(u64, u64)> {
    let stage = command.stage;
    let mut lease = JobLease::try_acquire(db, rnaa_core::jobs::JobStage::parse(stage)?, None, &[])?
        .ok_or_else(|| {
            anyhow::anyhow!("another analysis worker owns this project; inspect `rnaa jobs list`")
        })?;
    let result = lease.database().with_job_check_session().and_then(|owned| {
        run_deseq2_stage_owned(paths, &owned, config, command, lease.attempt_id())
    });
    match result {
        Ok(value) => {
            lease.finish(JobOutcome::Succeeded, None)?;
            Ok(value)
        }
        Err(error) => {
            let _ = lease.database().set_project_stage_state(
                stage,
                ProjectStageState::Failed,
                Some(&format!("{error:#}")),
            );
            lease.finish(JobOutcome::Failed, Some(&format!("{error:#}")))?;
            Err(error)
        }
    }
}

/// The validated cohort, reference and model one DE or normalisation stage
/// runs on, with the private directory holding its filtered sample sheet.
struct Cohort {
    config: ProjectConfig,
    stage: &'static str,
    design: String,
    contrasts: Vec<ContrastSpec>,
    reference: rnaa_core::ReferenceBundle,
    reference_guard: rnaa_core::references::ReferenceSelection,
    eligibility: quality::Snapshot,
    runs: Vec<rnaa_core::RunRecord>,
    work: tempfile::TempDir,
    samplesheet: std::path::PathBuf,
    metadata_source: rnaa_core::ManifestArtifact,
}

impl Cohort {
    /// Validate the command against the sample sheet, persist the design and
    /// contrasts, and select the quantified, QC-eligible runs. `None` when no
    /// run is quantified yet.
    fn select(
        paths: &ProjectPaths,
        db: &Database,
        mut config: ProjectConfig,
        command: DeCommand,
    ) -> Result<Option<Self>> {
        let DeCommand {
            design,
            contrasts,
            stage,
            store_contrasts,
        } = command;
        rnaa_core::samplesheet::publication::recover_view(db, paths, Default::default())?;
        db.set_project_stage_state(stage, ProjectStageState::Pending, None)?;
        let runs = db.list_active_runs_in_states(&[
            RunState::QuantDone,
            RunState::DeRunning,
            RunState::DeFailed,
            RunState::DeDone,
            RunState::CorrRunning,
            RunState::CorrFailed,
            RunState::CorrDone,
            RunState::Cleaned,
        ])?;
        if runs.is_empty() {
            println!("{stage}\tno_quantified_runs");
            return Ok(None);
        }
        let design = design.unwrap_or_else(|| config.deseq2.design.clone());
        validate_model(paths, &config, &design, &contrasts)?;
        config.deseq2.design = design.clone();
        config.save(&paths.config_path)?;
        db.set_project_config(&config)?;
        if store_contrasts {
            db.replace_contrasts(&contrasts)?;
        }

        let reference = EnsemblReferenceManager::new()?.ensure_reference(paths, db, &config)?;
        let reference_guard = reference::pin(db, &reference, &config, ReferenceScope::Analysis)?;
        let validated = validate_deseq2_quant_inputs(db, paths, &config, &reference, &runs)?;
        let eligibility = quality::Snapshot::capture(db, &config)?;
        let valid_ids = validated
            .into_iter()
            .map(|run| run.run_accession)
            .collect::<std::collections::BTreeSet<_>>();
        let runs = db
            .list_active_runs()?
            .into_iter()
            .filter(|run| {
                valid_ids.contains(&run.run_accession)
                    && eligibility.eligible.contains(&run.run_accession)
            })
            .collect::<Vec<_>>();
        eligibility.verify_catalog(db, &config)?;
        if runs.is_empty() {
            bail!(
                "no valid quantified runs match current reference, scientific settings and QC policy for {stage}; inspect run errors"
            );
        }
        if runs.len() < 2 {
            bail!(
                "need at least 2 valid quantified runs for {stage}; found {}",
                runs.len()
            );
        }
        let work = tempfile::Builder::new()
            .prefix("rnaa-de-inputs-")
            .tempdir_in(&paths.support_dir)?;
        let samplesheet = work.path().join("samplesheet_quantified.tsv");
        let metadata_source = write_filtered_deseq2_samplesheet(paths, &runs, &samplesheet)?;
        Ok(Some(Self {
            config,
            stage,
            design,
            contrasts,
            reference,
            reference_guard,
            eligibility,
            runs,
            work,
            samplesheet,
            metadata_source,
        }))
    }

    fn selection(&self) -> super::de_reuse::DeSelection<'_> {
        super::de_reuse::DeSelection {
            runs: &self.runs,
            reference: &self.reference,
            reference_guard: &self.reference_guard,
            eligibility: &self.eligibility,
            design: &self.design,
            contrasts: &self.contrasts,
            stage: self.stage,
            samplesheet: &self.samplesheet,
            metadata_source: &self.metadata_source,
        }
    }

    fn model(&self) -> DeModel<'_> {
        DeModel {
            reference: &self.reference,
            design: &self.design,
            contrasts: &self.contrasts,
        }
    }

    /// The reference selection and QC policy the cohort was chosen under are
    /// still the current ones.
    fn verify_current(&self, db: &Database) -> Result<()> {
        self.reference_guard
            .verify_current(db, &self.config, ReferenceScope::Analysis)?;
        self.eligibility.verify_current(db, &self.config)
    }
}

/// The design must name sample-sheet columns, and every contrast factor too.
fn validate_model(
    paths: &ProjectPaths,
    config: &ProjectConfig,
    design: &str,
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
    validate_design_formula(&header, design, &config.metadata)?;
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

fn run_deseq2_stage_owned(
    paths: &ProjectPaths,
    db: &Database,
    config: ProjectConfig,
    command: DeCommand,
    attempt: &str,
) -> Result<(u64, u64)> {
    let current_paths = paths.with_generation_heads(db)?;
    let paths = &current_paths;
    let Some(cohort) = Cohort::select(paths, db, config, command)? else {
        return Ok((0, 0));
    };
    let config = &cohort.config;
    let ctx = StageCtx::new(paths, db, config);
    if let Some(result) = super::de_reuse::reconcile_current(ctx, &cohort.selection())? {
        return Ok(result);
    }
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner {
            project_root: fs::canonicalize(&paths.root)?,
            attempt_id: attempt.into(),
            stage: cohort.stage.into(),
            run_accession: None,
        },
    )?;
    let threads = crate::resources::resolve_scheduler_budget(config)
        .deseq2_threads
        .min(usize::try_from(resources.limits().cpu_threads).unwrap_or(usize::MAX))
        .max(1);
    let (frozen, shape) = match plan_request(ctx, &cohort, &resources)? {
        super::de_request::Prepared::Reused(result) => return Ok(result),
        super::de_request::Prepared::Fresh { frozen, shape } => (frozen, shape),
    };
    db.set_job_request(frozen.digest())?;
    let names = super::shared_de::data_names(&cohort.contrasts)?;
    let shared = SharedDe::find(ctx, &cohort, &frozen, &names, &resources)?;
    let fit = Fit {
        ctx,
        cohort: &cohort,
        frozen: &frozen,
        shared: &shared,
        names: &names,
        threads,
    };
    let fitted = if let Some(admission) = &shared.copy {
        fit.run(
            &super::de_inputs::Sources::original(frozen.inputs()),
            admission.memory_bytes(),
        )?
    } else {
        let output = paths.de_project_dir(db.project_id());
        let control = frozen
            .memory_bytes()
            .checked_add(super::converted_matrix::control_bytes(
                &(
                    config,
                    &cohort.reference,
                    &cohort.runs,
                    &cohort.contrasts,
                    &cohort.design,
                    &cohort.metadata_source,
                ),
                db,
            )?)
            .context("DE retained cohort and request memory overflow")?;
        super::de_inputs::Inputs {
            inputs: frozen.inputs(),
            shape,
            contrasts: cohort.contrasts.len(),
            control,
            output: &output,
            shared: shared.store.as_ref().map(|store| store.root()),
            stage: cohort.stage,
            db,
            paths,
            resources: &resources,
            threads,
        }
        // All decoded import state is consumed and the publication request
        // frozen before the fitting and representation allowance is released.
        .run(|sources, work| fit.run(sources, work.snapshot().requested.memory_bytes))?
        .value
    };
    drop(frozen);
    publish(db, &cohort, shared, &resources, &names, fitted)
}

/// Build and admit the frozen request, or find a current generation for it.
fn plan_request(
    ctx: StageCtx<'_>,
    cohort: &Cohort,
    resources: &ExecutionResources,
) -> Result<super::de_request::Prepared> {
    let StageCtx { paths, db, config } = ctx;
    let overhead = super::de_request::overhead(
        paths,
        &cohort.reference,
        config,
        &cohort.metadata_source,
        &cohort.runs,
        &cohort.eligibility,
        &|| db.check_job(),
    )?;
    let work = cohort.work.path().join("analysis_request.json");
    super::de_request::prepare(
        super::de_request::RequestInputs {
            input_path: &cohort.samplesheet,
            config,
            contrasts: &cohort.contrasts,
            overhead,
            work: &work,
        },
        resources,
        db,
        |input| {
            let mut request = deseq_request_with_plan_checked(
                paths,
                input,
                cohort.model(),
                config,
                cohort.stage,
                &|| db.check_job(),
            )?;
            cohort.eligibility.bind(&mut request)?;
            bind_metadata(&mut request, &cohort.metadata_source)?;
            reference::bind(&mut request, &cohort.reference_guard)?;
            cohort.verify_current(db)?;
            request.verify_current_settings(db)?;
            request.verify_inputs_checked(&|| db.check_job())?;
            Ok(request)
        },
        |request| super::de_reuse::reconcile_request(ctx, &cohort.selection(), request),
    )
}

/// The shared store, this request's claim on it, and a foreign result to copy
/// (with its admitted copy allowance) when one matches.
struct SharedDe {
    store: Option<rnaa_core::shared_store::SharedStore>,
    claim: Option<rnaa_core::shared_store::SharedResultClaim>,
    source: Option<rnaa_core::shared_store::SharedResult>,
    copy: Option<super::shared_de::CopyAdmission>,
}

impl SharedDe {
    fn find(
        ctx: StageCtx<'_>,
        cohort: &Cohort,
        frozen: &FrozenAnalysisRequest<DeOptions>,
        names: &[String],
        resources: &ExecutionResources,
    ) -> Result<Self> {
        let StageCtx { paths, db, config } = ctx;
        let store = super::shared_de::store(paths, config)?;
        let claim = store
            .as_ref()
            .map(|store| {
                store.claim_result_key(
                    OutputGroup::De,
                    frozen.result_key(),
                    db,
                    resources.timeout(),
                )
            })
            .transpose()?;
        let found = claim
            .as_ref()
            .map(|claim| {
                super::shared_de::find(claim, frozen, config, &cohort.contrasts, db, resources)
            })
            .transpose()?
            .flatten();
        let (source, copy) = if let Some(source) = found {
            let store = store.as_ref().context("shared DE source has no store")?;
            let (source, copy) =
                super::shared_de::admit(source, frozen, names, store, paths, db, resources)?;
            (Some(source), Some(copy))
        } else {
            (None, None)
        };
        Ok(Self {
            store,
            claim,
            source,
            copy,
        })
    }
}

/// A sealed but unpublished generation and its frozen publication request.
struct Fitted {
    generation: Generation,
    paths: ProjectPaths,
    outputs: Vec<std::path::PathBuf>,
    request: FrozenAnalysisRequest<DeOptions>,
}

/// Everything one fit (or shared copy) needs once its inputs are admitted.
struct Fit<'a> {
    ctx: StageCtx<'a>,
    cohort: &'a Cohort,
    frozen: &'a FrozenAnalysisRequest<DeOptions>,
    shared: &'a SharedDe,
    names: &'a [String],
    threads: usize,
}

impl Fit<'_> {
    fn run(&self, sources: &super::de_inputs::Sources<'_>, allowance: u64) -> Result<Fitted> {
        let StageCtx { paths, db, config } = self.ctx;
        let cohort = self.cohort;
        let stage = cohort.stage;
        let mut request = self.frozen.load_checked(&|| db.check_job())?;
        self.frozen.remove_checked(&|| db.check_job())?;
        cohort.verify_current(db)?;
        request.verify_current_settings(db)?;
        request.verify_inputs_checked(&|| db.check_job())?;

        let generation = Generation::begin(db, OutputGroup::De, stage)?;
        let output_paths = generation.paths(paths)?;
        let paths = &output_paths;
        let samplesheet = paths
            .de_project_dir(db.project_id())
            .join("samplesheet_quantified.tsv");
        fs::create_dir_all(samplesheet.parent().context("DE directory has no parent")?)?;
        let sheet = request
            .inputs
            .iter()
            .find(|f| f.kind == "SAMPLESHEET")
            .context("DE request samplesheet missing")?;
        super::inputs::copy_witness_checked(sheet, &samplesheet, &|| db.check_job())?;
        request.relocate_input("SAMPLESHEET", &samplesheet)?;
        crate::analysis::inputs::freeze_metadata_source_checked(
            &mut request,
            &cohort.metadata_source,
            &generation.head().payload_path,
            &|| db.check_job(),
        )?;
        db.set_project_stage_state(stage, ProjectStageState::Running, None)?;
        db.append_event(
            stage,
            None,
            "stage started",
            serde_json::json!({
                "design": cohort.design,
                "contrasts": cohort.contrasts,
                "runs": cohort.runs.len(),
            }),
        )?;
        let computation =
            if let (Some(source), Some(admission)) = (&self.shared.source, &self.shared.copy) {
                super::shared_de::materialize(
                    StageCtx::new(paths, db, config),
                    source,
                    admission,
                    &mut request,
                    self.names,
                    &generation.head().payload_path,
                )
            } else {
                RustDeseq2Runner::with_threads(self.threads).deseq2_with_sources_checked(
                    rnaa_stages::deseq2::DeseqJob {
                        project_id: db.project_id(),
                        samplesheet: &samplesheet,
                        model: cohort.model(),
                        inputs: Some(&request.inputs),
                    },
                    paths,
                    config,
                    sources,
                    &|| db.check_job(),
                )
            };
        let sealed = computation.and_then(|outputs| {
            db.check_job()?;
            request.seal_checked(
                &paths
                    .de_project_dir(db.project_id())
                    .join("deseq2_manifest.json"),
                &outputs,
                self.shared.copy.as_ref().map(|a| a.cap),
                &|| db.check_job(),
            )?;
            Ok(outputs)
        });
        let outputs = match sealed {
            Ok(outputs) => outputs,
            Err(err) => {
                let message = format!("{err:#}");
                db.set_project_stage_state(stage, ProjectStageState::Failed, Some(&message))?;
                db.append_event(
                    stage,
                    None,
                    "stage failed",
                    serde_json::json!({ "error": message }),
                )?;
                return Err(err);
            }
        };
        // Freeze the relocated request under the existing fitting/copy allowance,
        // then release both its decoded design and every foreign source claim before
        // the independent final publication wait.
        let request = request.freeze_checked(
            &cohort.work.path().join("publication_request.json"),
            allowance / 128,
            &|| db.check_job(),
        )?;
        Ok(Fitted {
            generation,
            paths: output_paths,
            outputs,
            request,
        })
    }
}

/// Admit, seal and commit a fitted generation, registering its shared views.
fn publish(
    db: &Database,
    cohort: &Cohort,
    shared: SharedDe,
    resources: &ExecutionResources,
    names: &[String],
    fitted: Fitted,
) -> Result<(u64, u64)> {
    let Fitted {
        mut generation,
        paths,
        outputs,
        request: frozen,
    } = fitted;
    let paths = &paths;
    let config = &cohort.config;
    let stage = cohort.stage;
    let SharedDe {
        store,
        claim,
        source,
        copy,
    } = shared;
    let suspended = source.map(|source| source.suspend()).transpose()?;
    drop(copy);
    let view_paths = names
        .iter()
        .map(|name| paths.de_project_dir(db.project_id()).join(name))
        .collect::<Vec<_>>();
    let publication = super::de_publication::admit(
        db,
        resources,
        &mut generation,
        paths,
        &frozen,
        &view_paths,
        super::de_publication::Shared {
            store: store.as_ref(),
            source: suspended,
        },
    )?;
    let db = &publication.db;
    let request = frozen.load_checked(&|| db.check_job())?;
    frozen.remove_checked(&|| db.check_job())?;
    let descriptor = paths
        .de_project_dir(db.project_id())
        .join("rnaa_deseq2_request.json");
    request.write_descriptor_checked(&descriptor, Some(publication.max_json_bytes), &|| {
        db.check_job()
    })?;
    let mut registered = outputs.clone();
    registered.push(descriptor);
    let mut records = prepare_analysis_artifacts(db, &registered, OutputGroup::De)?;
    let views = publication
        .views
        .as_ref()
        .zip(store.as_ref())
        .map(|(plan, store)| {
            super::views::Prepared::prepare(
                plan,
                &view_paths,
                db,
                store,
                &publication.work,
                &mut records,
            )
        })
        .transpose()?;
    let recorded = records.len() as u64;
    cohort.verify_current(db)?;
    request.verify_current_settings(db)?;
    request.verify_inputs()?;
    generation.seal_request(&registered, &request.request, &request.inputs)?;
    if let Some(source) = &publication.source {
        source.verify_current()?;
    }
    if let Some(claim) = &claim {
        claim.prepare(db, generation.head())?;
    }
    generation.commit_prepared(
        &records,
        |db| views.as_ref().map_or(Ok(()), |views| views.register(db)),
        |db| {
            request.verify_settings_catalog(db)?;
            cohort
                .reference_guard
                .verify_catalog(db, config, ReferenceScope::Analysis)?;
            cohort.eligibility.verify_catalog(db, config)?;
            db.set_project_stage_state(stage, ProjectStageState::Done, None)?;
            db.append_event(
                stage,
                None,
                "stage completed",
                serde_json::json!({
                    "outputs_recorded": recorded,
                    "contributing_runs": cohort.runs.len(),
                }),
            )?;
            Ok(())
        },
    )?;
    if let Some(views) = &views {
        views.finish()?;
    }
    Ok((outputs.len() as u64, recorded))
}
