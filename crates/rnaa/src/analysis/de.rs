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
use rnaa_stages::analysis_request::deseq_request_with_plan_checked;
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
    let mut lease = JobLease::try_acquire(db, stage, None, &[])?.ok_or_else(|| {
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

fn run_deseq2_stage_owned(
    paths: &ProjectPaths,
    db: &Database,
    mut config: ProjectConfig,
    command: DeCommand,
    attempt: &str,
) -> Result<(u64, u64)> {
    let DeCommand {
        design: design_override,
        contrasts,
        stage: stage_name,
        store_contrasts,
    } = command;
    let current_paths = paths.with_generation_heads(db)?;
    let paths = &current_paths;
    rnaa_core::samplesheet::publication::recover_view(db, paths, Default::default())?;
    db.set_project_stage_state(stage_name, ProjectStageState::Pending, None)?;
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
        println!("{stage_name}\tno_quantified_runs");
        return Ok((0, 0));
    }

    let canonical_samplesheet_path = paths.samplesheet_path();
    if !canonical_samplesheet_path.exists() {
        bail!(
            "samplesheet missing at {}; run `rnaa resolve` first",
            canonical_samplesheet_path.display()
        );
    }
    let header = read_samplesheet_header(&canonical_samplesheet_path)?;
    let design = design_override.unwrap_or_else(|| config.deseq2.design.clone());
    validate_design_formula(&header, &design, &config.metadata)?;
    for contrast in &contrasts {
        if !header.contains(&contrast.factor) {
            bail!(
                "contrast factor '{}' not found in samplesheet columns",
                contrast.factor
            );
        }
    }

    config.deseq2.design = design.clone();
    config.save(&paths.config_path)?;
    db.set_project_config(&config)?;
    if store_contrasts {
        db.replace_contrasts(&contrasts)?;
    }

    let reference = EnsemblReferenceManager::new()?.ensure_reference(paths, db, &config)?;
    let reference_guard = reference::pin(db, &reference, &config, ReferenceScope::Analysis)?;
    let validated_runs = validate_deseq2_quant_inputs(db, paths, &config, &reference, &runs)?;
    let eligibility = quality::Snapshot::capture(db, &config)?;
    let valid_ids = validated_runs
        .into_iter()
        .map(|run| run.run_accession)
        .collect::<std::collections::BTreeSet<_>>();
    let validated_runs = db
        .list_active_runs()?
        .into_iter()
        .filter(|run| {
            valid_ids.contains(&run.run_accession)
                && eligibility.eligible.contains(&run.run_accession)
        })
        .collect::<Vec<_>>();
    eligibility.verify_catalog(db, &config)?;
    if validated_runs.is_empty() {
        bail!(
            "no valid quantified runs match current reference, scientific settings and QC policy for {stage_name}; inspect run errors"
        );
    }
    if validated_runs.len() < 2 {
        bail!(
            "need at least 2 valid quantified runs for {stage_name}; found {}",
            validated_runs.len()
        );
    }
    let request_inputs = tempfile::Builder::new()
        .prefix("rnaa-de-inputs-")
        .tempdir_in(&paths.support_dir)?;
    let filtered_samplesheet_path = request_inputs.path().join("samplesheet_quantified.tsv");
    let metadata_source =
        write_filtered_deseq2_samplesheet(paths, &validated_runs, &filtered_samplesheet_path)?;
    let selection = super::de_reuse::DeSelection {
        runs: &validated_runs,
        reference: &reference,
        reference_guard: &reference_guard,
        eligibility: &eligibility,
        design: &design,
        contrasts: &contrasts,
        stage: stage_name,
        samplesheet: &filtered_samplesheet_path,
        metadata_source: &metadata_source,
    };
    if let Some((outputs, recorded)) =
        super::de_reuse::reconcile_current(StageCtx::new(paths, db, &config), &selection)?
    {
        return Ok((outputs, recorded));
    }

    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner {
            project_root: fs::canonicalize(&paths.root)?,
            attempt_id: attempt.into(),
            stage: stage_name.into(),
            run_accession: None,
        },
    )?;
    let threads = crate::resources::resolve_scheduler_budget(&config)
        .deseq2_threads
        .min(usize::try_from(resources.limits().cpu_threads).unwrap_or(usize::MAX))
        .max(1);
    let names = super::shared_de::data_names(&contrasts)?;
    let overhead = super::de_request::overhead(
        paths,
        &reference,
        &config,
        &metadata_source,
        &validated_runs,
        &eligibility,
        &|| db.check_job(),
    )?;
    let work = request_inputs.path().join("analysis_request.json");
    let prepared = super::de_request::prepare(
        super::de_request::RequestInputs {
            input_path: &filtered_samplesheet_path,
            config: &config,
            contrasts: &contrasts,
            overhead,
            work: &work,
        },
        &resources,
        db,
        |input| {
            let mut request = deseq_request_with_plan_checked(
                paths,
                input,
                DeModel {
                    reference: &reference,
                    design: &design,
                    contrasts: &contrasts,
                },
                &config,
                stage_name,
                &|| db.check_job(),
            )?;
            eligibility.bind(&mut request)?;
            bind_metadata(&mut request, &metadata_source)?;
            reference::bind(&mut request, &reference_guard)?;
            reference_guard.verify_current(db, &config, ReferenceScope::Analysis)?;
            eligibility.verify_current(db, &config)?;
            request.verify_current_settings(db)?;
            request.verify_inputs_checked(&|| db.check_job())?;
            Ok(request)
        },
        |request| {
            super::de_reuse::reconcile_request(
                StageCtx::new(paths, db, &config),
                &selection,
                request,
            )
        },
    )?;
    let (frozen, shape) = match prepared {
        super::de_request::Prepared::Reused(result) => return Ok(result),
        super::de_request::Prepared::Fresh { frozen, shape } => (frozen, shape),
    };
    db.set_job_request(frozen.digest())?;
    let shared_store = super::shared_de::store(paths, &config)?;
    let shared_claim = shared_store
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
    let shared_source = shared_claim
        .as_ref()
        .map(|claim| super::shared_de::find(claim, &frozen, &config, &contrasts, db, &resources))
        .transpose()?
        .flatten();
    let (shared_source, copy) = if let Some(source) = shared_source {
        let store = shared_store
            .as_ref()
            .context("shared DE source has no store")?;
        let (source, copy) =
            super::shared_de::admit(source, &frozen, &names, store, paths, db, &resources)?;
        (Some(source), Some(copy))
    } else {
        (None, None)
    };
    let execute = |sources: &super::de_inputs::Sources<'_>, allowance: u64| -> Result<_> {
        let mut analysis_request = frozen.load_checked(&|| db.check_job())?;
        frozen.remove_checked(&|| db.check_job())?;
        reference_guard.verify_current(db, &config, ReferenceScope::Analysis)?;
        eligibility.verify_current(db, &config)?;
        analysis_request.verify_current_settings(db)?;
        analysis_request.verify_inputs_checked(&|| db.check_job())?;

        let generation = Generation::begin(db, OutputGroup::De, stage_name)?;
        let output_paths = generation.paths(paths)?;
        let paths = &output_paths;
        let generation_sheet = paths
            .de_project_dir(db.project_id())
            .join("samplesheet_quantified.tsv");
        fs::create_dir_all(generation_sheet.parent().unwrap())?;
        let sheet = analysis_request
            .inputs
            .iter()
            .find(|f| f.kind == "SAMPLESHEET")
            .context("DE request samplesheet missing")?;
        super::inputs::copy_witness_checked(sheet, &generation_sheet, &|| db.check_job())?;
        let filtered_samplesheet_path = generation_sheet;
        analysis_request.relocate_input("SAMPLESHEET", &filtered_samplesheet_path)?;
        crate::analysis::inputs::freeze_metadata_source_checked(
            &mut analysis_request,
            &metadata_source,
            &generation.head().payload_path,
            &|| db.check_job(),
        )?;
        let runner = RustDeseq2Runner::with_threads(threads);
        db.set_project_stage_state(stage_name, ProjectStageState::Running, None)?;
        db.append_event(
            stage_name,
            None,
            "stage started",
            serde_json::json!({
                "design": design,
                "contrasts": contrasts,
                "runs": validated_runs.len(),
            }),
        )?;

        let computation = if let (Some(source), Some(admission)) = (&shared_source, &copy) {
            super::shared_de::materialize(
                StageCtx::new(paths, db, &config),
                source,
                admission,
                &mut analysis_request,
                &names,
                &generation.head().payload_path,
            )
        } else {
            runner.deseq2_with_sources_checked(
                rnaa_stages::deseq2::DeseqJob {
                    project_id: db.project_id(),
                    samplesheet: &filtered_samplesheet_path,
                    model: DeModel {
                        reference: &reference,
                        design: &design,
                        contrasts: &contrasts,
                    },
                    inputs: Some(&analysis_request.inputs),
                },
                paths,
                &config,
                sources,
                &|| db.check_job(),
            )
        };
        let outputs = match computation.and_then(|outputs| {
            db.check_job()?;
            analysis_request.seal_checked(
                &paths
                    .de_project_dir(db.project_id())
                    .join("deseq2_manifest.json"),
                &outputs,
                copy.as_ref().map(|a| a.cap),
                &|| db.check_job(),
            )?;
            Ok(outputs)
        }) {
            Ok(outputs) => outputs,
            Err(err) => {
                let message = format!("{err:#}");
                db.set_project_stage_state(stage_name, ProjectStageState::Failed, Some(&message))?;
                db.append_event(
                    stage_name,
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
        let freeze_cap = allowance / 128;
        let frozen_publication = analysis_request.freeze_checked(
            &request_inputs.path().join("publication_request.json"),
            freeze_cap,
            &|| db.check_job(),
        )?;
        Ok((generation, output_paths, outputs, frozen_publication))
    };
    let (mut generation, output_paths, outputs, frozen_publication) = if let Some(admission) = &copy
    {
        execute(
            &super::de_inputs::Sources::original(frozen.inputs()),
            admission.memory_bytes(),
        )?
    } else {
        let output = paths.de_project_dir(db.project_id());
        let control = frozen
            .memory_bytes()
            .checked_add(super::converted_matrix::control_bytes(
                &(
                    &config,
                    &reference,
                    &validated_runs,
                    &contrasts,
                    &design,
                    &metadata_source,
                ),
                db,
            )?)
            .context("DE retained cohort and request memory overflow")?;
        let retained = super::de_inputs::Inputs {
            inputs: frozen.inputs(),
            shape,
            contrasts: contrasts.len(),
            control,
            output: &output,
            shared: shared_store.as_ref().map(|store| store.root()),
            stage: stage_name,
            db,
            paths,
            resources: &resources,
            threads,
        }
        .run(|sources, work| execute(sources, work.snapshot().requested.memory_bytes))?;
        // All decoded import state has been consumed and the publication request
        // frozen before releasing the fitting and representation allowance.
        retained.value
    };
    let paths = &output_paths;
    let suspended_source = shared_source.map(|source| source.suspend()).transpose()?;
    drop(copy);
    drop(frozen);
    let view_paths = names
        .iter()
        .map(|name| paths.de_project_dir(db.project_id()).join(name))
        .collect::<Vec<_>>();
    let publication = super::de_publication::admit(
        db,
        &resources,
        &mut generation,
        paths,
        &frozen_publication,
        &view_paths,
        super::de_publication::Shared {
            store: shared_store.as_ref(),
            source: suspended_source,
        },
    )?;
    let db = &publication.db;
    let analysis_request = frozen_publication.load_checked(&|| db.check_job())?;
    frozen_publication.remove_checked(&|| db.check_job())?;
    let de_request_manifest = paths
        .de_project_dir(db.project_id())
        .join("rnaa_deseq2_request.json");
    analysis_request.write_descriptor_checked(
        &de_request_manifest,
        Some(publication.max_json_bytes),
        &|| db.check_job(),
    )?;
    let mut registered_outputs = outputs.clone();
    registered_outputs.push(de_request_manifest.clone());
    let mut records = prepare_analysis_artifacts(db, &registered_outputs, OutputGroup::De)?;
    let views = publication
        .views
        .as_ref()
        .zip(shared_store.as_ref())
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
    reference_guard.verify_current(db, &config, ReferenceScope::Analysis)?;
    eligibility.verify_current(db, &config)?;
    analysis_request.verify_current_settings(db)?;
    analysis_request.verify_inputs()?;
    generation.seal_request(
        &registered_outputs,
        &analysis_request.request,
        &analysis_request.inputs,
    )?;
    if let Some(source) = &publication.source {
        source.verify_current()?;
    }
    if let Some(claim) = &shared_claim {
        claim.prepare(db, generation.head())?;
    }
    generation.commit_prepared(
        &records,
        |db| views.as_ref().map_or(Ok(()), |views| views.register(db)),
        |db| {
            analysis_request.verify_settings_catalog(db)?;
            reference_guard.verify_catalog(db, &config, ReferenceScope::Analysis)?;
            eligibility.verify_catalog(db, &config)?;
            db.set_project_stage_state(stage_name, ProjectStageState::Done, None)?;
            db.append_event(
                stage_name,
                None,
                "stage completed",
                serde_json::json!({
                    "outputs_recorded": recorded,
                    "contributing_runs": validated_runs.len(),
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
