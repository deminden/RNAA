//! Correlation and enrichment request snapshots, execution, reuse and publication.
use crate::analysis::inputs::bind_metadata;
use crate::analysis::prepare_analysis_artifacts;
use crate::cli::CorrArgs;
use crate::ingest::inputs::recover_interrupted_work;
use crate::resources::resolve_scheduler_budget;
use crate::{quality, reference};
use anyhow::Context;
use anyhow::{Result, bail};
use rnaa_core::Database;
use rnaa_core::config::ProjectConfig;
use rnaa_core::generations::{Generation, OutputGroup};
use rnaa_core::jobs::{JobLease, JobOutcome};
use rnaa_core::paths::ProjectPaths;
use rnaa_core::references::ReferenceScope;
use rnaa_core::resources::{ExecutionResources, ReservationOwner};
use rnaa_core::state::{ProjectStageState, RunState};
use rnaa_stages::analysis_request::{AnalysisRequest, CorrOptions};
use rnaa_stages::corr::ModuleGseaParams;
use rnaa_stages::refs::EnsemblReferenceManager;
use serde_json::json;
use std::fs;
use std::path::PathBuf;

fn bind_matrix_header(
    request: &mut AnalysisRequest<CorrOptions>,
    witness: Option<&rnaa_core::ManifestArtifact>,
    check: &impl Fn() -> Result<()>,
) -> Result<()> {
    if let Some(witness) = witness {
        let mut matrices = request.inputs.iter().filter(|input| input.kind == "MATRIX");
        if matrices.next() != Some(witness)
            || matrices.next().is_some()
            || !witness.matches_file_checked(check)?
        {
            bail!("correlation matrix changed while preparing its sample metadata");
        }
        request.observe_input(witness.clone());
    }
    Ok(())
}

fn corr_module_params(args: &CorrArgs) -> Option<ModuleGseaParams> {
    args.module_gmt.as_ref().map(|path| ModuleGseaParams {
        gmt_path: path.clone(),
        top_genes: args.module_top,
        min_module_size: args.module_min_size,
        neighbors: args.module_neighbors,
        permutations: args.fgsea_permutations,
        seed: args.fgsea_seed,
        pathway_min_size: args.fgsea_min_size,
        pathway_max_size: args.fgsea_max_size,
        degrees_of_freedom: None,
    })
}

/// Reuse a correlation generation for `request` if one is current;
/// `reuse` carries the project, cohort and reference to check against.
fn reconcile_corr_stage(
    reuse: super::reuse::AnalysisReuse<'_>,
    request: &AnalysisRequest<CorrOptions>,
    bounds: Option<super::reuse::ReuseBounds>,
) -> Result<Option<(u64, u64)>> {
    let super::reuse::AnalysisReuse {
        paths, db, config, ..
    } = reuse;
    let contract = super::corr_contract::Contract::new(
        config,
        request
            .inputs
            .iter()
            .any(|source| source.kind == "ANNOTATION"),
    )?;
    let reused = reuse.reconcile_checked(
        request,
        |paths| {
            let corr_dir = paths.corr_project_dir(db.project_id());
            let outputs = contract.required(paths, db.project_id());
            super::reuse::OutputContract {
                descriptor: corr_dir.join("rnaa_corr_request.json"),
                manifest: paths.manifest_path("corr", db.project_id()),
                required: outputs,
            }
        },
        bounds,
    )?;
    if reused.is_some() {
        let indexed = (|| -> Result<()> {
            if let Some(store) = super::shared_de::store(paths, config)?
                && let Some(head) = db.generation_head(OutputGroup::Corr, db.project_id())?
            {
                store.register_result(db, &head)?;
            }
            Ok(())
        })();
        if let Err(error) = indexed {
            tracing::warn!(%error, "local correlation is healthy but shared discovery registration is unavailable");
        }
    }
    Ok(reused)
}

pub(crate) fn cmd_corr(
    paths: &ProjectPaths,
    db: &Database,
    config: ProjectConfig,
    args: CorrArgs,
) -> Result<()> {
    if let Some(matrix) = &args.matrix {
        rnaa_core::codec_scratch::ensure_scientific_source(std::path::Path::new(matrix))?;
    }
    let mut lease = JobLease::try_acquire(db, "corr", None, &[])?.ok_or_else(|| {
        anyhow::anyhow!("another analysis worker owns this project; inspect `rnaa jobs list`")
    })?;
    let result = lease
        .database()
        .with_job_check_session()
        .and_then(|scoped| cmd_corr_owned(paths, &scoped, config, args, lease.attempt_id()));
    match result {
        Ok(()) => lease.finish(JobOutcome::Succeeded, None),
        Err(error) => {
            let _ = lease.database().set_project_stage_state(
                "corr",
                ProjectStageState::Failed,
                Some(&format!("{error:#}")),
            );
            lease.finish(JobOutcome::Failed, Some(&format!("{error:#}")))?;
            Err(error)
        }
    }
}

fn cmd_corr_owned(
    paths: &ProjectPaths,
    db: &Database,
    mut config: ProjectConfig,
    mut args: CorrArgs,
    attempt: &str,
) -> Result<()> {
    let current_paths = paths.with_generation_heads(db)?;
    let paths = &current_paths;
    rnaa_core::samplesheet::publication::recover_view(db, paths, Default::default())?;
    recover_interrupted_work(db)?;
    db.set_project_stage_state("corr", ProjectStageState::Pending, None)?;
    if let Some(adjust) = &args.adjust {
        config.corr.adjust = adjust.clone();
    }
    if let Some(model) = &args.model {
        config.corr.model = model.clone();
    }
    if let Some(method) = &args.method {
        config.corr.method = method.clone();
    }
    if let Some(geneset) = &args.geneset {
        config.corr.geneset = geneset.clone();
    }
    if let Some(out_spec) = &args.out_spec {
        config.corr.output = out_spec.clone();
    }
    config.corr.matrix = if let Some(matrix) = &mut args.matrix {
        let selected = PathBuf::from(&*matrix)
            .canonicalize()
            .context("failed to locate correlation matrix")?;
        *matrix = selected
            .to_str()
            .context("correlation matrix path is not valid UTF-8")?
            .to_owned();
        let selected_de = paths
            .de_project_dir(db.project_id())
            .join("vst.h5")
            .canonicalize()
            .ok();
        (selected_de.as_ref() != Some(&selected)).then_some(selected)
    } else {
        None
    };
    if let Some(path) = &mut args.module_gmt {
        *path = path
            .canonicalize()
            .context("failed to locate module pathway file")?;
    }
    let modules = corr_module_params(&args);
    if let Some(params) = &modules {
        params.validate()?;
    }
    config.corr.modules = modules.as_ref().map(Into::into);
    config.save(&paths.config_path)?;
    db.set_project_config(&config)?;
    let reference = EnsemblReferenceManager::new()?.ensure_reference(paths, db, &config)?;

    let reference_guard = reference::pin(db, &reference, &config, ReferenceScope::Analysis)?;
    let runs = db.list_active_runs_in_states(&[
        RunState::QuantDone,
        RunState::Cleaned,
        RunState::DeDone,
        RunState::CorrFailed,
        RunState::CorrRunning,
        RunState::CorrDone,
    ])?;
    if runs.is_empty() {
        bail!("no quantified runs found; quantify the cohort before correlation");
    }

    let eligibility = quality::Snapshot::capture(db, &config)?;
    let completed = runs
        .into_iter()
        .map(|run| run.run_accession)
        .collect::<std::collections::BTreeSet<_>>();
    let mut runs = db
        .list_active_runs()?
        .into_iter()
        .filter(|run| {
            completed.contains(&run.run_accession)
                && eligibility.eligible.contains(&run.run_accession)
        })
        .collect::<Vec<_>>();
    eligibility.verify_catalog(db, &config)?;
    if runs.is_empty() {
        bail!("no quantified runs are currently eligible; reevaluate QC before correlation");
    }
    let metadata_staging = tempfile::Builder::new()
        .prefix("rnaa-corr-metadata-")
        .tempdir_in(&paths.support_dir)?;
    let matrix_path = args
        .matrix
        .as_ref()
        .map(PathBuf::from)
        .unwrap_or_else(|| paths.de_project_dir(db.project_id()).join("vst.h5"));
    if !matrix_path.exists() {
        bail!(
            "missing matrix at {}; run `rnaa deseq2` first or pass --matrix",
            matrix_path.display()
        );
    }
    let matrix_path = matrix_path
        .canonicalize()
        .context("failed to pin the matrix's canonical input path")?;

    // An explicit path to the selected DE matrix has the same producer proof
    // as the default. Its biological columns need not include inactive history.
    let current_de_matrix = paths.de_project_dir(db.project_id()).join("vst.h5");
    let uses_de_matrix = args.matrix.is_none()
        || matrix_path
            .canonicalize()
            .ok()
            .zip(current_de_matrix.canonicalize().ok())
            .is_some_and(|(given, selected)| given == selected);

    let mut resources = None;
    let metadata = super::corr_metadata::Inputs {
        paths,
        db,
        config: &config,
        runs: &runs,
        eligibility: &eligibility,
        reference: &reference,
        reference_guard: &reference_guard,
        matrix: &matrix_path,
        producer: uses_de_matrix,
        staging: metadata_staging.path(),
        attempt,
    }
    .prepare(&mut resources)?;
    let mut metadata_sheet = metadata.sheet;
    let metadata_source = metadata.source;
    let matrix_witness = Some(metadata.matrix);
    if let Some(selected) = metadata.runs {
        runs = selected;
    }
    let module_params = corr_module_params(&args);
    let preparation = super::corr_preparation::Inputs {
        attempt,
        matrix: &matrix_path,
        sheet: &metadata_sheet,
        annotation: reference.gene_annotation_path.as_deref(),
        config: &config,
        modules: module_params.as_ref(),
        matrix_bytes: matrix_witness.as_ref().map(|w| w.bytes),
        source_bytes: metadata_source.bytes,
    };
    let bind = |request: &mut AnalysisRequest<CorrOptions>| -> Result<()> {
        bind_matrix_header(request, matrix_witness.as_ref(), &|| db.check_job())?;
        eligibility.bind(request)?;
        bind_metadata(request, &metadata_source)?;
        reference::bind(request, &reference_guard)
    };
    let reconcile = |bounded: &Database,
                     request: &AnalysisRequest<CorrOptions>,
                     bounds: super::reuse::ReuseBounds|
     -> Result<bool> {
        let reuse = super::reuse::AnalysisReuse {
            paths,
            db: bounded,
            config: &config,
            runs: &runs,
            eligibility: &eligibility,
            reference: &reference_guard,
            group: OutputGroup::Corr,
            stage: "corr",
        };
        Ok(reconcile_corr_stage(reuse, request, Some(bounds))?.is_some())
    };
    let admit_cache = match preparation.try_reuse(db, paths, &bind, &reconcile) {
        Ok(true) => return Ok(()),
        Ok(false) => false,
        Err(error) => {
            db.check_job()?;
            tracing::debug!(error=%error,"bounded correlation cache proof requires admitted validation");
            true
        }
    };
    let resources = match resources {
        Some(resources) => resources,
        None => ExecutionResources::open(
            &config.resources,
            ReservationOwner {
                project_root: fs::canonicalize(&paths.root)?,
                attempt_id: attempt.into(),
                stage: "corr".into(),
                run_accession: None,
            },
        )?,
    };
    let threads = resolve_scheduler_budget(&config)
        .corr_threads
        .min(usize::try_from(resources.limits().cpu_threads).unwrap_or(usize::MAX));
    if admit_cache && preparation.try_reuse_admitted(&resources, db, paths, &bind, &reconcile)? {
        return Ok(());
    }
    // Small healthy cache reuse above deliberately needs no converted decoder
    // or compute pool. Actual computation now rebuilds metadata from the live
    // converted header and preserves its complete logical matrix witness.
    let mut metadata_capacity = None;
    if let Some(converted) = (super::corr_metadata::Inputs {
        paths,
        db,
        config: &config,
        runs: &runs,
        eligibility: &eligibility,
        reference: &reference,
        reference_guard: &reference_guard,
        matrix: &matrix_path,
        producer: uses_de_matrix,
        staging: metadata_staging.path(),
        attempt,
    })
    .prepare_converted(&resources)?
    {
        if Some(&converted.value.matrix) != matrix_witness.as_ref()
            || converted.value.source != metadata_source
        {
            bail!("converted header differs from its frozen logical source observations");
        }
        metadata_sheet = converted.value.sheet;
        if let Some(selected) = converted.value.runs {
            runs = selected;
        }
        metadata_capacity = Some(converted.work);
    }
    let converted_header = metadata_capacity.is_some();
    let runs = super::corr_metadata::RetainedRuns {
        rows: runs,
        _capacity: metadata_capacity,
    };
    let preparation = super::corr_preparation::Inputs {
        attempt,
        matrix: &matrix_path,
        sheet: &metadata_sheet,
        annotation: reference.gene_annotation_path.as_deref(),
        config: &config,
        modules: module_params.as_ref(),
        matrix_bytes: matrix_witness.as_ref().map(|w| w.bytes),
        source_bytes: metadata_source.bytes,
    };
    let reconcile = |bounded: &Database,
                     request: &AnalysisRequest<CorrOptions>,
                     bounds: super::reuse::ReuseBounds|
     -> Result<bool> {
        let reuse = super::reuse::AnalysisReuse {
            paths,
            db: bounded,
            config: &config,
            runs: &runs,
            eligibility: &eligibility,
            reference: &reference_guard,
            group: OutputGroup::Corr,
            stage: "corr",
        };
        Ok(reconcile_corr_stage(reuse, request, Some(bounds))?.is_some())
    };
    // Header interpretation can change the prepared metadata path for an
    // annotated legacy matrix. Recheck its exact request before any native fit.
    if converted_header {
        match preparation.try_reuse(db, paths, &bind, &reconcile) {
            Ok(true) => return Ok(()),
            Ok(false) => {}
            Err(error) => {
                db.check_job()?;
                tracing::debug!(error=%error, "converted header cache proof requires admitted validation");
                if preparation.try_reuse_admitted(&resources, db, paths, &bind, &reconcile)? {
                    return Ok(());
                }
            }
        }
    }
    let mut prepared = preparation.prepare(&resources, db, paths)?;
    bind(&mut prepared.request)?;
    if reconcile(&prepared.db, &prepared.request, prepared.bounds)? {
        return Ok(());
    }
    reference_guard.verify_current(&prepared.db, &config, ReferenceScope::Analysis)?;
    eligibility.verify_current(&prepared.db, &config)?;
    prepared.request.verify_current_settings(&prepared.db)?;
    prepared.request.verify_inputs_checked(&|| db.check_job())?;
    db.set_job_request(&prepared.request.request.digest()?)?;

    let mut generation = Generation::begin(db, OutputGroup::Corr, "corr")?;
    let mut output_paths = generation.paths(paths)?;
    fs::create_dir_all(&output_paths.corr_dir)?;
    output_paths.metadata_dir = generation.head().payload_path.join("metadata");
    fs::create_dir_all(&output_paths.metadata_dir)?;
    let frozen_metadata = output_paths.metadata_dir.join(
        metadata_sheet
            .file_name()
            .context("metadata sheet has no file name")?,
    );
    let metadata_witness = prepared
        .request
        .inputs
        .iter()
        .find(|s| s.kind == "METADATA")
        .context("correlation metadata witness missing")?;
    super::inputs::copy_witness_checked(metadata_witness, &frozen_metadata, &|| db.check_job())?;
    let paths = &output_paths;
    let corr_request_manifest = paths
        .corr_project_dir(db.project_id())
        .join("rnaa_corr_request.json");
    prepared
        .request
        .relocate_input("METADATA", &frozen_metadata)?;
    crate::analysis::inputs::freeze_metadata_source_checked(
        &mut prepared.request,
        &metadata_source,
        &generation.head().payload_path,
        &|| db.check_job(),
    )?;
    let frozen_request =
        prepared.freeze(&paths.metadata_dir.join(".rnaa_corr_request_work.json"))?;
    let shared_store = super::shared_de::store(paths, &config)?;
    let contract = super::corr_contract::Contract::new(
        &config,
        frozen_request
            .inputs()
            .iter()
            .any(|input| input.kind == "ANNOTATION"),
    )?;
    let shared_claim = shared_store
        .as_ref()
        .map(|store| {
            store.claim_result_key(
                OutputGroup::Corr,
                frozen_request.result_key(),
                db,
                resources.timeout(),
            )
        })
        .transpose()?;
    let shared_source = shared_claim
        .as_ref()
        .map(|claim| super::shared_corr::find(claim, &frozen_request, &contract, db, &resources))
        .transpose()?
        .flatten();
    db.set_project_stage_state("corr", ProjectStageState::Running, None)?;
    db.append_event(
        "corr",
        None,
        "corr stage started",
        serde_json::json!({
            "matrix": matrix_path.display().to_string(),
            "model": config.corr.model,
            "method": config.corr.method,
            "output": config.corr.output,
            "geneset": config.corr.geneset,
            "gene_annotation": reference
                .gene_annotation_path
                .as_ref()
                .map(|path| path.display().to_string()),
            "module_gmt": args.module_gmt.as_ref().map(|path| path.display().to_string()),
            "module_top": args.module_top,
            "module_min_size": args.module_min_size,
            "fgsea_permutations": args.fgsea_permutations,
        }),
    )?;

    let computation = (|| {
        if let Some(source) = shared_source {
            let (source, admission) = super::shared_corr::admit(
                source,
                &frozen_request,
                &contract,
                paths,
                db,
                &resources,
            )?;
            let (outputs, witnesses) = super::shared_corr::materialize(
                crate::context::StageCtx::new(paths, db, &config),
                &source,
                &admission,
                &frozen_request,
                &contract,
                &generation.head().payload_path,
            )?;
            let token = source.suspend()?;
            drop(admission);
            return Ok((outputs, Some(token), witnesses));
        }
        super::corr_execution::Inputs {
            paths,
            matrix: &matrix_path,
            metadata: &frozen_metadata,
            request: &frozen_request,
            config: &config,
            modules: module_params.as_ref(),
            annotation: reference.gene_annotation_path.as_deref(),
            resources: &resources,
            db,
            threads,
        }
        .run()
        .map(|(outputs, witnesses)| (outputs, None, witnesses))
    })();
    let (outputs, suspended_source, producer_files) = match computation {
        Ok(result) => result,
        Err(error) => {
            let message = format!("{error:#}");
            db.set_project_stage_state("corr", ProjectStageState::Failed, Some(&message))?;
            db.append_event("corr", None, "corr stage failed", json!({"error":message}))?;
            return Err(error);
        }
    };
    let selected = paths.corr_dir.join("selected_matrix.h5");
    let has_selection = producer_files
        .iter()
        .any(|file| std::path::Path::new(&file.path) == selected);
    if selected.try_exists()? != has_selection {
        bail!("selected matrix differs from its producer receipt");
    }
    let selected = has_selection.then_some(selected);
    let mut view_paths = contract.data(&paths.corr_dir, db.project_id());
    view_paths.extend(selected.iter().cloned());
    let publication = super::corr_publication::admit_frozen(
        &resources,
        db,
        &mut generation,
        paths,
        &frozen_request,
        super::corr_publication::Shared {
            root: shared_store.as_ref().map(|store| store.root()),
            view_paths: &view_paths,
            producer_files: &producer_files,
            retained_memory: 0,
            source: suspended_source,
        },
    )?;
    let db = &publication.db;
    let analysis_request = frozen_request.load_checked(&|| db.check_job())?;
    frozen_request.remove_checked(&|| db.check_job())?;
    let declared = super::corr_publication::verify_producer_outputs(db, paths, &view_paths)?;
    for path in &view_paths {
        if !declared
            .iter()
            .chain(&producer_files)
            .any(|file| std::path::Path::new(&file.path) == path)
        {
            bail!(
                "correlation payload lacks its execution/copy producer witness: {}",
                path.display()
            );
        }
    }
    analysis_request.seal_checked(
        &paths.manifest_path("corr", db.project_id()),
        &outputs,
        Some(publication.max_json_bytes),
        &|| db.check_job(),
    )?;
    analysis_request.write_descriptor_checked(
        &corr_request_manifest,
        Some(publication.max_json_bytes),
        &|| db.check_job(),
    )?;
    let mut registered_outputs = outputs.clone();
    registered_outputs.push(corr_request_manifest.clone());
    // Selection is sealed auxiliary science. Register its ownership separately
    // from the stable public output/manifest contract used by older producers.
    registered_outputs.extend(selected);
    let mut records = prepare_analysis_artifacts(db, &registered_outputs, OutputGroup::Corr)?;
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
    db.check_job()?;
    reference_guard.verify_current(db, &config, ReferenceScope::Analysis)?;
    eligibility.verify_current(db, &config)?;
    analysis_request.verify_current_settings(db)?;
    analysis_request.verify_inputs_checked(&|| db.check_job())?;
    for file in declared.iter().chain(&producer_files) {
        if !file.matches_file_checked(|| db.check_job())? {
            bail!("correlation producer payload changed before generation sealing");
        }
    }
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
            db.set_project_stage_state("corr", ProjectStageState::Done, None)?;
            db.append_event(
                "corr",
                None,
                "corr stage completed",
                serde_json::json!({
                    "outputs_recorded": recorded,
                    "contributing_runs": runs.len()
                }),
            )?;
            Ok(())
        },
    )?;
    if let Some(views) = &views {
        views.finish()?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_stages::analysis_request::correlation_request;

    #[test]
    fn custom_header_witness_rejects_same_size_matrix_replacement() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let matrix = dir.path().join("matrix.tsv");
        let sheet = dir.path().join("sheet.tsv");
        fs::write(&matrix, "gene_id\tA\tB\ng1\t1\t2\ng2\t3\t4\n")?;
        fs::write(&sheet, "sample_id\nA\nB\n")?;
        let witness = rnaa_core::ManifestArtifact::snapshot("MATRIX", &matrix)?;
        fs::write(&matrix, "gene_id\tA\tC\ng1\t1\t2\ng2\t3\t4\n")?;
        let mut config = ProjectConfig::default();
        config.corr.adjust = "none".into();
        let mut request = correlation_request(&matrix, &sheet, None, &config, None)?;
        assert!(bind_matrix_header(&mut request, Some(&witness), &|| Ok(())).is_err());
        let current = rnaa_core::ManifestArtifact::snapshot("MATRIX", &matrix)?;
        bind_matrix_header(&mut request, Some(&current), &|| Ok(()))?;
        fs::write(&matrix, "gene_id\tA\tD\ng1\t1\t2\ng2\t3\t4\n")?;
        assert!(request.verify_inputs().is_err());
        Ok(())
    }
}
