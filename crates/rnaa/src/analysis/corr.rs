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
        community_resolution: args.module_communities.map(rnaa_core::config::Resolution),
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
    let mut lease = JobLease::try_acquire(db, rnaa_core::jobs::JobStage::Corr, None, &[])?
        .ok_or_else(|| {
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

/// Apply command-line overrides to the correlation settings and persist them.
fn apply_overrides(
    paths: &ProjectPaths,
    db: &Database,
    config: &mut ProjectConfig,
    args: &mut CorrArgs,
) -> Result<Option<ModuleGseaParams>> {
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
    let modules = corr_module_params(args);
    if let Some(params) = &modules {
        params.validate()?;
    }
    config.corr.modules = modules.as_ref().map(Into::into);
    config.save(&paths.config_path)?;
    db.set_project_config(config)?;
    Ok(modules)
}

/// What `rnaa corr` runs on: settings after overrides, the pinned reference,
/// the QC snapshot and the matrix.
struct CorrCohort {
    config: ProjectConfig,
    args: CorrArgs,
    modules: Option<ModuleGseaParams>,
    reference: rnaa_core::ReferenceBundle,
    reference_guard: rnaa_core::references::ReferenceSelection,
    eligibility: quality::Snapshot,
    matrix: PathBuf,
    /// The matrix is the selected DE producer's, so its cohort is proven.
    uses_de_matrix: bool,
    staging: tempfile::TempDir,
}

impl CorrCohort {
    /// Pin the reference, select quantified QC-eligible runs and locate the
    /// matrix.
    fn select(
        paths: &ProjectPaths,
        db: &Database,
        config: ProjectConfig,
        args: CorrArgs,
        modules: Option<ModuleGseaParams>,
    ) -> Result<(Self, Vec<rnaa_core::RunRecord>)> {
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
        let runs = db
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
        let staging = tempfile::Builder::new()
            .prefix("rnaa-corr-metadata-")
            .tempdir_in(&paths.support_dir)?;
        let current_de_matrix = paths.de_project_dir(db.project_id()).join("vst.h5");
        let matrix = args
            .matrix
            .as_ref()
            .map(PathBuf::from)
            .unwrap_or_else(|| current_de_matrix.clone());
        if !matrix.exists() {
            bail!(
                "missing matrix at {}; run `rnaa deseq2` first or pass --matrix",
                matrix.display()
            );
        }
        let matrix = matrix
            .canonicalize()
            .context("failed to pin the matrix's canonical input path")?;
        // An explicit path to the selected DE matrix has the same producer proof
        // as the default. Its biological columns need not include inactive history.
        let uses_de_matrix = args.matrix.is_none()
            || current_de_matrix
                .canonicalize()
                .is_ok_and(|selected| selected == matrix);
        let cohort = Self {
            config,
            args,
            modules,
            reference,
            reference_guard,
            eligibility,
            matrix,
            uses_de_matrix,
            staging,
        };
        Ok((cohort, runs))
    }

    fn metadata<'a>(
        &'a self,
        paths: &'a ProjectPaths,
        db: &'a Database,
        runs: &'a [rnaa_core::RunRecord],
        attempt: &'a str,
    ) -> super::corr_metadata::Inputs<'a> {
        super::corr_metadata::Inputs {
            paths,
            db,
            config: &self.config,
            runs,
            eligibility: &self.eligibility,
            reference: &self.reference,
            reference_guard: &self.reference_guard,
            matrix: &self.matrix,
            producer: self.uses_de_matrix,
            staging: self.staging.path(),
            attempt,
        }
    }

    fn verify_current(&self, db: &Database) -> Result<()> {
        self.reference_guard
            .verify_current(db, &self.config, ReferenceScope::Analysis)?;
        self.eligibility.verify_current(db, &self.config)
    }
}

/// One correlation attempt over a selected cohort and its metadata witnesses.
struct Corr<'a> {
    paths: &'a ProjectPaths,
    db: &'a Database,
    cohort: &'a CorrCohort,
    attempt: &'a str,
    metadata_source: rnaa_core::ManifestArtifact,
    matrix_witness: Option<rnaa_core::ManifestArtifact>,
}

impl Corr<'_> {
    fn preparation<'b>(
        &'b self,
        sheet: &'b std::path::Path,
    ) -> super::corr_preparation::Inputs<'b> {
        let cohort = self.cohort;
        super::corr_preparation::Inputs {
            attempt: self.attempt,
            matrix: &cohort.matrix,
            sheet,
            annotation: cohort.reference.gene_annotation_path.as_deref(),
            config: &cohort.config,
            modules: cohort.modules.as_ref(),
            matrix_bytes: self.matrix_witness.as_ref().map(|w| w.bytes),
            source_bytes: self.metadata_source.bytes,
        }
    }

    fn bind(&self, request: &mut AnalysisRequest<CorrOptions>) -> Result<()> {
        bind_matrix_header(request, self.matrix_witness.as_ref(), &|| {
            self.db.check_job()
        })?;
        self.cohort.eligibility.bind(request)?;
        bind_metadata(request, &self.metadata_source)?;
        reference::bind(request, &self.cohort.reference_guard)
    }

    fn reconcile(
        &self,
        runs: &[rnaa_core::RunRecord],
        bounded: &Database,
        request: &AnalysisRequest<CorrOptions>,
        bounds: super::reuse::ReuseBounds,
    ) -> Result<bool> {
        let reuse = super::reuse::AnalysisReuse {
            paths: self.paths,
            db: bounded,
            config: &self.cohort.config,
            runs,
            eligibility: &self.cohort.eligibility,
            reference: &self.cohort.reference_guard,
            group: OutputGroup::Corr,
            stage: "corr",
        };
        Ok(reconcile_corr_stage(reuse, request, Some(bounds))?.is_some())
    }

    /// Reuse a current generation if one matches, first within the small
    /// startup envelope and then, if that cannot decide, under admitted
    /// resources. `Some(true)` means reused; `Some(false)` means compute;
    /// `None` means the admitted check is still needed.
    fn try_reuse(
        &self,
        runs: &[rnaa_core::RunRecord],
        sheet: &std::path::Path,
    ) -> Result<Option<bool>> {
        let preparation = self.preparation(sheet);
        let bind = |request: &mut AnalysisRequest<CorrOptions>| self.bind(request);
        let reconcile = |bounded: &Database,
                         request: &AnalysisRequest<CorrOptions>,
                         bounds: super::reuse::ReuseBounds| {
            self.reconcile(runs, bounded, request, bounds)
        };
        match preparation.try_reuse(self.db, self.paths, &bind, &reconcile) {
            Ok(reused) => Ok(Some(reused)),
            Err(error) => {
                self.db.check_job()?;
                tracing::debug!(error=%error, "bounded correlation cache proof requires admitted validation");
                Ok(None)
            }
        }
    }

    fn try_reuse_admitted(
        &self,
        resources: &ExecutionResources,
        runs: &[rnaa_core::RunRecord],
        sheet: &std::path::Path,
    ) -> Result<bool> {
        let bind = |request: &mut AnalysisRequest<CorrOptions>| self.bind(request);
        let reconcile = |bounded: &Database,
                         request: &AnalysisRequest<CorrOptions>,
                         bounds: super::reuse::ReuseBounds| {
            self.reconcile(runs, bounded, request, bounds)
        };
        self.preparation(sheet)
            .try_reuse_admitted(resources, self.db, self.paths, &bind, &reconcile)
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
    let modules = apply_overrides(paths, db, &mut config, &mut args)?;
    let (cohort, mut runs) = CorrCohort::select(paths, db, config, args, modules)?;
    let config = &cohort.config;
    let mut resources = None;
    let metadata = cohort
        .metadata(paths, db, &runs, attempt)
        .prepare(&mut resources)?;
    let mut sheet = metadata.sheet;
    if let Some(selected) = metadata.runs {
        runs = selected;
    }
    let corr = Corr {
        paths,
        db,
        cohort: &cohort,
        attempt,
        metadata_source: metadata.source,
        matrix_witness: Some(metadata.matrix),
    };
    let admit_cache = match corr.try_reuse(&runs, &sheet)? {
        Some(true) => return Ok(()),
        Some(false) => false,
        None => true,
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
    let threads = resolve_scheduler_budget(config)
        .corr_threads
        .min(usize::try_from(resources.limits().cpu_threads).unwrap_or(usize::MAX));
    if admit_cache && corr.try_reuse_admitted(&resources, &runs, &sheet)? {
        return Ok(());
    }
    // Small healthy cache reuse above deliberately needs no converted decoder
    // or compute pool. Actual computation now rebuilds metadata from the live
    // converted header and preserves its complete logical matrix witness.
    let mut capacity = None;
    if let Some(converted) = cohort
        .metadata(paths, db, &runs, attempt)
        .prepare_converted(&resources)?
    {
        if Some(&converted.value.matrix) != corr.matrix_witness.as_ref()
            || converted.value.source != corr.metadata_source
        {
            bail!("converted header differs from its frozen logical source observations");
        }
        sheet = converted.value.sheet;
        if let Some(selected) = converted.value.runs {
            runs = selected;
        }
        capacity = Some(converted.work);
    }
    let converted_header = capacity.is_some();
    let runs = super::corr_metadata::RetainedRuns {
        rows: runs,
        _capacity: capacity,
    };
    // Header interpretation can change the prepared metadata path for an
    // annotated legacy matrix. Recheck its exact request before any native fit.
    if converted_header {
        let reused = match corr.try_reuse(&runs, &sheet)? {
            Some(reused) => reused,
            None => corr.try_reuse_admitted(&resources, &runs, &sheet)?,
        };
        if reused {
            return Ok(());
        }
    }
    let mut prepared = corr.preparation(&sheet).prepare(&resources, db, paths)?;
    corr.bind(&mut prepared.request)?;
    if corr.reconcile(&runs, &prepared.db, &prepared.request, prepared.bounds)? {
        return Ok(());
    }
    cohort.verify_current(&prepared.db)?;
    prepared.request.verify_current_settings(&prepared.db)?;
    prepared.request.verify_inputs_checked(&|| db.check_job())?;
    db.set_job_request(&prepared.request.request.digest()?)?;
    let begun = begin_generation(&corr, prepared, &sheet, &resources)?;
    let computed = compute(&corr, &begun, &resources, threads)?;
    publish_corr(&corr, &runs, begun, computed, &resources)
}

/// A started correlation generation with its frozen request and metadata.
struct Begun {
    generation: Generation,
    paths: ProjectPaths,
    metadata: PathBuf,
    request: rnaa_stages::analysis_request::FrozenCorrelationRequest,
    contract: super::corr_contract::Contract,
    store: Option<rnaa_core::shared_store::SharedStore>,
    claim: Option<rnaa_core::shared_store::SharedResultClaim>,
}

fn begin_generation(
    corr: &Corr<'_>,
    mut prepared: super::corr_preparation::Prepared,
    sheet: &std::path::Path,
    resources: &ExecutionResources,
) -> Result<Begun> {
    let db = corr.db;
    let config = &corr.cohort.config;
    let generation = Generation::begin(db, OutputGroup::Corr, "corr")?;
    let mut paths = generation.paths(corr.paths)?;
    fs::create_dir_all(&paths.corr_dir)?;
    paths.metadata_dir = generation.head().payload_path.join("metadata");
    fs::create_dir_all(&paths.metadata_dir)?;
    let metadata = paths.metadata_dir.join(
        sheet
            .file_name()
            .context("metadata sheet has no file name")?,
    );
    let witness = prepared
        .request
        .inputs
        .iter()
        .find(|s| s.kind == "METADATA")
        .context("correlation metadata witness missing")?;
    super::inputs::copy_witness_checked(witness, &metadata, &|| db.check_job())?;
    prepared.request.relocate_input("METADATA", &metadata)?;
    crate::analysis::inputs::freeze_metadata_source_checked(
        &mut prepared.request,
        &corr.metadata_source,
        &generation.head().payload_path,
        &|| db.check_job(),
    )?;
    let request = prepared.freeze(&paths.metadata_dir.join(".rnaa_corr_request_work.json"))?;
    let store = super::shared_de::store(&paths, config)?;
    let contract = super::corr_contract::Contract::new(
        config,
        request
            .inputs()
            .iter()
            .any(|input| input.kind == "ANNOTATION"),
    )?;
    let claim = store
        .as_ref()
        .map(|store| {
            store.claim_result_key(
                OutputGroup::Corr,
                request.result_key(),
                db,
                resources.timeout(),
            )
        })
        .transpose()?;
    Ok(Begun {
        generation,
        paths,
        metadata,
        request,
        contract,
        store,
        claim,
    })
}

/// Correlation outputs, the suspended shared source they were copied from (if
/// any), and the producer witnesses of auxiliary files.
struct Computed {
    outputs: Vec<PathBuf>,
    source: Option<rnaa_core::shared_store::SuspendedSharedResult>,
    producer_files: Vec<rnaa_core::ManifestArtifact>,
}

fn compute(
    corr: &Corr<'_>,
    begun: &Begun,
    resources: &ExecutionResources,
    threads: usize,
) -> Result<Computed> {
    let db = corr.db;
    let cohort = corr.cohort;
    let config = &cohort.config;
    let paths = &begun.paths;
    let claim = begun.claim.as_ref();
    let source = claim
        .map(|claim| {
            super::shared_corr::find(claim, &begun.request, &begun.contract, db, resources)
        })
        .transpose()?
        .flatten();
    db.set_project_stage_state("corr", ProjectStageState::Running, None)?;
    db.append_event(
        "corr",
        None,
        "corr stage started",
        serde_json::json!({
            "matrix": cohort.matrix.display().to_string(),
            "model": config.corr.model,
            "method": config.corr.method,
            "output": config.corr.output,
            "geneset": config.corr.geneset,
            "gene_annotation": cohort.reference
                .gene_annotation_path
                .as_ref()
                .map(|path| path.display().to_string()),
            "module_gmt": cohort.args.module_gmt.as_ref().map(|path| path.display().to_string()),
            "module_top": cohort.args.module_top,
            "module_min_size": cohort.args.module_min_size,
            "fgsea_permutations": cohort.args.fgsea_permutations,
        }),
    )?;
    let computation = (|| {
        if let Some(source) = source {
            let (source, admission) = super::shared_corr::admit(
                source,
                &begun.request,
                &begun.contract,
                paths,
                db,
                resources,
            )?;
            let (outputs, producer_files) = super::shared_corr::materialize(
                crate::context::StageCtx::new(paths, db, config),
                &source,
                &admission,
                &begun.request,
                &begun.contract,
                &begun.generation.head().payload_path,
            )?;
            let source = source.suspend()?;
            drop(admission);
            return Ok(Computed {
                outputs,
                source: Some(source),
                producer_files,
            });
        }
        super::corr_execution::Inputs {
            paths,
            matrix: &cohort.matrix,
            metadata: &begun.metadata,
            request: &begun.request,
            config,
            modules: cohort.modules.as_ref(),
            annotation: cohort.reference.gene_annotation_path.as_deref(),
            resources,
            db,
            threads,
        }
        .run()
        .map(|(outputs, producer_files)| Computed {
            outputs,
            source: None,
            producer_files,
        })
    })();
    computation.or_else(|error| {
        let message = format!("{error:#}");
        db.set_project_stage_state("corr", ProjectStageState::Failed, Some(&message))?;
        db.append_event("corr", None, "corr stage failed", json!({"error":message}))?;
        Err(error)
    })
}

/// The selected matrix, when the run wrote one; it must have a producer receipt.
fn selected_matrix(
    paths: &ProjectPaths,
    producer_files: &[rnaa_core::ManifestArtifact],
) -> Result<Option<PathBuf>> {
    let selected = paths.corr_dir.join("selected_matrix.h5");
    let has_selection = producer_files
        .iter()
        .any(|file| std::path::Path::new(&file.path) == selected);
    if selected.try_exists()? != has_selection {
        bail!("selected matrix differs from its producer receipt");
    }
    Ok(has_selection.then_some(selected))
}

/// Every published view has an execution or copy producer witness.
fn require_witnesses(
    view_paths: &[PathBuf],
    declared: &[rnaa_core::ManifestArtifact],
    producer_files: &[rnaa_core::ManifestArtifact],
) -> Result<()> {
    for path in view_paths {
        if !declared
            .iter()
            .chain(producer_files)
            .any(|file| std::path::Path::new(&file.path) == path)
        {
            bail!(
                "correlation payload lacks its execution/copy producer witness: {}",
                path.display()
            );
        }
    }
    Ok(())
}

fn mark_done(db: &Database, recorded: u64, runs: usize) -> Result<()> {
    db.set_project_stage_state("corr", ProjectStageState::Done, None)?;
    db.append_event(
        "corr",
        None,
        "corr stage completed",
        serde_json::json!({
            "outputs_recorded": recorded,
            "contributing_runs": runs
        }),
    )?;
    Ok(())
}

fn publish_corr(
    corr: &Corr<'_>,
    runs: &[rnaa_core::RunRecord],
    begun: Begun,
    computed: Computed,
    resources: &ExecutionResources,
) -> Result<()> {
    let Begun {
        mut generation,
        paths,
        request: frozen_request,
        contract,
        store,
        claim,
        ..
    } = begun;
    let Computed {
        outputs,
        source,
        producer_files,
    } = computed;
    let paths = &paths;
    let db = corr.db;
    let config = &corr.cohort.config;
    let selected = selected_matrix(paths, &producer_files)?;
    let mut view_paths = contract.data(&paths.corr_dir, db.project_id());
    view_paths.extend(selected.iter().cloned());
    let publication = super::corr_publication::admit_frozen(
        resources,
        db,
        &mut generation,
        paths,
        &frozen_request,
        super::corr_publication::Shared {
            root: store.as_ref().map(|store| store.root()),
            view_paths: &view_paths,
            producer_files: &producer_files,
            retained_memory: 0,
            source,
        },
    )?;
    let db = &publication.db;
    let analysis_request = frozen_request.load_checked(&|| db.check_job())?;
    frozen_request.remove_checked(&|| db.check_job())?;
    let declared = super::corr_publication::verify_producer_outputs(db, paths, &view_paths)?;
    require_witnesses(&view_paths, &declared, &producer_files)?;
    let descriptor = paths
        .corr_project_dir(db.project_id())
        .join("rnaa_corr_request.json");
    analysis_request.seal_checked(
        &paths.manifest_path("corr", db.project_id()),
        &outputs,
        Some(publication.max_json_bytes),
        &|| db.check_job(),
    )?;
    analysis_request.write_descriptor_checked(
        &descriptor,
        Some(publication.max_json_bytes),
        &|| db.check_job(),
    )?;
    let mut registered = outputs;
    registered.push(descriptor);
    // Selection is sealed auxiliary science. Register its ownership separately
    // from the stable public output/manifest contract used by older producers.
    registered.extend(selected);
    let mut records = prepare_analysis_artifacts(db, &registered, OutputGroup::Corr)?;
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
    db.check_job()?;
    corr.cohort.verify_current(db)?;
    analysis_request.verify_current_settings(db)?;
    analysis_request.verify_inputs_checked(&|| db.check_job())?;
    for file in declared.iter().chain(&producer_files) {
        if !file.matches_file_checked(|| db.check_job())? {
            bail!("correlation producer payload changed before generation sealing");
        }
    }
    generation.seal_request(
        &registered,
        &analysis_request.request,
        &analysis_request.inputs,
    )?;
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
            analysis_request.verify_settings_catalog(db)?;
            corr.cohort
                .reference_guard
                .verify_catalog(db, config, ReferenceScope::Analysis)?;
            corr.cohort.eligibility.verify_catalog(db, config)?;
            mark_done(db, recorded, runs.len())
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
