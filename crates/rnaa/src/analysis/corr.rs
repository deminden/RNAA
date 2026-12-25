//! Correlation and enrichment request snapshots, execution, reuse and publication.
use super::currency::{AnalysisCurrency, pin_reference};
use crate::cli::CorrArgs;
use crate::ingest::inputs::recover_interrupted_work;
use crate::quality;
use crate::resources::resolve_scheduler_budget;
use anyhow::Context;
use anyhow::{Result, bail};
use rnaa_stages::analysis_request::{AnalysisRequest, CorrOptions, PendingSettings};
use rnaa_stages::corr::ProducedTables;
use rnaa_storage::config::{CorrModuleConfig, ProjectConfig};
use rnaa_storage::generations::{Generation, GenerationMetadataPlan, OutputGroup};
use rnaa_storage::jobs::{
    JobStage,
    lifecycle::{self, OwnedStage, Stage, Step},
};
use rnaa_storage::model::ArtifactKind;
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::resources::{ExecutionResources, ResourceRequest};
use rnaa_storage::shared_store::SharedResultClaim;
use rnaa_storage::state::ProjectStageState;
use rnaa_storage::{Database, Fence, StageManifest};
use std::fs;
use std::path::PathBuf;

fn corr_module_config(args: &CorrArgs) -> Option<CorrModuleConfig> {
    args.module_gmt.as_ref().map(|path| CorrModuleConfig {
        gmt_path: path.clone(),
        top_genes: args.module_top,
        min_module_size: args.module_min_size,
        neighbors: args.module_neighbors,
        permutations: args.fgsea_permutations,
        seed: args.fgsea_seed,
        pathway_min_size: args.fgsea_min_size,
        pathway_max_size: args.fgsea_max_size,
        community_resolution: args
            .module_communities
            .map(rnaa_storage::config::Resolution),
        simple_permutations: args.fgsea_simple,
    })
}

pub(crate) fn cmd_corr(
    paths: &ProjectPaths,
    db: &Database,
    mut config: ProjectConfig,
    args: CorrArgs,
) -> Result<()> {
    let explicit_matrix = args.matrix.is_some();
    let explicit_modules = args.module_gmt.is_some();
    if let Some(modules) = corr_module_config(&args) {
        config.corr.modules = Some(modules);
    }
    if let Some(adjust) = args.adjust {
        config.corr.adjust = adjust;
    }
    if let Some(model) = args.model {
        config.corr.model = model;
    }
    if let Some(method) = args.method {
        config.corr.method = method;
    }
    if let Some(geneset) = args.geneset {
        config.corr.geneset = geneset;
    }
    if let Some(out_spec) = args.out_spec {
        config.corr.output = out_spec;
    }
    if let Some(matrix) = args.matrix {
        config.corr.matrix = Some(matrix.into());
    }
    config.validate()?;
    lifecycle::run_project(
        paths,
        db,
        JobStage::Corr,
        CorrCommand {
            config,
            explicit_matrix,
            explicit_modules,
        },
    )?;
    println!("corr\tcomplete");
    Ok(())
}

/// State which effects are removed before correlation (owner decision 5: the
/// default removes the condition effect too; it must never be implicit).
fn announce_nuisance_model(corr: &rnaa_storage::config::CorrConfig) {
    if corr.adjust == rnaa_storage::config::Adjustment::Residualize {
        tracing::info!(
            model = %corr.model,
            "correlation removes the effects of the nuisance model corr.model before \
             correlating; set corr.model (for example `~ batch`) to keep condition effects, \
             or corr.adjust = \"none\" to correlate unadjusted values"
        );
    } else {
        tracing::info!("correlation uses unadjusted values (corr.adjust = \"none\")");
    }
}

/// Resolve file overrides against the selected generation.
fn pin_paths(
    paths: &ProjectPaths,
    db: &Database,
    config: &mut ProjectConfig,
    explicit_matrix: bool,
    explicit_modules: bool,
) -> Result<Option<CorrModuleConfig>> {
    if explicit_matrix && let Some(matrix) = &config.corr.matrix {
        let selected = matrix
            .canonicalize()
            .with_context(|| format!("failed to locate correlation matrix {}", matrix.display()))?;
        if selected.to_str().is_none() {
            bail!("correlation matrix path is not valid UTF-8");
        }
        let selected_de = paths
            .de_project_dir(db.project_id())
            .join("vst.h5")
            .canonicalize()
            .ok();
        config.corr.matrix = (selected_de.as_ref() != Some(&selected)).then_some(selected);
    }
    let mut modules = config.corr.modules.clone();
    if let Some(params) = &mut modules {
        params.gmt_path = params.gmt_path.canonicalize().with_context(|| {
            format!(
                "failed to locate module pathway file {}",
                params.gmt_path.display()
            )
        })?;
    }
    if explicit_modules {
        config.corr.modules = modules.clone();
    }
    Ok(modules)
}

/// What `rnaa corr` runs on: settings after overrides, the pinned reference,
/// the QC snapshot and the matrix.
struct CorrCohort {
    currency: AnalysisCurrency,
    modules: Option<CorrModuleConfig>,
    matrix: PathBuf,
    /// The matrix is the selected DE producer's, so its cohort is proven.
    uses_de_matrix: bool,
}

impl CorrCohort {
    /// Pin the reference, select quantified QC-eligible runs and locate the
    /// matrix.
    fn select(
        paths: &ProjectPaths,
        db: &Database,
        config: ProjectConfig,
        modules: Option<CorrModuleConfig>,
    ) -> Result<(Self, Vec<rnaa_storage::RunRecord>)> {
        let settings = PendingSettings::begin_corr(db, &config)?;
        // Preparing a reference can download a genome, so check for runs first.
        let runs = super::inputs::quantified_runs(db)?;
        if runs.is_empty() {
            bail!("no quantified runs for corr; run `rnaa quant` first");
        }
        let (reference, reference_guard) = pin_reference(paths, db, &config)?;
        let (eligibility, runs) = quality::Snapshot::admit(
            db,
            &config,
            runs.iter().map(|run| run.run_accession.as_str()),
            |_, _, _| Ok(true),
        )?;
        if runs.is_empty() {
            bail!("no quantified runs are currently eligible; reevaluate QC before correlation");
        }
        let current_de_matrix = paths.de_project_dir(db.project_id()).join("vst.h5");
        let matrix = config
            .corr
            .matrix
            .clone()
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
        let uses_de_matrix = config.corr.matrix.is_none();
        let cohort = Self {
            currency: AnalysisCurrency {
                config,
                settings,
                reference,
                reference_guard,
                eligibility,
            },
            modules,
            matrix,
            uses_de_matrix,
        };
        Ok((cohort, runs))
    }
}

struct CorrCommand {
    config: ProjectConfig,
    explicit_matrix: bool,
    explicit_modules: bool,
}

struct PreparedCorr {
    cohort: CorrCohort,
    contributing_runs: usize,
    begun: Begun,
    resources: ExecutionResources,
    threads: usize,
}

impl Stage for CorrCommand {
    type Ready = PreparedCorr;
    type Computed = Computed;
    type Output = ();

    fn prepare(self, owned: &OwnedStage<'_>) -> Result<Step<PreparedCorr, ()>> {
        let Self {
            mut config,
            explicit_matrix,
            explicit_modules,
        } = self;
        let OwnedStage {
            paths,
            db,
            fence,
            attempt,
        } = *owned;
        rnaa_storage::samplesheet::publication::recover_view(db, paths, Default::default(), fence)?;
        recover_interrupted_work(db)?;
        db.set_project_stage_state("corr", ProjectStageState::Pending, None)?;
        let modules = pin_paths(paths, db, &mut config, explicit_matrix, explicit_modules)?;
        announce_nuisance_model(&config.corr);
        let (cohort, mut runs) = CorrCohort::select(paths, db, config, modules)?;
        let config = &cohort.currency.config;
        let config_size = super::inputs::CorrelationConfigSize::capture(config, fence)?;
        let staging = tempfile::Builder::new()
            .prefix("rnaa-corr-metadata-")
            .tempdir_in(&paths.support_dir)?;
        let (mut metadata, resources) = super::corr_metadata::Inputs {
            paths,
            db,
            currency: &cohort.currency,
            runs: &runs,
            matrix: &cohort.matrix,
            producer: cohort.uses_de_matrix,
            staging: staging.path(),
            attempt,
            fence,
        }
        .prepare(config_size)?;
        if let Some(selected) = metadata.runs.take() {
            runs = selected;
        }
        let preparation = super::corr_preparation::Inputs {
            owned,
            currency: &cohort.currency,
            runs: &runs,
            matrix: &metadata.matrix,
            sheet: &metadata.sheet,
            source: &metadata.source,
            config_size,
            modules: cohort.modules.as_ref(),
        };
        // The job lease excludes other correlation publishers and the
        // generation pin excludes restore. History cannot appear during this attempt.
        let has_history = db.has_generation_history(OutputGroup::Corr, "corr", db.project_id())?;
        let admit_cache = has_history
            && match preparation.try_reuse(None) {
                Ok(true) => return Ok(Step::Complete(())),
                Ok(false) => false,
                Err(error) => {
                    fence.check_now()?;
                    tracing::debug!(error=%error, "bounded correlation cache proof requires admitted validation");
                    true
                }
            };
        let resources = match resources {
            Some(resources) => resources,
            None => crate::context::ProjectCtx::new(paths, db, config)
                .open_resources("corr", attempt, None)?,
        };
        let threads = resolve_scheduler_budget(config)
            .corr_threads
            .min(usize::try_from(resources.limits().cpu_threads).unwrap_or(usize::MAX));
        if admit_cache && preparation.try_reuse(Some(&resources))? {
            return Ok(Step::Complete(()));
        }
        let prepared = preparation.prepare(&resources)?;
        if has_history
            && preparation.reconcile(&prepared.db, &prepared.request, prepared.bounds, None)?
        {
            return Ok(Step::Complete(()));
        }
        fence.check_now()?;
        db.set_job_request(&prepared.request.request.digest()?)?;
        let begun = begin_generation(owned, config, prepared, &metadata, &resources)?;
        Ok(Step::Ready(PreparedCorr {
            cohort,
            contributing_runs: runs.len(),
            begun,
            resources,
            threads,
        }))
    }

    fn execute(owned: &OwnedStage<'_>, ready: &mut PreparedCorr) -> Result<Step<Computed, ()>> {
        let OwnedStage { db, fence, .. } = *owned;
        let PreparedCorr {
            cohort,
            begun,
            resources,
            threads,
            ..
        } = &*ready;
        let config = &cohort.currency.config;
        let paths = &begun.paths;
        let ctx =
            crate::context::ProjectCtx::new(paths, db, config).with_execution(resources, fence);
        let claim = begun.claim.as_ref();
        let source = claim
            .map(|claim| super::shared_corr::find(ctx, claim, &begun.contract))
            .transpose()?
            .flatten();
        db.set_project_stage_state("corr", ProjectStageState::Running, None)?;
        db.append_event(
            "corr",
            None,
            super::CORR_EVENTS[0],
            serde_json::json!({
                "matrix": cohort.matrix.display().to_string(),
                "model": config.corr.model,
                "method": config.corr.method,
                "output": config.corr.output,
                "geneset": config.corr.geneset,
                "gene_annotation": cohort.currency.reference
                    .gene_annotation_path
                    .as_ref()
                    .map(|path| path.display().to_string()),
                "module_gmt": cohort.modules.as_ref().map(|module| module.gmt_path.display().to_string()),
                "module_top": cohort.modules.as_ref().map(|module| module.top_genes),
                "module_min_size": cohort.modules.as_ref().map(|module| module.min_module_size),
                "fgsea_permutations": cohort.modules.as_ref().map(|module| module.permutations),
                "fgsea_simple": cohort.modules.as_ref().map(|module| module.simple_permutations),
            }),
        )?;
        let computation = (|| {
            if let Some(source) = source {
                let (source, admission) = super::shared_corr::admit(
                    ctx,
                    source,
                    &begun.request,
                    &begun.contract,
                    begun.verification_memory_bytes,
                )?;
                let request = begun.verify_execution(&cohort.currency, fence)?;
                let (tables, manifest) = super::shared_corr::materialize(
                    ctx,
                    &source,
                    &admission,
                    super::reuse::CopyRequest {
                        request: &request,
                        digest: begun.request.digest(),
                    },
                    &begun.contract,
                    &begun.generation.head().payload_path,
                )?;
                drop(request);
                drop(admission);
                let source = source.suspend(fence)?;
                return Ok(Computed {
                    tables,
                    manifest,
                    source: Some(source),
                    retained_memory_bytes: super::inputs::admission_process_overhead(),
                });
            }
            verify_fresh_execution(ready, fence)?;
            super::corr_execution::Inputs {
                ctx,
                matrix: &cohort.matrix,
                metadata: &begun.metadata,
                request: &begun.request,
                modules: cohort.modules.as_ref(),
                annotation: cohort.currency.reference.gene_annotation_path.as_deref(),
                generation: &begun.generation,
                threads: *threads,
            }
            .run()
            .map(|(tables, manifest)| Computed {
                tables,
                manifest,
                source: None,
                retained_memory_bytes: GenerationMetadataPlan::retained_process_memory(0),
            })
        })();
        super::computation_result(db, "corr", computation).map(Step::Ready)
    }

    fn publish(owned: &OwnedStage<'_>, ready: PreparedCorr, computed: Computed) -> Result<()> {
        let OwnedStage { db, fence, .. } = *owned;
        let PreparedCorr {
            cohort,
            contributing_runs,
            begun,
            resources,
            ..
        } = ready;
        let Begun {
            mut generation,
            paths,
            request: frozen_request,
            contract,
            claim,
            ..
        } = begun;
        let Computed {
            tables:
                ProducedTables {
                    mut outputs,
                    witnesses: producer_files,
                },
            source,
            retained_memory_bytes,
            manifest,
        } = computed;
        let paths = &paths;
        let store = claim.as_ref().map(SharedResultClaim::store);
        let selected = selected_matrix(paths, &producer_files)?;
        let view_paths = contract
            .data_outputs(&paths.corr_dir, db.project_id())
            .map(|(_, path)| path)
            .chain(selected.iter().cloned())
            .collect::<Vec<_>>();
        let publication = super::publication::admit(
            crate::context::ProjectCtx::new(paths, db, &cohort.currency.config)
                .with_execution(&resources, fence),
            &mut generation,
            &frozen_request,
            cohort.currency.eligibility.cohort(),
            super::publication::Shared {
                root: store.map(|store| store.root()),
                view_paths,
                producer_files: &producer_files,
                manifest: Some(&manifest),
                source,
                retained_memory_bytes,
            },
        )?;
        let db = &publication.db;
        let analysis_request = frozen_request.load_and_remove(fence)?;
        let mut witnesses = publication.producer_witnesses(producer_files, fence)?;
        let descriptor = paths
            .corr_project_dir(db.project_id())
            .join(super::corr_contract::DESCRIPTOR);
        let manifest_path = paths.manifest_path("corr", db.project_id());
        analysis_request.write_manifest(
            manifest,
            &mut outputs,
            &mut witnesses,
            (ArtifactKind::Manifest.as_str(), &manifest_path),
            Some(publication.max_json_bytes),
            fence,
        )?;
        // Selection is sealed auxiliary science with its own registration.
        outputs.extend(selected.map(|path| (ArtifactKind::SelectedMatrix, path)));
        publication.commit(
            &mut generation,
            &analysis_request,
            super::publication::Outputs {
                artifacts: outputs,
                witnesses,
                descriptor,
                claim: claim.as_ref(),
                contributing_runs,
                contrasts: None,
            },
            &cohort.currency,
            fence,
        )?;
        Ok(())
    }
}

/// A started correlation generation with its frozen request and metadata.
struct Begun {
    generation: Generation,
    paths: ProjectPaths,
    metadata: PathBuf,
    request: rnaa_stages::analysis_request::FrozenCorrelationRequest,
    verification_db: Database,
    verification_memory_bytes: u64,
    contract: super::corr_contract::Contract,
    claim: Option<SharedResultClaim>,
}

impl Begun {
    /// The caller holds capacity for the frozen request and catalog verification.
    fn verify_execution(
        &self,
        currency: &AnalysisCurrency,
        fence: &Fence<'_>,
    ) -> Result<AnalysisRequest<CorrOptions>> {
        let request = self.request.load_checked(fence)?;
        currency.verify_current(&self.verification_db, &request, fence)?;
        Ok(request)
    }
}

fn begin_generation(
    owned: &OwnedStage<'_>,
    config: &ProjectConfig,
    mut prepared: super::corr_preparation::Prepared,
    staged: &super::corr_metadata::Prepared,
    resources: &ExecutionResources,
) -> Result<Begun> {
    let OwnedStage {
        paths, db, fence, ..
    } = *owned;
    let generation = Generation::begin(db, OutputGroup::Corr)?;
    let mut paths = generation.paths(paths)?;
    fs::create_dir_all(&paths.corr_dir)?;
    paths.metadata_dir = generation.head().payload_path.join("metadata");
    fs::create_dir_all(&paths.metadata_dir)?;
    let metadata = paths.metadata_dir.join(
        staged
            .sheet
            .file_name()
            .context("metadata sheet has no file name")?,
    );
    prepared
        .request
        .copy_input_checked("METADATA", &metadata, fence)?;
    crate::analysis::inputs::freeze_metadata_source_checked(
        &mut prepared.request,
        &staged.source,
        &generation.head().payload_path,
        fence,
    )?;
    let verification_db = prepared.db.clone();
    let verification_memory_bytes = prepared.verification_memory_bytes;
    let request = prepared.freeze(
        &paths.metadata_dir.join(".rnaa_corr_request_work.json"),
        fence,
    )?;
    let contract = super::corr_contract::Contract::new(
        config,
        request
            .inputs()
            .iter()
            .any(|input| input.kind == "ANNOTATION"),
    );
    let claim = super::reuse::claim(
        crate::context::ProjectCtx::new(&paths, db, config).with_execution(resources, fence),
        OutputGroup::Corr,
        request.result_key(),
    )?;
    Ok(Begun {
        generation,
        paths,
        metadata,
        request,
        verification_db,
        verification_memory_bytes,
        contract,
        claim,
    })
}

/// Verified producer output and the suspended foreign source, when reused.
struct Computed {
    tables: ProducedTables,
    manifest: StageManifest,
    source: Option<rnaa_storage::shared_store::SuspendedSharedResult>,
    retained_memory_bytes: u64,
}

/// Verify the request after shared-result discovery, then release the decoded
/// envelope and its claim before selection or adjustment can wait for capacity.
fn verify_fresh_execution(ready: &PreparedCorr, fence: &Fence<'_>) -> Result<()> {
    let begun = &ready.begun;
    let _work = ready.resources.reserve(
        "execution-check",
        ResourceRequest::compute(
            1,
            begun
                .request
                .decoded_memory_bytes()
                .checked_add(begun.verification_memory_bytes)
                .and_then(|memory| memory.checked_add(super::inputs::admission_process_overhead()))
                .context("correlation execution verification memory overflow")?,
        ),
        fence,
    )?;
    begun.verify_execution(&ready.cohort.currency, fence)?;
    Ok(())
}

/// The selected matrix, when the run wrote one; it must have a producer receipt.
fn selected_matrix(
    paths: &ProjectPaths,
    producer_files: &[rnaa_storage::ManifestArtifact],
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
