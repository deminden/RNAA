//! The samples of a correlation, and the generation that it begins.
use super::*;

/// What `rnaa corr` runs on: settings after overrides, the pinned reference,
/// the QC snapshot and the matrix.
pub(super) struct CorrCohort {
    pub(super) currency: AnalysisCurrency,
    pub(super) modules: Option<CorrModuleConfig>,
    pub(super) matrix: PathBuf,
    /// The matrix is the selected DE producer's, so its cohort is proven.
    pub(super) uses_de_matrix: bool,
}

impl CorrCohort {
    /// Pin the reference, select quantified QC-eligible runs and locate the
    /// matrix.
    pub(super) fn select(
        paths: &ProjectPaths,
        db: &Database,
        config: ProjectConfig,
        modules: Option<CorrModuleConfig>,
    ) -> Result<(Self, Vec<rnaa_storage::RunRecord>)> {
        let settings = PendingSettings::begin_corr(db, &config)?;
        // Preparing a reference can download a genome, so check for runs first.
        let runs = super::super::inputs::quantified_runs(db)?;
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

/// A started correlation generation with its frozen request and metadata.
pub(super) struct Begun {
    pub(super) generation: Generation,
    pub(super) paths: ProjectPaths,
    pub(super) metadata: PathBuf,
    pub(super) request: rnaa_stages::analysis_request::FrozenCorrelationRequest,
    pub(super) verification_db: Database,
    pub(super) verification_memory_bytes: u64,
    pub(super) contract: super::super::corr_contract::Contract,
    pub(super) claim: Option<SharedResultClaim>,
}

impl Begun {
    /// The caller holds capacity for the frozen request and catalog verification.
    pub(super) fn verify_execution(
        &self,
        currency: &AnalysisCurrency,
        fence: &Fence<'_>,
    ) -> Result<AnalysisRequest<CorrOptions>> {
        let request = self.request.load_checked(fence)?;
        currency.verify_current(&self.verification_db, &request, fence)?;
        Ok(request)
    }
}

pub(super) fn begin_generation(
    owned: &OwnedStage<'_>,
    config: &ProjectConfig,
    mut prepared: super::super::corr_preparation::Prepared,
    staged: &super::super::corr_metadata::Prepared,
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
    let contract = super::super::corr_contract::Contract::new(
        config,
        request
            .inputs()
            .iter()
            .any(|input| input.kind == "ANNOTATION"),
    );
    let claim = super::super::reuse::claim(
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

/// Verify the request after shared-result discovery, then release the decoded
/// envelope and its claim before selection or adjustment can wait for capacity.
pub(super) fn verify_fresh_execution(ready: &PreparedCorr, fence: &Fence<'_>) -> Result<()> {
    let begun = &ready.begun;
    let _work = ready.resources.reserve(
        "execution-check",
        ResourceRequest::compute(
            1,
            begun
                .request
                .decoded_memory_bytes()
                .checked_add(begun.verification_memory_bytes)
                .and_then(|memory| {
                    memory.checked_add(super::super::inputs::admission_process_overhead())
                })
                .context("correlation execution verification memory overflow")?,
        ),
        fence,
    )?;
    begun.verify_execution(&ready.cohort.currency, fence)?;
    Ok(())
}
