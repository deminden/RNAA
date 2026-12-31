//! The samples, model and matrix that a test of differential expression is made of.
use super::*;

/// The validated cohort, reference and model one DE or normalisation stage
/// runs on, with the private directory holding its filtered sample sheet.
pub(super) struct Cohort {
    pub(super) currency: AnalysisCurrency,
    pub(super) stage: &'static str,
    pub(super) contrasts: Vec<ContrastSpec>,
    pub(super) data: Vec<DataOutput>,
    pub(super) lrt: bool,
    /// Transcripts are tested too.
    pub(super) isoforms: bool,
    pub(super) undrawn: super::super::isoforms::Undrawn,
    pub(super) runs: Vec<rnaa_storage::RunRecord>,
    pub(super) work: tempfile::TempDir,
    pub(super) samplesheet: rnaa_stages::corr::MetadataInputPlan,
    pub(super) metadata_source: rnaa_storage::ManifestArtifact,
}

impl Cohort {
    /// Validate the command against the sample sheet, record source settings and
    /// select the quantified, QC-eligible runs.
    pub(super) fn select(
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
            super::super::isoforms::possible(paths, &config, &runs, lrt, fence)?
        } else {
            None
        };
        let isoforms = undrawn.is_some();
        if undrawn.as_ref().is_some_and(|undrawn| !undrawn.is_empty()) {
            // Before the work of an hour, and not only when the request is made.
            let runs = runs.iter().map(|run| run.run_accession.clone()).collect();
            crate::design::check_fit(paths, &config, &contrasts, Some(&runs))?;
        }
        let data = super::super::shared_de::data_outputs(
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

    pub(super) fn request(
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
pub(super) fn validate_model(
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
