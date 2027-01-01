//! Plan missing count inputs or QC report reconstruction independently.
mod interrupted;
use super::inputs::{load_raw_fastq_artifacts, load_trimmed_fastq_artifacts};
use crate::quality;
use anyhow::Result;
pub(crate) use interrupted::InterruptedDependencies;
use rnaa_ingest::{
    download,
    extract::ExtractionSource,
    fastq::{validate_fastq_layout, validate_fastqs},
    preprocess::Handoff,
};
use rnaa_storage::{
    CleanupMode, Database, Fence, ManifestArtifact, ProjectConfig, ProjectPaths, RunRecord,
    RunState,
    eligibility::EligibilityState,
    error::{Condition, Failure, condition},
    generations::{GenerationHead, OutputGroup},
    references::ReferenceSelection,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Purpose {
    Counts,
    QcReport,
}
impl Purpose {
    fn as_str(self) -> &'static str {
        match self {
            Self::Counts => "counts",
            Self::QcReport => "qc_report",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Action {
    QuantifyRaw,
    PreprocessRaw,
    QuantifyTrimmed,
    RestoreTrash,
    ExtractArchive,
    RestoreArchive,
    DownloadSra,
    Download,
    Blocked,
}
impl Action {
    pub(super) fn restores_trash(self) -> bool {
        matches!(self, Self::RestoreTrash | Self::RestoreArchive)
    }

    pub(super) fn requires_download(self) -> bool {
        matches!(self, Self::Download | Self::DownloadSra)
    }

    pub(crate) fn as_str(self) -> &'static str {
        match self {
            Self::QuantifyRaw => "quantify_raw",
            Self::PreprocessRaw => "preprocess_raw",
            Self::QuantifyTrimmed => "quantify_trimmed",
            Self::RestoreTrash => "restore_trash",
            Self::ExtractArchive => "extract_archive",
            Self::RestoreArchive => "restore_archive",
            Self::DownloadSra => "download_sra",
            Self::Download => "download",
            Self::Blocked => "blocked",
        }
    }
    fn next(self) -> RunState {
        match self {
            Self::QuantifyRaw | Self::PreprocessRaw | Self::RestoreTrash => RunState::Verified,
            Self::QuantifyTrimmed => RunState::PreprocessDone,
            Self::ExtractArchive | Self::RestoreArchive => RunState::ExtractPending,
            Self::DownloadSra | Self::Download => RunState::Resolved,
            Self::Blocked => RunState::QuantFailed,
        }
    }
}
pub(crate) struct Plan {
    pub(crate) run: String,
    pub(crate) action: Action,
    target: String,
    source_request: String,
    previous: Option<GenerationHead>,
    reason: String,
    available_inputs: Vec<ManifestArtifact>,
    fingerprint: String,
    purpose: Purpose,
    /// The counts are valid and only lack the requested unique fragments or bootstraps.
    pub(super) for_extras: bool,
}
/// What there is of a run that lacks counts.
struct Found {
    qc_rejected: bool,
    source_current: bool,
    sra: bool,
    trimmed: bool,
    /// Reads that were trimmed during their extraction.
    handoff: bool,
    raw: bool,
}

impl Found {
    /// The shortest way to the counts, and why.
    fn action(
        &self,
        db: &Database,
        config: &ProjectConfig,
        run: &RunRecord,
        fence: &Fence<'_>,
    ) -> Result<(Action, &'static str)> {
        Ok(if self.qc_rejected {
            (
                Action::Blocked,
                "current QC policy rejects the verified preprocessing evidence",
            )
        } else if self.trimmed {
            (
                Action::QuantifyTrimmed,
                "compatible retained trimmed reads are available",
            )
        } else if self.handoff {
            (
                Action::PreprocessRaw,
                "reads trimmed during extraction wait for their registration",
            )
        } else if self.raw {
            (
                if config.quant.preprocess {
                    Action::PreprocessRaw
                } else {
                    Action::QuantifyRaw
                },
                "a complete verified original FASTQ group is available",
            )
        } else if self.source_current
            && db.can_restore_run_inputs(&run.run_accession, CleanupMode::Fastq)?
        {
            (
                Action::RestoreTrash,
                "restore a complete verified read group from project trash",
            )
        } else if self.sra && super::extraction::archive_available(db, run, config, fence)? {
            (
                Action::ExtractArchive,
                "decode the complete current archive before reprocessing reads",
            )
        } else if self.source_current
            && self.sra
            && db.can_restore_run_inputs(&run.run_accession, CleanupMode::Sra)?
        {
            (
                Action::RestoreArchive,
                "restore the current verified archive before extraction",
            )
        } else if download::sra_recovery_available(run, config.download.prefer) {
            (
                Action::DownloadSra,
                "restage the complete selected SRA source before extraction",
            )
        } else if download::fastq_recovery_available(run, config.download.prefer) {
            (
                Action::Download,
                "required reads are missing, incomplete or invalid; restage the complete selected FASTQ source",
            )
        } else {
            (
                Action::Blocked,
                "required reads are unavailable and no complete supported FASTQ source is selected; restore/register original reads or resolve a downloadable FASTQ source",
            )
        })
    }
}

impl Plan {
    pub(crate) fn capture(
        db: &Database,
        config: &ProjectConfig,
        reference: &ReferenceSelection,
        run: &RunRecord,
        purpose: Purpose,
    ) -> Result<Self> {
        let fence = db.job_fence();
        fence.poll()?;
        let target =
            rnaa_ingest::quant::quant_request(run, reference.into(), config, &[]).digest()?;
        let qc_rejected = config.quant.preprocess
            && db
                .eligibility(&run.run_accession)?
                .is_some_and(|value| value.descriptor.state == EligibilityState::Rejected);
        let source_current = rnaa_ingest::quant::source_binding_current(db, run, config)?;
        let sra = download::sra_selected(run, config.download.prefer);
        let extracted = if !qc_rejected && source_current && sra {
            ExtractionSource::capture(db, run, config)?
        } else {
            None
        };
        let read_source_current = !qc_rejected && source_current && (!sra || extracted.is_some());
        let trimmed = if read_source_current
            && purpose == Purpose::Counts
            && config.quant.preprocess
            && quality::allowed(db, config, &run.run_accession)?
        {
            trimmed_inputs(db, run, &fence)?
        } else {
            None
        };
        let raw = if read_source_current && trimmed.is_none() {
            raw_inputs(db, run, extracted.as_ref(), &fence)?
        } else {
            None
        };
        let handoff = match &extracted {
            Some(source)
                if purpose == Purpose::Counts && trimmed.is_none() && source.streamed() =>
            {
                let paths = ProjectPaths::new(&db.canonical_project_root()?);
                Handoff::find(&paths, config, source.head(), source.outputs())?.is_some()
            }
            _ => false,
        };
        drop(extracted);
        let found = Found {
            qc_rejected,
            source_current,
            sra,
            trimmed: trimmed.is_some(),
            handoff,
            raw: raw.is_some(),
        };
        let (action, reason) = found.action(db, config, run, &fence)?;
        let local = (action == Action::Blocked)
            .then(|| {
                let registered = super::inputs::load_raw_fastq_artifacts(db, &run.run_accession)?;
                Ok::<_, anyhow::Error>(super::source::local_problem(run, &registered, &fence))
            })
            .transpose()?
            .flatten();
        let available_inputs = trimmed.or(raw).unwrap_or_default();
        let source_request = download::source_request_digest(run, config.download.prefer)?;
        let previous = db.generation_head(OutputGroup::Quant, &run.run_accession)?;
        let fingerprint = rnaa_storage::fingerprint::StageRequest::new(
            "dependency_recovery", 4,
            serde_json::json!({"purpose":purpose.as_str(),"action":action.as_str(),"target_policy":target,"source_request":source_request,"previous":previous,"input_observations":available_inputs}),
        ).with_inputs(available_inputs.iter().map(rnaa_storage::fingerprint::InputIdentity::from).collect()).digest()?;
        Ok(Self {
            run: run.run_accession.clone(),
            action,
            target,
            source_request,
            previous,
            available_inputs,
            fingerprint,
            reason: local.unwrap_or_else(|| reason.into()),
            purpose,
            for_extras: false,
        })
    }

    pub(crate) fn publish(&self, db: &Database, run: &RunRecord) -> Result<()> {
        let reason = format!(
            "{} recovery {} [{}]: {}",
            self.purpose.as_str(),
            self.action.as_str(),
            &self.fingerprint[..12],
            self.reason
        );
        db.atomic(|db| {
            if db.generation_head(OutputGroup::Quant, &self.run)? != self.previous {
                anyhow::bail!("count generation changed while planning recovery; retry");
            }
            let next = if self.purpose == Purpose::QcReport && self.action == Action::Blocked {
                // Missing QC proof does not make the verified count payload fail.
                run.state
            } else {
                self.action.next()
            };
            if run.state != next || run.last_error.as_deref() != Some(&reason) {
                db.set_run_state(&self.run, next, Some(&reason))?;
                db.invalidate_analysis(rnaa_storage::AnalysisInvalidation::Existing, &reason)?;
                let message = match self.purpose {
                    Purpose::Counts => "planned count dependency recovery",
                    Purpose::QcReport => "planned QC report recovery",
                };
                db.append_event(
                    "recovery",
                    Some(&self.run),
                    message,
                    serde_json::json!({
                        "schema_version":2,
                        "error":reason,
                        // Reads that cannot be obtained stay unavailable.
                        "failure":(self.action == Action::Blocked)
                            .then(|| Failure::of(&Condition::InvalidInput.into())),
                        "purpose":self.purpose.as_str(),
                        "action":self.action.as_str(),
                        "reason":self.reason,
                        "target_policy_sha256":self.target,
                        "download_source_sha256":self.source_request,
                        "previous_quant_generation":self.previous,
                        "plan_sha256":self.fingerprint,
                        "available_inputs":self.available_inputs,
                    }),
                )?;
            }
            Ok(())
        })
    }
}

fn trimmed_inputs(
    db: &Database,
    run: &RunRecord,
    fence: &Fence<'_>,
) -> Result<Option<Vec<ManifestArtifact>>> {
    let Some(selection) = db.selected_generation(OutputGroup::Preprocess, &run.run_accession)?
    else {
        return Ok(None);
    };
    let Some(outputs) = super::reuse::verified_preprocessing(db, run, &selection, false, fence)?
    else {
        return Ok(None);
    };
    let files = load_trimmed_fastq_artifacts(db, &run.run_accession)?;
    Ok(available_sealed_reads(run, &files, outputs))
}

fn raw_inputs(
    db: &Database,
    run: &RunRecord,
    extracted: Option<&ExtractionSource>,
    fence: &Fence<'_>,
) -> Result<Option<Vec<ManifestArtifact>>> {
    let files = load_raw_fastq_artifacts(db, &run.run_accession)?;
    if let Some(source) = extracted {
        return Ok(available_sealed_reads(
            run,
            &files,
            source.outputs().to_vec(),
        ));
    }
    if let Some(download) = db.selected_generation(OutputGroup::Download, &run.run_accession)? {
        return Ok(download
            .verified_output_artifacts(db, fence)?
            .and_then(|outputs| {
                available_sealed_reads(
                    run,
                    &files,
                    outputs
                        .into_iter()
                        .filter(ManifestArtifact::is_raw_fastq)
                        .collect(),
                )
            }));
    }
    // A local registration has no producer's validation. A malformed file
    // must leave the planner free to choose another recovery source.
    match validate_fastqs(run.library_layout, &files, fence) {
        Ok(inputs) => Ok(Some(inputs)),
        Err(_) => {
            fence.check_now()?;
            Ok(None)
        }
    }
}

fn available_sealed_reads(
    run: &RunRecord,
    files: &[ManifestArtifact],
    mut sealed: Vec<ManifestArtifact>,
) -> Option<Vec<ManifestArtifact>> {
    sealed.sort_by(|a, b| a.path.cmp(&b.path));
    // The downstream worker opens the active registry group. Require that
    // group to name exactly the present reads of the verified producer.
    (files.len() == sealed.len()
        && files
            .iter()
            .zip(&sealed)
            .all(|(file, witness)| file.path() == witness.path() && file.kind == witness.kind)
        && validate_fastq_layout(run.library_layout, files).is_ok())
    .then_some(sealed)
}

/// Only recovery plans restage inputs for `quant`; unrelated newly resolved runs
/// stay under the explicit downloader/orchestrator workflow.
pub(crate) fn restage(
    plans: &[Plan],
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
) -> Result<std::collections::HashSet<String>> {
    let mut failed = std::collections::HashSet::new();
    for plan in plans {
        if plan.action == Action::Blocked {
            failed.insert(plan.run.clone());
            continue;
        }
        let (result, message) = if plan.action.restores_trash() {
            (
                restore_trash(db, config, plan),
                "input trash restoration failed",
            )
        } else if plan.action.requires_download() {
            (
                download::recover_inputs(db, paths, config, &plan.run),
                "input restaging failed",
            )
        } else {
            continue;
        };
        if let Err(error) = result {
            db.append_event(
                "recovery",
                Some(&plan.run),
                message,
                serde_json::json!({"error":format!("{error:#}"),"error_condition":condition(&error),"failure":Failure::of(&error)}),
            )?;
            failed.insert(plan.run.clone());
        }
    }
    Ok(failed)
}

pub(super) fn restore_trash(db: &Database, config: &ProjectConfig, plan: &Plan) -> Result<()> {
    let run = db
        .get_run_for_ingest(&plan.run)?
        .ok_or_else(|| anyhow::anyhow!("recovery run disappeared"))?;
    if !rnaa_ingest::quant::source_binding_current(db, &run, config)? {
        anyhow::bail!("source selection changed before trash recovery; reconcile again");
    }
    let mode = if plan.action == Action::RestoreArchive {
        CleanupMode::Sra
    } else {
        CleanupMode::Fastq
    };
    if !db.restore_run_inputs(&plan.run, mode)? {
        anyhow::bail!("no complete current read group remains restorable");
    }
    Ok(())
}
