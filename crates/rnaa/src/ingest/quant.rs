//! Quantification execution, immutable publication and cache reconciliation.
mod publication;
mod shared;
use crate::context::ProjectCtx;
use crate::ingest::inputs::{RegisteredFastqs, load_quant_fastqs};
use crate::ingest::retention::run_fastq_retention;
use crate::run_state::is_quant_done_state;
use crate::{quality, reference};
use anyhow::Context;
use anyhow::{Result, bail};
use rnaa_ingest::quant::{
    CountInputEvidence, InputPolicy, ProducedQuant, QuantDestination, QuantIndexGroup, RunReads,
    SamplingThreads,
};
use rnaa_storage::config::ProjectConfig;
use rnaa_storage::error::Condition;
use rnaa_storage::generations::{Generation, OutputGroup};
use rnaa_storage::jobs::{
    JobLease, JobOutcome, JobStage,
    lifecycle::{self, OwnedStage, Stage, Step},
};
use rnaa_storage::model::{ArtifactKind, ArtifactRecord, QuantArtifacts, RunRecord, VerifiedFile};
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::references::{ReferenceScope, ReferenceSelection};
use rnaa_storage::resources::ResourceReservation;
use rnaa_storage::shared_store::BlobPublication;
use rnaa_storage::{AnalysisInvalidation, Database, Fence, ManifestArtifact, RunState};
use std::fs;
use std::path::{Path, PathBuf};

pub(crate) fn process_quant_run(
    mut lease: JobLease,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    reference: &rnaa_storage::ReferenceBundle,
    index_group: &QuantIndexGroup,
    run: RunRecord,
) -> Result<bool> {
    let run_accession = run.run_accession.clone();
    let result = lifecycle::run_leased(
        paths,
        &lease,
        QuantCommand {
            config,
            reference,
            index_group,
            run,
        },
    );
    let Ok(true) = result else {
        return lease.finish_result(result, |_| JobOutcome::Failed);
    };
    let db = lease.finish_and_release(JobOutcome::Succeeded, None)?;
    run_fastq_retention(&db, paths, config, &run_accession)
        .context("quantification committed, but FASTQ retention failed")?;
    Ok(true)
}

struct QuantCommand<'a> {
    config: &'a ProjectConfig,
    reference: &'a rnaa_storage::ReferenceBundle,
    index_group: &'a QuantIndexGroup,
    run: RunRecord,
}

struct QuantWork<'a> {
    command: QuantCommand<'a>,
    paths: ProjectPaths,
    reference_guard: ReferenceSelection,
    fastqs: RegisteredFastqs,
}

impl QuantWork<'_> {
    fn job<'a>(&'a self, db: &'a Database) -> QuantJob<'a> {
        QuantJob {
            db,
            paths: &self.paths,
            config: self.command.config,
            reference: self.command.reference,
            reference_guard: &self.reference_guard,
            index_group: self.command.index_group,
            run: &self.command.run,
        }
    }
}

struct ComputedQuant {
    generation: Generation,
    quantified: Quantified,
    claim: Option<rnaa_storage::shared_store::SharedResultClaim>,
}

impl<'a> Stage for QuantCommand<'a> {
    type Ready = QuantWork<'a>;
    type Computed = ComputedQuant;
    type Output = bool;

    fn prepare(self, owned: &OwnedStage<'_>) -> Result<Step<Self::Ready, bool>> {
        let OwnedStage {
            db, paths, fence, ..
        } = *owned;
        let config = self.config;
        let reference = self.reference;
        let index_group = self.index_group;
        let run = &self.run;
        let eligibility = quality::refresh(db, config, &run.run_accession, fence)?;
        if !eligibility.current.descriptor.eligible() {
            bail!(
                "run {} is ineligible: {}",
                run.run_accession,
                eligibility
                    .current
                    .descriptor
                    .reason
                    .as_deref()
                    .unwrap_or("QC evidence unavailable")
            );
        }
        let reference_guard = reference::pin(db, reference, config, ReferenceScope::Index)?;
        if !rnaa_ingest::quant::source_binding_current(db, run, config)? {
            bail!(
                "download source selection is unverified; recover the selected FASTQ source before quantification"
            );
        }
        if let Some(candidate) =
            super::reuse::count_candidate(db, paths, config, &reference_guard, run, fence)?
        {
            super::reuse::select_counts(db, config, run, candidate, fence)?;
            shared::register_current(db, config, &run.run_accession)?;
            return Ok(Step::Complete(true));
        }
        let current_paths = paths.for_quant_run(db, &run.run_accession)?;
        let job = QuantJob {
            db,
            paths: &current_paths,
            config,
            reference,
            reference_guard: &reference_guard,
            index_group,
            run,
        };
        if job.reuse_current(fence)? {
            return Ok(Step::Complete(true));
        }
        let Some(fastqs) = job.start()? else {
            return Ok(Step::Complete(false));
        };
        Ok(Step::Ready(QuantWork {
            command: self,
            paths: current_paths,
            reference_guard,
            fastqs,
        }))
    }

    fn execute(
        owned: &OwnedStage<'_>,
        ready: &mut QuantWork<'a>,
    ) -> Result<Step<ComputedQuant, bool>> {
        let job = ready.job(owned.db);
        InputPolicy::Quantify.verify_current(job.db, job.run, job.config, owned.fence)?;
        let generation = Generation::begin(owned.db, OutputGroup::Quant)?;
        let output_paths = generation.paths(job.paths)?;
        let mut claim = None;
        match job.quantify(
            &output_paths,
            &generation,
            &ready.fastqs,
            owned.attempt,
            &mut claim,
            owned.fence,
        ) {
            Ok(quantified) => Ok(Step::Ready(ComputedQuant {
                quantified,
                claim,
                generation,
            })),
            Err(error) => {
                job.fail(error)?;
                Ok(Step::Complete(false))
            }
        }
    }

    fn publish(
        owned: &OwnedStage<'_>,
        ready: QuantWork<'a>,
        computed: ComputedQuant,
    ) -> Result<bool> {
        let ComputedQuant {
            generation,
            quantified,
            claim,
        } = computed;
        ready
            .job(owned.db)
            .publish(generation, quantified, claim.as_ref(), owned.fence)?;
        Ok(true)
    }
}

/// One run's quantification: the project, the pinned reference and index.
struct QuantJob<'a> {
    db: &'a Database,
    paths: &'a ProjectPaths,
    config: &'a ProjectConfig,
    reference: &'a rnaa_storage::model::ReferenceBundle,
    reference_guard: &'a ReferenceSelection,
    index_group: &'a QuantIndexGroup,
    run: &'a RunRecord,
}

/// Quantified artifacts before publication, with their read source, the
/// shared result they were copied from (if any) and the admitted resources.
struct Quantified {
    produced: ProducedQuant,
    request: rnaa_storage::fingerprint::StageRequest<serde_json::Value>,
    source: super::source::Source,
    shared: Option<shared::CopySource>,
    admission: rnaa_storage::resources::ExecutionResources,
}

impl QuantJob<'_> {
    /// Re-register a verified existing generation for the current request.
    fn reuse_current(&self, fence: &Fence<'_>) -> Result<bool> {
        let Self {
            db,
            paths,
            config,
            reference_guard,
            run,
            ..
        } = *self;
        let Some(reconciled) = reconcile_current_quant_artifacts(
            ProjectCtx::new(paths, db, config),
            run,
            reference_guard,
            None,
            SamplingThreads::Requested,
            fence,
        )?
        else {
            return Ok(false);
        };
        if !quant_preprocessing_valid(db, &run.run_accession, config.quant.preprocess, fence)? {
            return Ok(false);
        }
        finalize_existing_quant(db, config, run, reconciled, reference_guard, Some(fence))?;
        Ok(true)
    }

    /// Mark the run running and load its verified reads; `None` (after
    /// recording the failure) when there are none.
    fn start(&self) -> Result<Option<RegisteredFastqs>> {
        let Self {
            db, config, run, ..
        } = *self;
        db.set_run_state(&run.run_accession, RunState::QuantRunning, None)?;
        db.append_event(
            "quant",
            Some(&run.run_accession),
            "quantification started",
            serde_json::json!({
                "engine": "kallistors",
                "threads": config.quant.threads,
                "workers": config.quant.workers,
                "preprocess": config.quant.preprocess,
                "preprocess_strict": config.quant.preprocess_strict
            }),
        )?;
        let fastqs = load_quant_fastqs(db, &run.run_accession, config.quant.preprocess)?;
        if fastqs.mapping_reads().is_empty() {
            self.fail(Condition::InvalidInput.with_message(format!(
                "no FASTQ artifacts found for {}",
                run.run_accession
            )))?;
            return Ok(None);
        }
        Ok(Some(fastqs))
    }

    fn trimmed_inputs(
        &self,
        registered: &[VerifiedFile],
        fence: &Fence<'_>,
    ) -> Result<(Vec<ManifestArtifact>, Vec<ManifestArtifact>)> {
        if !self.config.quant.preprocess {
            return Ok((Vec::new(), Vec::new()));
        }
        let run = &self.run.run_accession;
        let selected = self.db.selected_generation(OutputGroup::Preprocess, run)?;
        let outputs = selected
            .as_ref()
            .map(|selection| {
                selection
                    .verified_output_artifacts(self.db, fence)?
                    .ok_or_else(|| {
                        Condition::InputChanged.with_message(format_args!(
                            "preprocessing generation failed verification for {run}"
                        ))
                    })
            })
            .transpose()?;
        let reads = registered
            .iter()
            .map(|file| {
                fence.poll()?;
                let kind = file.artifact_kind.as_str();
                if let Some(output) = outputs.as_ref().and_then(|outputs| {
                    outputs
                        .iter()
                        .find(|output| output.kind == kind && Path::new(&output.path) == file.path)
                }) && file.path.is_file()
                {
                    return Ok(output.clone());
                }
                ManifestArtifact::snapshot_checked(kind, &file.path, fence)
            })
            .collect::<Result<_>>()?;
        let originals = selected
            .filter(|_| !registered.is_empty())
            .map_or_else(Vec::new, |selection| selection.into_original_inputs());
        Ok((reads, originals))
    }

    fn fail(&self, error: anyhow::Error) -> Result<()> {
        lifecycle::fail_run(self.db, &self.run.run_accession, JobStage::Quant, &error)
    }

    /// Quantify into the owned destination, or copy a matching shared result. The
    /// shared-store claim, when taken, is left in `claim` for publication.
    fn quantify(
        &self,
        output_paths: &ProjectPaths,
        generation: &Generation,
        fastqs: &RegisteredFastqs,
        attempt_id: &str,
        claim: &mut Option<rnaa_storage::shared_store::SharedResultClaim>,
        fence: &Fence<'_>,
    ) -> Result<Quantified> {
        let Self {
            db,
            paths,
            config,
            reference,
            index_group,
            run,
            ..
        } = *self;
        let source = super::source::Source::capture(db, run, config, Some(fastqs.raw()))?
            .ok_or_else(|| {
                Condition::InvalidInput.with_message(format_args!(
                    "current original reads are unverified or incomplete for declared {} layout",
                    run.library_layout
                ))
            })?;
        let mut inputs = source.registered_witnesses(fastqs.raw(), fence)?;
        let (trimmed, preprocessing_inputs) = self.trimmed_inputs(fastqs.trimmed(), fence)?;
        inputs.extend(trimmed);
        if index_group.index_input() != &self.reference_guard.index {
            anyhow::bail!("quant worker group differs from the selected reference index");
        }
        let request = rnaa_ingest::quant::quant_request_value(
            run,
            &index_group.index_input().checksum,
            config,
            &inputs,
        )?;
        let key = rnaa_storage::shared_store::SharedResultKey::from_request(&request)?;
        db.set_job_request(key.digest())?;
        db.check_job()?;
        let admission = ProjectCtx::new(paths, db, config).open_resources(
            "quant",
            attempt_id,
            Some(&run.run_accession),
        )?;
        let shared_store = shared::store(db, config)?;
        if let Some(store) = &shared_store {
            *claim = Some(store.claim_result_key(
                OutputGroup::Quant,
                &key,
                db,
                admission.timeout(),
                fence,
                Some(&|| index_group.release_idle().map(|_| ())),
            )?);
        }
        let shared = if let (Some(claim), Some(store)) = (claim.as_ref(), &shared_store) {
            shared::materialize(
                ProjectCtx::new(output_paths, db, config).with_execution(&admission, fence),
                shared::Lookup {
                    claim,
                    shared: store,
                    request: &request,
                    digest: key.digest(),
                    inputs: &inputs,
                    reference_binding: self.reference_guard,
                },
                run,
                reference,
                index_group,
            )?
        } else {
            None
        };
        let (produced, shared) = if let Some((produced, proof)) = shared {
            generation
                .protect_payload_files([produced.artifacts.run_info_json.as_path()], fence)?;
            (produced, Some(proof))
        } else {
            let produced = index_group.quantify(
                RunReads {
                    run,
                    fastqs: fastqs.mapping_reads(),
                },
                reference,
                QuantDestination {
                    paths: output_paths,
                    generation,
                    request: &request,
                    reference_binding: Some(self.reference_guard),
                    inputs,
                    preprocessing_inputs,
                },
                config,
                &admission,
                fence,
            )?;
            (produced, None)
        };
        Ok(Quantified {
            produced,
            request,
            source,
            shared,
            admission,
        })
    }

    /// Admit, seal and commit the quantified generation.
    fn publish(
        &self,
        mut generation: Generation,
        quantified: Quantified,
        claim: Option<&rnaa_storage::shared_store::SharedResultClaim>,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let Self {
            config,
            reference_guard,
            index_group,
            run,
            ..
        } = *self;
        let Quantified {
            produced,
            request,
            source,
            shared,
            admission,
        } = quantified;
        let foreign = shared
            .map(|reuse| reuse.suspend_publication(fence))
            .transpose()?;
        let publication = publication::admit(
            ProjectCtx::new(self.paths, self.db, config).with_execution(&admission, fence),
            &mut generation,
            publication::Published {
                outputs: &produced.outputs,
                source: &source,
                index_group,
            },
            foreign,
        )?;
        // Drop the generation's publication work before releasing foreign proof.
        let mut generation = generation;
        let db = &publication.db;
        let lineage_inputs =
            publication::verify_producer(&generation, &produced, reference_guard, fence)?;
        let prepared = prepare_quant_success(db, config, produced, Some(&publication.work), fence)?;
        reference_guard.verify_current(db, config, ReferenceScope::Index, fence)?;
        let _source_guard = lifecycle::Publication::new(&mut generation, &request, &lineage_inputs)
            .commit(
                &prepared.records,
                fence,
                |head| {
                    let source_guard = source.verify(
                        db,
                        run,
                        config,
                        Some(publication.work.clone()),
                        super::source::Verification::Current(InputPolicy::Quantify),
                        fence,
                    )?;
                    if let Some(foreign) = &publication.foreign {
                        foreign.verify_current(fence)?;
                    }
                    if let Some(claim) = claim {
                        claim.prepare(db, head)?;
                    }
                    Ok(source_guard)
                },
                |db, source_guard| {
                    source_guard.verify_catalog(db, run, config, InputPolicy::Quantify)?;
                    reference_guard.verify_catalog(db, config, ReferenceScope::Index)?;
                    complete_quant_success(
                        db,
                        &run.run_accession,
                        &prepared,
                        config.quant.preprocess,
                        "quantification completed",
                    )
                },
            )?;
        finish_shared_publication(&prepared)?;
        if let Some(claim) = claim {
            claim.register(db, generation.head())?;
        }
        Ok(())
    }
}

/// Retain the exact source observation that authorized these reconciled counts.
pub(crate) struct ReconciledQuant {
    produced: ProducedQuant,
    source: super::source::Source,
    request_sha256: String,
}

pub(crate) enum CountInspection {
    AnalysisAdmission,
    CurrentExport,
}

/// Inspect completed count inputs under the caller's run exclusion.
pub(crate) fn count_validation_failure(
    ProjectCtx { paths, db, config }: ProjectCtx<'_>,
    (reference, selection): (&rnaa_storage::ReferenceBundle, &ReferenceSelection),
    run: &RunRecord,
    inspection: CountInspection,
    fence: &Fence<'_>,
) -> Result<Option<&'static str>> {
    let accession = &run.run_accession;
    let current = paths.for_quant_run(db, accession)?;
    let artifacts = QuantArtifacts::for_run(&current, accession);
    if artifacts
        .out_dir
        .join(QuantArtifacts::EXTERNAL_DECLARATION)
        .exists()
    {
        return Ok((!rnaa_ingest::quant::external_quant_matches(
            accession,
            &artifacts.out_dir,
            reference,
            fence,
        )?)
        .then_some("external abundance declaration, reference or payload changed"));
    }
    let records = match inspection {
        CountInspection::AnalysisAdmission => {
            let records = db.list_artifacts_for_run(Some(accession))?;
            if !QuantArtifacts::DATA_KINDS
                .into_iter()
                .zip(artifacts.data_paths())
                .all(|(kind, path)| {
                    records
                        .iter()
                        .any(|record| record.kind == kind && Path::new(&record.path) == path)
                })
            {
                return Ok(Some(
                    "quant outputs invalid for DE stage: count files are missing from the current run registrations",
                ));
            }
            Some(records)
        }
        CountInspection::CurrentExport => {
            if !quant_preprocessing_valid(db, accession, config.quant.preprocess, fence)? {
                return Ok(Some("preprocessing generation failed verification"));
            }
            None
        }
    };
    let valid = reconcile_current_quant_artifacts(
        ProjectCtx::new(&current, db, config),
        run,
        selection,
        records.as_deref(),
        SamplingThreads::Recorded,
        fence,
    )?
    .is_some();
    Ok((!valid).then_some("quant outputs invalid for DE stage: quantification failed integrity checks or no longer matches the current scientific inputs and settings"))
}

pub(crate) fn reconcile_current_quant_artifacts(
    ProjectCtx { paths, db, config }: ProjectCtx<'_>,
    run: &RunRecord,
    reference: &ReferenceSelection,
    current_records: Option<&[ArtifactRecord]>,
    sampling: SamplingThreads,
    fence: &Fence<'_>,
) -> Result<Option<ReconciledQuant>> {
    let Some(selected) = db.selected_generation(OutputGroup::Quant, &run.run_accession)? else {
        return Ok(None);
    };
    let Some(outputs) = selected.verified_output_artifacts(db, fence)? else {
        return Ok(None);
    };
    let file_witness = |path: &Path| outputs.iter().find(|file| Path::new(&file.path) == path);
    let Some(result) = rnaa_ingest::quant::read_quant_result(
        run,
        paths,
        &selected.head().request_sha256,
        file_witness,
        fence,
    )?
    else {
        return Ok(None);
    };
    let run_id = &run.run_accession;
    let preprocess = config.quant.preprocess;
    let registered = match current_records {
        Some(records) => RegisteredFastqs::from_records(db, run_id, preprocess, records)?,
        None => load_quant_fastqs(db, run_id, preprocess)?,
    };
    let Some(source) = super::source::Source::capture(db, run, config, Some(registered.raw()))?
    else {
        return Ok(None);
    };
    let (binding, retained) = selected.quant_input_evidence(db)?;
    let bound = binding.map(|binding| binding.inputs.as_slice());
    let inputs = bound.unwrap_or_else(|| result.input_artifacts());
    if !super::reuse::current_count_sources_match(db, config, run, inputs, &source)? {
        return Ok(None);
    }
    let evidence = CountInputEvidence {
        binding: bound,
        registered: &registered.all,
        retained: &retained,
    };
    let Some((produced, request_sha256)) = result.reconcile(
        run,
        &reference.index.checksum,
        config,
        evidence,
        sampling,
        fence,
    )?
    else {
        return Ok(None);
    };
    if !reference.index.matches_file_checked(fence)? {
        return Ok(None);
    }
    Ok(Some(ReconciledQuant {
        produced,
        source,
        request_sha256,
    }))
}

fn quant_preprocessing_valid(
    db: &Database,
    run: &str,
    preprocess: bool,
    fence: &Fence<'_>,
) -> Result<bool> {
    if preprocess && let Some(head) = db.generation_head(OutputGroup::Preprocess, run)? {
        return db.verify_generation_head_checked(&head, fence);
    }
    Ok(true)
}

mod reconcile;
pub(super) use reconcile::{ReconcileRuns, reconcile_quant};

struct PreparedQuant {
    artifacts: QuantArtifacts,
    records: [ArtifactRecord; 3],
    shared_blob: Option<BlobPublication>,
    view_method: Option<rnaa_storage::shared_store::ViewMethod>,
}

fn prepare_quant_success(
    db: &Database,
    config: &ProjectConfig,
    produced: ProducedQuant,
    view_admission: Option<&ResourceReservation>,
    fence: &Fence<'_>,
) -> Result<PreparedQuant> {
    let ProducedQuant {
        artifacts, outputs, ..
    } = produced;
    if view_admission.is_none() {
        for file in &outputs {
            publication::verify_output(file, fence)?;
        }
    }
    let [abundance, run_info, manifest] = outputs;
    let shared_blob = shared::store(db, config)?
        .map(|store| store.prepare(db, &abundance, fence))
        .transpose()?;
    let record = |kind, witness| {
        ArtifactRecord::local(
            db.project_id(),
            Some(&artifacts.run_accession),
            kind,
            witness,
        )
    };
    let mut abundance = record(ArtifactKind::QuantAbundanceH5, abundance);
    let view_method = shared_blob
        .as_ref()
        .map(|blob| blob.publish_record(&mut abundance, view_admission, fence))
        .transpose()?
        .flatten();
    Ok(PreparedQuant {
        records: [
            abundance,
            record(ArtifactKind::QuantRunInfo, run_info),
            record(ArtifactKind::Manifest, manifest),
        ],
        artifacts,
        shared_blob,
        view_method,
    })
}

fn finish_shared_publication(prepared: &PreparedQuant) -> Result<()> {
    if let Some(blob) = &prepared.shared_blob {
        blob.finish()?;
    }
    Ok(())
}

fn complete_quant_success(
    db: &Database,
    run_accession: &str,
    prepared: &PreparedQuant,
    preprocessed: bool,
    event_message: &str,
) -> Result<()> {
    db.set_run_state(run_accession, RunState::QuantDone, None)?;
    db.invalidate_analysis(AnalysisInvalidation::All, "quantified cohort changed")?;
    db.append_event(
        "quant",
        Some(run_accession),
        event_message,
        serde_json::json!({
            "out_dir": prepared.artifacts.out_dir.display().to_string(),
            "abundance_h5": prepared.artifacts.abundance_h5.display().to_string(),
            "run_info_json": prepared.artifacts.run_info_json.display().to_string(),
            "shared_blob_id": prepared.records[0].blob_id,
            "shared_blob_path": prepared.records[0].shared_path,
            "preprocessed": preprocessed,
            "shared_view_method": prepared.view_method,
        }),
    )
}

/// An explicit worker also records the request and completes its owned attempt.
fn finalize_existing_quant(
    db: &Database,
    config: &ProjectConfig,
    run: &RunRecord,
    reconciled: ReconciledQuant,
    reference_guard: &ReferenceSelection,
    worker_fence: Option<&Fence<'_>>,
) -> Result<()> {
    let ReconciledQuant {
        produced,
        source,
        request_sha256,
    } = reconciled;
    let run_accession = &run.run_accession;
    let recovery_fence = db.job_fence();
    let fence = worker_fence.unwrap_or(&recovery_fence);
    let (preprocessed, message) = if worker_fence.is_some() {
        db.set_job_request(&request_sha256)?;
        (
            config.quant.preprocess,
            "quantification reused from existing outputs",
        )
    } else {
        (false, "quantification reconciled from existing outputs")
    };
    let prepared = prepare_quant_success(db, config, produced, None, fence)?;
    reference_guard.verify_current(db, config, ReferenceScope::Index, fence)?;
    let source_guard = source.verify_current(db, run, config, InputPolicy::Quantify, fence)?;
    db.atomic(|db| {
        source_guard.verify_catalog(db, run, config, InputPolicy::Quantify)?;
        reference_guard.verify_catalog(db, config, ReferenceScope::Index)?;
        db.record_artifacts(&prepared.records)?;
        complete_quant_success(db, run_accession, &prepared, preprocessed, message)?;
        if worker_fence.is_some() {
            db.complete_owned_job(JobOutcome::Succeeded, None)?;
        }
        Ok(())
    })?;
    finish_shared_publication(&prepared)?;
    shared::register_current(db, config, run_accession)
}
