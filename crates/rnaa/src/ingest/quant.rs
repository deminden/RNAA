//! Quantification execution, immutable publication and cache reconciliation.
mod finish;
pub(crate) use finish::*;
mod publication;
mod shared;
use crate::context::ProjectCtx;
use crate::ingest::inputs::{RegisteredFastqs, present_read_witness, registered_quant_inputs};
use crate::ingest::retention::run_fastq_retention;
use crate::quality;
use anyhow::Context;
use anyhow::{Result, bail};
use rnaa_ingest::quant::{
    CountInputEvidence, InputPolicy, ProducedQuant, QuantDestination, QuantIndexGroup,
    QuantRequest, SamplingThreads, quant_request,
};
use rnaa_storage::config::ProjectConfig;
use rnaa_storage::error::Condition;
use rnaa_storage::generations::{Generation, OutputGroup, SelectedGeneration};
use rnaa_storage::jobs::{
    JobLease, JobOutcome, JobStage,
    lifecycle::{self, OwnedStage, Stage, Step},
};
use rnaa_storage::model::{ArtifactKind, ArtifactRecord, QuantArtifacts, RunRecord};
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
    let result = lifecycle::run_leased(
        paths,
        &lease,
        QuantCommand {
            config,
            reference,
            index_group,
            run: &run,
        },
    );
    rnaa_ingest::quant::direct::forget(&paths.root, &run.run_accession);
    let Ok(true) = result else {
        return lease.finish_result(result, |_| JobOutcome::Failed);
    };
    let db = lease.finish_and_release(JobOutcome::Succeeded, None)?;
    run_fastq_retention(&db, paths, config, &run.run_accession)
        .context("quantification committed, but FASTQ retention failed")?;
    Ok(true)
}

struct QuantCommand<'a> {
    config: &'a ProjectConfig,
    reference: &'a rnaa_storage::ReferenceBundle,
    index_group: &'a QuantIndexGroup,
    run: &'a RunRecord,
}

struct QuantWork<'a> {
    command: QuantCommand<'a>,
    paths: ProjectPaths,
    reference_guard: ReferenceSelection,
    fastqs: RegisteredFastqs,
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
        let run = self.run;
        let accession = &run.run_accession;
        let eligibility = quality::refresh(db, config, accession, fence)?;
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
        let reference_guard = db.pin_reference(self.reference, config, ReferenceScope::Index)?;
        if !rnaa_ingest::quant::source_binding_current(db, run, config)? {
            bail!(
                "download source selection is unverified; recover the selected FASTQ source before quantification"
            );
        }
        if let Some(candidate) =
            super::reuse::count_candidate(db, paths, config, &reference_guard, run, fence)?
        {
            super::reuse::select_counts(db, config, run, candidate, fence)?;
            shared::register_current(db, config, accession)?;
            return Ok(Step::Complete(true));
        }
        let (current_paths, selected) = paths.with_count_selection(db, accession)?;
        if let Some(reconciled) = reconcile_current_quant_artifacts(
            ProjectCtx::new(&current_paths, db, config),
            selected.map(|head| (head, QuantArtifacts::for_run(&current_paths, accession))),
            run,
            &reference_guard,
            None,
            SamplingThreads::Requested,
            fence,
        )? && quant_preprocessing_valid(db, accession, config.quant.preprocess, fence)?
        {
            finalize_existing_quant(db, config, run, reconciled, &reference_guard, Some(fence))?;
            return Ok(Step::Complete(true));
        }
        db.set_run_state(accession, RunState::QuantRunning, None)?;
        db.append_event(
            "quant",
            Some(accession),
            "quantification started",
            serde_json::json!({
                "engine": "kallistors",
                "threads": config.quant.threads,
                "workers": config.quant.workers,
                "preprocess": config.quant.preprocess,
                "preprocess_strict": config.quant.preprocess_strict
            }),
        )?;
        let fastqs = RegisteredFastqs::load(db, accession, config.quant.preprocess)?;
        if fastqs.mapping_reads().is_empty()
            && !rnaa_ingest::quant::direct::waits(&paths.root, accession, None)
        {
            let error = Condition::InvalidInput
                .with_message(format_args!("no FASTQ artifacts found for {accession}"));
            lifecycle::fail_run(db, accession, JobStage::Quant, &error)?;
            return Ok(Step::Complete(false));
        }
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
        let OwnedStage { db, fence, .. } = *owned;
        let QuantCommand { run, config, .. } = ready.command;
        InputPolicy::Quantify.verify_current(db, run, config, fence)?;
        let generation = Generation::begin(db, OutputGroup::Quant)?;
        let output_paths = generation.paths(&ready.paths)?;
        let mut claim = None;
        match ready.quantify(owned, &output_paths, &generation, &mut claim) {
            Ok(quantified) => Ok(Step::Ready(ComputedQuant {
                quantified,
                claim,
                generation,
            })),
            Err(error) => {
                lifecycle::fail_run(db, &run.run_accession, JobStage::Quant, &error)?;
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
            claim,
            quantified,
            mut generation,
        } = computed;
        let OwnedStage { db, fence, .. } = *owned;
        let QuantCommand {
            config,
            index_group,
            run,
            ..
        } = ready.command;
        let reference_guard = &ready.reference_guard;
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
            ProjectCtx::new(&ready.paths, db, config).with_execution(&admission, fence),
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
        let prepared = prepare_quant_success(db, config, produced, &publication.work, fence)?;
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
                    if let Some(claim) = &claim {
                        claim.prepare(db, head)?;
                    }
                    Ok(source_guard)
                },
                |db, source_guard| {
                    source_guard.verify_catalog(db, run, config, InputPolicy::Quantify)?;
                    reference_guard.verify_catalog(db, config, ReferenceScope::Index)?;
                    complete_quant_success(
                        db,
                        &prepared.artifacts,
                        &prepared.records[0],
                        config.quant.preprocess,
                        "quantification completed",
                        prepared.view_method,
                    )
                },
            )?;
        if let Some(blob) = &prepared.shared_blob {
            blob.finish()?;
        }
        if let Some(claim) = &claim {
            claim.register(db, generation.head())?;
        }
        Ok(true)
    }
}

/// Quantified artifacts before publication, with their read source, the
/// shared result they were copied from (if any) and the admitted resources.
struct Quantified {
    produced: ProducedQuant,
    request: QuantRequest,
    source: super::source::Source,
    shared: Option<shared::CopySource>,
    admission: rnaa_storage::resources::ExecutionResources,
}

impl QuantWork<'_> {
    fn trimmed_inputs(
        &self,
        db: &Database,
        fence: &Fence<'_>,
    ) -> Result<(Vec<ManifestArtifact>, Vec<ManifestArtifact>)> {
        if !self.command.config.quant.preprocess {
            return Ok((Vec::new(), Vec::new()));
        }
        let run = &self.command.run.run_accession;
        let registered = self.fastqs.trimmed();
        let selected = db.selected_generation(OutputGroup::Preprocess, run)?;
        let outputs = if let Some(selection) = &selected {
            selection
                .verified_output_artifacts(db, fence)?
                .ok_or_else(|| {
                    Condition::InputChanged.with_message(format_args!(
                        "preprocessing generation failed verification for {run}"
                    ))
                })?
        } else {
            Vec::new()
        };
        let reads = registered
            .iter()
            .map(|file| {
                fence.poll()?;
                if let Some(output) = present_read_witness(&outputs, file) {
                    return Ok(output.clone());
                }
                ManifestArtifact::snapshot_checked(&file.kind, file.path(), fence)
            })
            .collect::<Result<Vec<_>>>()?;
        // Reads that were mapped as they were trimmed are known by their record alone.
        let mapped = registered.is_empty()
            && selected
                .as_ref()
                .is_some_and(SelectedGeneration::is_streamed);
        let reads = if mapped {
            let mut reads = outputs;
            reads.retain(ManifestArtifact::is_trimmed_fastq);
            reads
        } else {
            reads
        };
        let originals = selected
            .filter(|_| !reads.is_empty())
            .map_or_else(Vec::new, |selection| selection.into_original_inputs());
        Ok((reads, originals))
    }

    /// Quantify into the owned destination, or copy a matching shared result. The
    /// shared-store claim, when taken, is left in `claim` for publication.
    fn quantify(
        &self,
        owned: &OwnedStage<'_>,
        output_paths: &ProjectPaths,
        generation: &Generation,
        claim: &mut Option<rnaa_storage::shared_store::SharedResultClaim>,
    ) -> Result<Quantified> {
        let OwnedStage {
            db, attempt, fence, ..
        } = *owned;
        let QuantCommand {
            config,
            reference,
            index_group,
            run,
        } = self.command;
        let fastqs = &self.fastqs;
        let source = super::source::Source::capture(db, run, config, Some(fastqs.raw()))?
            .ok_or_else(|| {
                if let Some(problem) = super::source::local_problem(run, fastqs.raw(), fence) {
                    return Condition::InvalidInput.with_message(problem);
                }
                Condition::InvalidInput.with_message(format_args!(
                    "current original reads are unverified or incomplete for declared {} layout",
                    run.library_layout
                ))
            })?;
        let mut inputs = source.registered_witnesses(fastqs.raw(), fence)?;
        let (trimmed, preprocessing_inputs) = self.trimmed_inputs(db, fence)?;
        inputs.extend(trimmed);
        if index_group.index_input() != &self.reference_guard.index {
            anyhow::bail!("quant worker group differs from the selected reference index");
        }
        let request = quant_request(run, (&self.reference_guard).into(), config, &inputs);
        let key = rnaa_storage::shared_store::SharedResultKey::from_request(&request)?;
        db.set_job_request(key.digest())?;
        db.check_job()?;
        let admission = ProjectCtx::new(&self.paths, db, config).open_resources(
            "quant",
            attempt,
            Some(&run.run_accession),
        )?;
        // Counts that are asked for again are not taken from another project either.
        let shared_store = match config.quant.recount_before {
            Some(_) => None,
            None => shared::store(db, config)?,
        };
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
                    reference_binding: &self.reference_guard,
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
                run,
                &reference.kallisto_index_path,
                QuantDestination {
                    paths: output_paths,
                    generation,
                    request: &request,
                    reference_manifest: &reference.manifest_path,
                    reference_binding: Some(&self.reference_guard),
                    inputs,
                    preprocessing_inputs,
                    extraction: source.extraction(),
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
}

mod reconcile;
pub(super) use reconcile::{ReconcileRuns, reconcile_quant};
