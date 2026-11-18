//! Quantification execution, immutable publication and cache reconciliation.
mod publication;
mod shared;
use crate::ingest::finish_boolean_job;
use crate::ingest::inputs::{
    load_quant_input_fastqs, load_raw_fastq_artifacts, load_trimmed_fastq_artifacts,
};
use crate::ingest::retention::run_fastq_retention;
use crate::run_state::is_quant_done_state;
use crate::storage::prepare_shared_blob;
use crate::{quality, reference};
use anyhow::Context;
use anyhow::{Result, bail};
use rnaa_core::Database;
use rnaa_core::config::ProjectConfig;
use rnaa_core::generations::{Generation, OutputGroup};
use rnaa_core::jobs::{JobLease, JobOutcome};
use rnaa_core::model::{ArtifactKind, ArtifactRecord, QuantArtifacts, RunRecord, VerifiedFile};
use rnaa_core::paths::ProjectPaths;
use rnaa_core::references::{ReferenceScope, ReferenceSelection};
use rnaa_core::shared_store::BlobPublication;
use rnaa_core::state::{ProjectStageState, RunState};
use rnaa_core::util::{compute_sha256, file_size, now_rfc3339};
use rnaa_stages::quant::{QuantIndexGroup, RunReads, attach_quant_request, snapshot_quant_inputs};
use std::fs;
use std::path::PathBuf;

pub(crate) fn process_quant_run(
    mut lease: JobLease,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    reference: &rnaa_core::ReferenceBundle,
    index_group: &QuantIndexGroup,
    run: RunRecord,
) -> Result<bool> {
    let run_accession = run.run_accession.clone();
    let result = process_quant_run_owned(
        &lease.database(),
        paths,
        config,
        reference,
        index_group,
        run,
        lease.attempt_id(),
    );
    let success = finish_boolean_job(&mut lease, result)?;
    if success {
        let db = lease.finish_and_release(JobOutcome::Succeeded, None)?;
        run_fastq_retention(&db, paths, config, &run_accession)
            .context("quantification committed, but FASTQ retention failed")?;
    }
    Ok(success)
}

fn process_quant_run_owned(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    reference: &rnaa_core::model::ReferenceBundle,
    index_group: &QuantIndexGroup,
    run: RunRecord,
    attempt_id: &str,
) -> Result<bool> {
    let eligibility = quality::refresh(db, config, &run.run_accession)?;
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
    rnaa_stages::quant::verify_quant_current(db, &run, config)?;
    if !rnaa_stages::quant::source_binding_current(db, &run, config)? {
        bail!(
            "download source selection is unverified; recover the selected FASTQ source before quantification"
        );
    }
    if let Some(candidate) = super::reuse::count_candidate(db, paths, config, reference, &run)? {
        super::reuse::select_counts(db, config, reference, &run, candidate)?;
        shared::register_current(db, config, &run.run_accession)?;
        return Ok(true);
    }
    let current_paths = paths.for_quant_run(db, &run.run_accession)?;
    let paths = &current_paths;
    let job = QuantJob {
        db,
        paths,
        config,
        reference,
        reference_guard: &reference_guard,
        index_group,
        run: &run,
    };
    if job.reuse_current()? {
        return Ok(true);
    }
    let Some(fastqs) = job.start()? else {
        return Ok(false);
    };
    let mut generation = Generation::begin(db, OutputGroup::Quant, "quant")?;
    let output_paths = generation.paths(paths)?;
    let mut claim = None;
    match job.quantify(&output_paths, &fastqs, attempt_id, &mut claim) {
        Ok(quantified) => {
            job.publish(&mut generation, quantified, claim.as_ref())?;
            Ok(true)
        }
        Err(err) => {
            job.fail(&format!("{err:#}"))?;
            Ok(false)
        }
    }
}

/// One run's quantification: the project, the pinned reference and index.
struct QuantJob<'a> {
    db: &'a Database,
    paths: &'a ProjectPaths,
    config: &'a ProjectConfig,
    reference: &'a rnaa_core::model::ReferenceBundle,
    reference_guard: &'a ReferenceSelection,
    index_group: &'a QuantIndexGroup,
    run: &'a RunRecord,
}

/// Quantified artifacts before publication, with their read source, the
/// shared result they were copied from (if any) and the admitted resources.
struct Quantified {
    artifacts: QuantArtifacts,
    source: super::source::Source,
    shared: Option<shared::SharedQuantReuse>,
    admission: rnaa_core::resources::ExecutionResources,
}

impl QuantJob<'_> {
    /// Re-register a verified existing generation for the current request.
    fn reuse_current(&self) -> Result<bool> {
        let Self {
            db,
            paths,
            config,
            reference,
            reference_guard,
            run,
            ..
        } = *self;
        if !quant_generations_valid(db, &run.run_accession, config.quant.preprocess)? {
            return Ok(false);
        }
        let Some(ReconciledQuant { artifacts, source }) =
            reconcile_current_quant_artifacts(db, run, reference, paths, config)?
        else {
            return Ok(false);
        };
        let manifest: rnaa_core::StageManifest =
            serde_json::from_slice(&fs::read(&artifacts.manifest_path)?)?;
        let digest = manifest.parameters["request_sha256"]
            .as_str()
            .ok_or_else(|| {
                anyhow::anyhow!("reconciled quantification lacks its request identity")
            })?;
        db.set_job_request(digest)?;
        let prepared = prepare_quant_success(db, config, &run.run_accession, artifacts, None)?;
        reference_guard.verify_current(db, config, ReferenceScope::Index)?;
        rnaa_stages::quant::verify_quant_current(db, run, config)?;
        let source_guard = source.verify_current(db, run, config)?;
        db.atomic(|db| {
            source_guard.verify_catalog(db, run, config)?;
            rnaa_stages::quant::verify_quant_catalog(db, run, config)?;
            reference_guard.verify_catalog(db, config, ReferenceScope::Index)?;
            register_quant_success(
                db,
                &run.run_accession,
                &prepared,
                config.quant.preprocess,
                "quantification reused from existing outputs",
            )?;
            db.complete_owned_job(JobOutcome::Succeeded, None)
        })?;
        finish_shared_publication(&prepared)?;
        shared::register_current(db, config, &run.run_accession)?;
        Ok(true)
    }

    /// Mark the run running and load its verified reads; `None` (after
    /// recording the failure) when there are none.
    fn start(&self) -> Result<Option<Vec<VerifiedFile>>> {
        let Self {
            db, config, run, ..
        } = *self;
        db.set_run_state(&run.run_accession, RunState::QuantRunning, None)?;
        db.append_event(
            "quant",
            Some(&run.run_accession),
            "quantification started",
            serde_json::json!({
                "engine": config.quant.engine,
                "threads": config.quant.threads,
                "workers": config.quant.workers,
                "preprocess": config.quant.preprocess,
                "preprocess_strict": config.quant.preprocess_strict
            }),
        )?;
        let fastqs = if config.quant.preprocess {
            load_quant_input_fastqs(db, &run.run_accession, true)?
        } else {
            load_raw_fastq_artifacts(db, &run.run_accession)?
        };
        if fastqs.is_empty() {
            self.fail(&format!(
                "no FASTQ artifacts found for {}",
                run.run_accession
            ))?;
            return Ok(None);
        }
        if config.quant.preprocess
            && db
                .generation_head(OutputGroup::Preprocess, &run.run_accession)?
                .is_some()
            && !db.verify_generation(OutputGroup::Preprocess, &run.run_accession)?
        {
            bail!(
                "preprocessing generation failed verification for {}",
                run.run_accession
            );
        }
        if db
            .generation_head(OutputGroup::Download, &run.run_accession)?
            .is_some()
            && !db.verify_generation(OutputGroup::Download, &run.run_accession)?
        {
            bail!("download generation failed verification; rerun download before quantification");
        }
        Ok(Some(fastqs))
    }

    fn fail(&self, message: &str) -> Result<()> {
        let run = &self.run.run_accession;
        self.db
            .set_run_state(run, RunState::QuantFailed, Some(message))?;
        self.db.append_event(
            "quant",
            Some(run),
            "quantification failed",
            serde_json::json!({ "error": message }),
        )?;
        Ok(())
    }

    /// Quantify into `output_paths`, or copy a matching shared result. The
    /// shared-store claim, when taken, is left in `claim` for publication.
    fn quantify(
        &self,
        output_paths: &ProjectPaths,
        fastqs: &[VerifiedFile],
        attempt_id: &str,
        claim: &mut Option<rnaa_core::shared_store::SharedResultClaim>,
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
        let source = super::source::Source::capture(db, run, config)?.with_context(|| {
            format!(
                "current original reads are unverified or incomplete for declared {} layout",
                run.library_layout
            )
        })?;
        let inputs =
            snapshot_quant_inputs(&quant_registry_inputs(db, &run.run_accession, config)?)?;
        let digest = rnaa_stages::quant::quant_request_digest(run, reference, config, &inputs)?;
        db.set_job_request(&digest)?;
        db.check_job()?;
        let admission = rnaa_core::resources::ExecutionResources::open(
            &config.resources,
            rnaa_core::resources::ReservationOwner {
                project_root: fs::canonicalize(&paths.root)?,
                attempt_id: attempt_id.into(),
                stage: "quant".into(),
                run_accession: Some(run.run_accession.clone()),
            },
        )?;
        let request = rnaa_stages::quant::quant_request_value(run, reference, config, &inputs)?;
        let shared_store = shared::store(db, config)?;
        if let Some(store) = &shared_store {
            *claim = Some(store.claim_result_with_wait(
                OutputGroup::Quant,
                &request,
                db,
                admission.timeout(),
                &|| {
                    index_group.release_idle()?;
                    Ok(())
                },
            )?);
        }
        let shared = if let (Some(claim), Some(store)) = (claim.as_ref(), &shared_store) {
            shared::materialize(
                crate::context::StageCtx::new(output_paths, db, config),
                shared::Lookup {
                    claim,
                    shared: store,
                    request: &request,
                    inputs: &inputs,
                },
                run,
                reference,
                &admission,
                index_group,
            )?
        } else {
            None
        };
        let artifacts = if let Some(reused) = &shared {
            reused.artifacts.clone()
        } else {
            let artifacts = index_group.quantify_with_resources(
                RunReads { run, fastqs },
                reference,
                output_paths,
                config,
                Some(&admission),
                &|| db.check_job(),
            )?;
            db.check_job()?;
            attach_quant_request(&artifacts, run, reference, config, inputs)?;
            artifacts
        };
        Ok(Quantified {
            artifacts,
            source,
            shared,
            admission,
        })
    }

    /// Admit, seal and commit the quantified generation.
    fn publish(
        &self,
        generation: &mut Generation,
        quantified: Quantified,
        claim: Option<&rnaa_core::shared_store::SharedResultClaim>,
    ) -> Result<()> {
        let Self {
            config,
            reference,
            reference_guard,
            index_group,
            run,
            ..
        } = *self;
        let Quantified {
            artifacts,
            source,
            shared,
            admission,
        } = quantified;
        let foreign = shared
            .map(|reuse| reuse.suspend_publication())
            .transpose()?;
        let publication = publication::admit(
            self.db,
            &admission,
            generation,
            config,
            publication::Published {
                artifacts: &artifacts,
                source: &source,
                index_group,
            },
            foreign,
        )?;
        let db = &publication.db;
        publication::write_reference_binding(
            db,
            &artifacts,
            reference_guard,
            publication.max_json_bytes,
        )?;
        let prepared = prepare_quant_success(
            db,
            config,
            &run.run_accession,
            artifacts,
            Some(&publication.work),
        )?;
        let required = prepared
            .records
            .iter()
            .map(|record| PathBuf::from(&record.path))
            .collect::<Vec<_>>();
        let manifest: rnaa_core::StageManifest =
            serde_json::from_slice(&db.read_inspection_document(
                &prepared.artifacts.manifest_path,
                "quantification manifest",
            )?)?;
        reference_guard.verify_current(db, config, ReferenceScope::Index)?;
        rnaa_stages::quant::verify_quant_current(db, run, config)?;
        let mut lineage_inputs = manifest.input_artifacts.clone();
        lineage_inputs.push(rnaa_core::ManifestArtifact::snapshot(
            "REFERENCE_INDEX",
            &reference.kallisto_index_path,
        )?);
        generation.seal_request(
            &required,
            &rnaa_stages::quant::quant_request_value(
                run,
                reference,
                config,
                &manifest.input_artifacts,
            )?,
            &lineage_inputs,
        )?;
        let source_guard =
            source.verify_current_admitted(db, run, config, publication.work.clone())?;
        if let Some(foreign) = &publication.foreign {
            foreign.verify_current()?;
        }
        if let Some(claim) = claim {
            claim.prepare(db, generation.head())?;
        }
        generation.commit_prepared(
            &prepared.records,
            |db| register_quant_blob(db, &prepared),
            |db| {
                source_guard.verify_catalog(db, run, config)?;
                rnaa_stages::quant::verify_quant_catalog(db, run, config)?;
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

pub(crate) fn quant_registry_inputs(
    db: &Database,
    run: &str,
    config: &ProjectConfig,
) -> Result<Vec<VerifiedFile>> {
    let mut inputs = load_raw_fastq_artifacts(db, run)?;
    if config.quant.preprocess {
        inputs.extend(load_trimmed_fastq_artifacts(db, run)?);
    }
    Ok(inputs)
}

/// Retain the exact source observation that authorized these reconciled counts.
pub(crate) struct ReconciledQuant {
    artifacts: QuantArtifacts,
    source: super::source::Source,
}

pub(crate) fn reconcile_current_quant_artifacts(
    db: &Database,
    run: &RunRecord,
    reference: &rnaa_core::ReferenceBundle,
    paths: &ProjectPaths,
    config: &ProjectConfig,
) -> Result<Option<ReconciledQuant>> {
    reconcile_quant_for_use(db, run, reference, paths, config, QuantUse::Producer)
}

/// An analysis/export consumer reads the selected data, not a new quantifier
/// result. All current source, generation, input-binding and pruning checks stay
/// in the common path; only supported legacy storage/read compatibility differs.
pub(crate) fn reconcile_readable_quant_artifacts(
    db: &Database,
    run: &RunRecord,
    reference: &rnaa_core::ReferenceBundle,
    paths: &ProjectPaths,
    config: &ProjectConfig,
) -> Result<Option<ReconciledQuant>> {
    reconcile_quant_for_use(db, run, reference, paths, config, QuantUse::Input)
}

enum QuantUse {
    Producer,
    Input,
}
fn reconcile_quant_for_use(
    db: &Database,
    run: &RunRecord,
    reference: &rnaa_core::ReferenceBundle,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    purpose: QuantUse,
) -> Result<Option<ReconciledQuant>> {
    let Some(source) = super::source::Source::capture(db, run, config)? else {
        return Ok(None);
    };
    let binding = db.generation_input_binding(OutputGroup::Quant, &run.run_accession)?;
    let manifest_path = paths
        .quant_run_dir(&run.run_accession, &config.quant.engine)
        .join("rnaa_quant_manifest.json");
    let Some(manifest) = fs::read(&manifest_path)
        .ok()
        .and_then(|bytes| serde_json::from_slice::<rnaa_core::StageManifest>(&bytes).ok())
    else {
        return Ok(None);
    };
    let inputs = binding
        .as_ref()
        .map(|binding| binding.inputs.as_slice())
        .unwrap_or(&manifest.input_artifacts);
    if !super::reuse::current_count_sources_match(db, config, run, inputs, &source)? {
        return Ok(None);
    }
    let reconcile = match purpose {
        QuantUse::Producer => rnaa_stages::quant::reconcile_quant_artifacts_with_inputs,
        QuantUse::Input => rnaa_stages::quant::readable_quant_artifacts_with_inputs,
    };
    Ok(reconcile(
        run,
        reference,
        paths,
        config,
        &quant_registry_inputs(db, &run.run_accession, config)?,
        &db.quant_retention_evidence(&run.run_accession)?,
        binding.as_ref().map(|binding| binding.inputs.as_slice()),
    )?
    .map(|artifacts| ReconciledQuant { artifacts, source }))
}

pub(crate) fn quant_generations_valid(db: &Database, run: &str, preprocess: bool) -> Result<bool> {
    for group in [
        OutputGroup::Quant,
        OutputGroup::Preprocess,
        OutputGroup::Download,
    ] {
        if group == OutputGroup::Preprocess && !preprocess {
            continue;
        }
        if db.generation_head(group, run)?.is_some() && !db.verify_generation(group, run)? {
            return Ok(false);
        }
    }
    Ok(true)
}

mod reconcile;
pub(crate) use reconcile::{
    ReconciledRuns, reconcile_quant_dependencies, reconcile_quant_state, reconcile_source_runs,
};

struct PreparedQuant {
    artifacts: QuantArtifacts,
    records: Vec<ArtifactRecord>,
    shared_blob: Option<BlobPublication>,
    view_method: Option<rnaa_core::shared_store::ViewMethod>,
}

fn prepare_quant_success(
    db: &Database,
    config: &ProjectConfig,
    run_accession: &str,
    artifacts: QuantArtifacts,
    view_admission: Option<&rnaa_core::resources::ResourceReservation>,
) -> Result<PreparedQuant> {
    let producer_outputs = view_admission
        .map(|_| publication::verify_producer_outputs(db, &artifacts))
        .transpose()?;
    let (abundance_checksum, abundance_bytes) = if let Some(outputs) = &producer_outputs {
        (outputs[0].checksum.clone(), outputs[0].bytes)
    } else {
        (
            compute_sha256(&artifacts.abundance_h5)?,
            file_size(&artifacts.abundance_h5)?,
        )
    };
    let shared_blob = prepare_shared_blob(
        db,
        config,
        &artifacts.abundance_h5,
        &abundance_checksum,
        abundance_bytes,
    )?;
    let view_method = shared_blob
        .as_ref()
        .zip(view_admission)
        .map(|(blob, work)| {
            blob.materialize_view(work, rnaa_core::shared_store::ViewPolicy::PreferClone)
        })
        .transpose()?;
    let mut records = Vec::new();
    for (kind, path) in [
        (
            ArtifactKind::QuantAbundanceH5,
            artifacts.abundance_h5.clone(),
        ),
        (ArtifactKind::QuantRunInfo, artifacts.run_info_json.clone()),
        (ArtifactKind::Manifest, artifacts.manifest_path.clone()),
    ] {
        let snapshot = if let Some(expected) = producer_outputs.as_ref().and_then(|outputs| {
            outputs
                .iter()
                .find(|file| file.path == path.display().to_string())
        }) {
            expected.clone()
        } else {
            rnaa_core::ManifestArtifact::snapshot_checked(kind.as_str(), &path, || db.check_job())?
        };
        let shared = shared_blob
            .as_ref()
            .filter(|_| kind == ArtifactKind::QuantAbundanceH5)
            .map(BlobPublication::record);
        records.push(ArtifactRecord {
            project_id: db.project_id().into(),
            run_accession: Some(run_accession.into()),
            kind,
            path: snapshot.path,
            blob_id: shared.map(|blob| blob.blob_id.clone()),
            shared_path: shared.map(|blob| blob.storage_path.clone()),
            checksum_type: snapshot.checksum_type,
            checksum: snapshot.checksum,
            bytes: snapshot.bytes,
            created_at: now_rfc3339(),
        });
    }
    Ok(PreparedQuant {
        artifacts,
        records,
        shared_blob,
        view_method,
    })
}

fn register_quant_blob(db: &Database, prepared: &PreparedQuant) -> Result<()> {
    if let Some(blob) = &prepared.shared_blob {
        db.record_shared_blob(blob.record())?;
    }
    Ok(())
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
    for stage in ["normalize", "deseq2", "corr"] {
        db.set_project_stage_state(
            stage,
            ProjectStageState::Pending,
            Some("quantified cohort changed"),
        )?;
    }
    db.append_event(
        "quant",
        Some(run_accession),
        event_message,
        serde_json::json!({
            "out_dir": prepared.artifacts.out_dir.display().to_string(),
            "abundance_h5": prepared.artifacts.abundance_h5.display().to_string(),
            "run_info_json": prepared.artifacts.run_info_json.display().to_string(),
            "shared_blob_id": prepared.shared_blob.as_ref().map(|blob| &blob.record().blob_id),
            "shared_blob_path": prepared.shared_blob.as_ref().map(|blob| &blob.record().storage_path),
            "preprocessed": preprocessed,
            "shared_view_method": prepared.view_method,
        }),
    )
}

fn register_quant_success(
    db: &Database,
    run_accession: &str,
    prepared: &PreparedQuant,
    preprocessed: bool,
    event_message: &str,
) -> Result<()> {
    register_quant_blob(db, prepared)?;
    for record in &prepared.records {
        db.record_artifact(record)?;
    }
    complete_quant_success(db, run_accession, prepared, preprocessed, event_message)
}

fn finalize_quant_success(
    db: &Database,
    config: &ProjectConfig,
    run: &RunRecord,
    reconciled: ReconciledQuant,
    reference_guard: &ReferenceSelection,
    preprocessed: bool,
    event_message: &str,
) -> Result<()> {
    let ReconciledQuant { artifacts, source } = reconciled;
    let run_accession = &run.run_accession;
    let prepared = prepare_quant_success(db, config, run_accession, artifacts, None)?;
    reference_guard.verify_current(db, config, ReferenceScope::Index)?;
    rnaa_stages::quant::verify_quant_current(db, run, config)?;
    let source_guard = source.verify_current(db, run, config)?;
    db.atomic(|db| {
        source_guard.verify_catalog(db, run, config)?;
        rnaa_stages::quant::verify_quant_catalog(db, run, config)?;
        reference_guard.verify_catalog(db, config, ReferenceScope::Index)?;
        register_quant_success(db, run_accession, &prepared, preprocessed, event_message)
    })?;
    finish_shared_publication(&prepared)?;
    shared::register_current(db, config, run_accession)
}
