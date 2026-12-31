//! Counts that exist: checking them, and recording a run as counted.
use super::*;

/// Retain the exact source observation that authorized these reconciled counts.
pub(crate) struct ReconciledQuant {
    pub(super) selected: SelectedGeneration,
    pub(super) artifacts: QuantArtifacts,
    pub(super) source: super::super::source::Source,
}

pub(crate) enum CountInspection {
    AnalysisAdmission,
    CurrentExport,
}

/// Inspect completed count inputs under the caller's run exclusion.
pub(crate) fn count_validation_failure(
    ProjectCtx { paths, db, config }: ProjectCtx<'_>,
    reference: &ReferenceSelection,
    run: &RunRecord,
    inspection: CountInspection,
    fence: &Fence<'_>,
) -> Result<Option<&'static str>> {
    let accession = &run.run_accession;
    let (current, selected) = paths.with_count_selection(db, accession)?;
    let artifacts = QuantArtifacts::for_run(&current, accession);
    if artifacts
        .out_dir
        .join(QuantArtifacts::EXTERNAL_DECLARATION)
        .exists()
    {
        return Ok((!rnaa_ingest::quant::external_quant_matches(
            accession,
            &artifacts.out_dir,
            &reference.index,
            fence,
        )?)
        .then_some("external abundance declaration, reference or payload changed"));
    }
    let records = match inspection {
        CountInspection::AnalysisAdmission => {
            let records = registered_quant_inputs(
                db,
                accession,
                config.quant.preprocess,
                &QuantArtifacts::DATA_KINDS,
            )?;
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
        selected.map(|head| (head, artifacts)),
        run,
        reference,
        records.as_deref(),
        SamplingThreads::Recorded,
        fence,
    )?
    .is_some();
    Ok((!valid).then_some("quant outputs invalid for DE stage: quantification failed integrity checks or no longer matches the current scientific inputs and settings"))
}

pub(super) fn reconcile_current_quant_artifacts(
    ProjectCtx { db, config, .. }: ProjectCtx<'_>,
    selected: Option<(SelectedGeneration, QuantArtifacts)>,
    run: &RunRecord,
    reference: &ReferenceSelection,
    current_records: Option<&[ArtifactRecord]>,
    sampling: SamplingThreads,
    fence: &Fence<'_>,
) -> Result<Option<ReconciledQuant>> {
    let Some((selected, artifacts)) = selected else {
        return Ok(None);
    };
    let run_id = &selected.head().subject;
    let Some(result) = selected
        .with_verified_payload(db, fence, |checks| {
            let outputs = selected.output_artifacts(db, checks)?;
            rnaa_ingest::quant::read_quant_result(
                &artifacts,
                &selected.head().request_sha256,
                |path| outputs.iter().find(|file| Path::new(&file.path) == path),
                checks,
            )
        })?
        .flatten()
    else {
        return Ok(None);
    };
    let preprocess = config.quant.preprocess;
    let registered = match current_records {
        Some(records) => RegisteredFastqs::from_records(preprocess, records),
        None => RegisteredFastqs::load(db, run_id, preprocess)?,
    };
    let Some(source) =
        super::super::source::Source::capture(db, run, config, Some(registered.raw()))?
    else {
        return Ok(None);
    };
    let (binding, retained) = selected.quant_input_evidence(db)?;
    let bound = binding.map(|binding| binding.inputs.as_slice());
    let inputs = bound.unwrap_or_else(|| result.input_artifacts());
    if !super::super::reuse::current_count_sources_match(db, config, run, inputs, &source)? {
        return Ok(None);
    }
    let evidence = CountInputEvidence {
        binding: bound,
        registered: &registered.all,
        retained: &retained,
    };
    if !result.reconcile(run, reference.into(), config, evidence, sampling, fence)?
        || !reference.index.matches_file_checked(fence)?
    {
        return Ok(None);
    }
    Ok(Some(ReconciledQuant {
        selected,
        artifacts,
        source,
    }))
}

pub(super) fn quant_preprocessing_valid(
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

pub(super) struct PreparedQuant {
    pub(super) artifacts: QuantArtifacts,
    /// Abundance, run statistics and manifest, then the optional files.
    pub(super) records: Vec<ArtifactRecord>,
    pub(super) shared_blob: Option<BlobPublication>,
    pub(super) view_method: Option<rnaa_storage::shared_store::ViewMethod>,
}

pub(super) fn prepare_quant_success(
    db: &Database,
    config: &ProjectConfig,
    produced: ProducedQuant,
    view_admission: &ResourceReservation,
    fence: &Fence<'_>,
) -> Result<PreparedQuant> {
    let ProducedQuant {
        artifacts, outputs, ..
    } = produced;
    let mut outputs = outputs.into_iter();
    let mut next = || outputs.next().context("incomplete quantification outputs");
    let (abundance, run_info, manifest) = (next()?, next()?, next()?);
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
        .transpose()?;
    let optional = outputs
        .map(|witness| {
            let kind = artifacts
                .optional_paths()
                .into_iter()
                .find_map(|(kind, path)| (witness.path() == path).then_some(kind))
                .context("unexpected quantification output")?;
            Ok(record(kind, witness))
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(PreparedQuant {
        records: [
            abundance,
            record(ArtifactKind::QuantRunInfo, run_info),
            record(ArtifactKind::Manifest, manifest),
        ]
        .into_iter()
        .chain(optional)
        .collect(),
        artifacts,
        shared_blob,
        view_method,
    })
}

pub(super) fn complete_quant_success(
    db: &Database,
    artifacts: &QuantArtifacts,
    abundance: &ArtifactRecord,
    preprocessed: bool,
    event_message: &str,
    view_method: Option<rnaa_storage::shared_store::ViewMethod>,
) -> Result<()> {
    let run_accession = &artifacts.run_accession;
    db.set_run_state(run_accession, RunState::QuantDone, None)?;
    db.invalidate_analysis(AnalysisInvalidation::All, "quantified cohort changed")?;
    super::super::fragments::note(db, run_accession, &artifacts.run_info_json)?;
    db.append_event(
        "quant",
        Some(run_accession),
        event_message,
        serde_json::json!({
            "out_dir": artifacts.out_dir.display().to_string(),
            "abundance_h5": artifacts.abundance_h5.display().to_string(),
            "run_info_json": artifacts.run_info_json.display().to_string(),
            "shared_blob_id": abundance.blob_id,
            "shared_blob_path": abundance.shared_path,
            "preprocessed": preprocessed,
            "shared_view_method": view_method,
        }),
    )
}

/// An explicit worker also records the request and completes its owned attempt.
pub(super) fn finalize_existing_quant(
    db: &Database,
    config: &ProjectConfig,
    run: &RunRecord,
    reconciled: ReconciledQuant,
    reference_guard: &ReferenceSelection,
    worker_fence: Option<&Fence<'_>>,
) -> Result<()> {
    let ReconciledQuant {
        selected,
        artifacts,
        source,
    } = reconciled;
    let run_accession = &run.run_accession;
    let recovery_fence = db.job_fence();
    let fence = worker_fence.unwrap_or(&recovery_fence);
    let (preprocessed, message) = if worker_fence.is_some() {
        db.set_job_request(&selected.head().request_sha256)?;
        (
            config.quant.preprocess,
            "quantification reused from existing outputs",
        )
    } else {
        (false, "quantification reconciled from existing outputs")
    };
    let records = selected.output_records(db, fence)?;
    let find_record = |kind, path: &Path| {
        records
            .iter()
            .find(|record| record.kind == kind && Path::new(&record.path) == path)
    };
    let [Some(abundance), Some(run_info), Some(manifest)] = [
        find_record(ArtifactKind::QuantAbundanceH5, &artifacts.abundance_h5),
        find_record(ArtifactKind::QuantRunInfo, &artifacts.run_info_json),
        find_record(ArtifactKind::Manifest, &artifacts.manifest_path),
    ] else {
        return Err(Condition::InputChanged
            .with_message("selected count outputs have invalid registrations"));
    };
    let optional = artifacts
        .optional_paths()
        .into_iter()
        .filter_map(|(kind, path)| find_record(kind, path));
    let records = [abundance, run_info, manifest]
        .into_iter()
        .chain(optional)
        .collect::<Vec<_>>();
    for &record in &records {
        publication::verify_output(&record.into(), fence)?;
    }
    let expected = selected.into_head_and_binding();
    reference_guard.verify_current(db, config, ReferenceScope::Index, fence)?;
    let source_guard = source.verify_current(db, run, config, InputPolicy::Quantify, fence)?;
    db.atomic(|db| {
        source_guard.verify_catalog(db, run, config, InputPolicy::Quantify)?;
        reference_guard.verify_catalog(db, config, ReferenceScope::Index)?;
        if db
            .selected_generation(OutputGroup::Quant, run_accession)?
            .map(SelectedGeneration::into_head_and_binding)
            .as_ref()
            != Some(&expected)
        {
            return Err(Condition::InputChanged
                .with_message("selected count generation changed before reconciliation"));
        }
        db.record_artifacts(records.iter().copied())?;
        complete_quant_success(db, &artifacts, abundance, preprocessed, message, None)?;
        if worker_fence.is_some() {
            db.complete_owned_job(JobOutcome::Succeeded, None)?;
        }
        Ok(())
    })?;
    shared::register_current(db, config, run_accession)
}
