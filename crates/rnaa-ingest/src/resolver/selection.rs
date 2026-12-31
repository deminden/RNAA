//! The runs that the inputs of a project select, and the record of it.
use super::*;

pub(super) fn resolve_selected_runs(
    selectors: &InputSelectors<'_>,
    [include_filters, exclude_filters]: [&[FieldPredicate]; 2],
    (tables, overrides): (&[MetadataOverrideRecord], &[OverrideRow]),
    fields: &[String],
    resolve_input: impl Fn(&InputRecord) -> Result<Vec<RunRecord>>,
    is_member: impl Fn(&str) -> Result<bool>,
    fence: &Fence<'_>,
) -> Result<(Vec<RunRecord>, Vec<UnresolvedInput>, Vec<String>)> {
    let mut warnings = Vec::new();
    let mut runs = Vec::new();
    let mut unresolved = Vec::new();
    let mut first_error = None;

    for &input in &selectors.query_inputs {
        fence.poll()?;
        let mut resolved = match resolve_input(input) {
            Ok(resolved) => resolved,
            Err(error) => {
                fence.check_now()?;
                let failure = rnaa_storage::error::Failure::of(&error);
                // An interrupted lookup must not take runs out of the project, or
                // leave out those of a whole study.
                let tolerable = match failure.class {
                    FailureClass::PermanentData => input.input_type != InputType::Local,
                    FailureClass::Temporary => input.input_type == InputType::Run,
                    _ => false,
                };
                if !tolerable {
                    return Err(error);
                }
                if is_member(&input.input_id)? {
                    return Err(error.context(format!(
                        "the project has runs of {0}, but they were not found this time, so nothing was changed; if this stays so, `rnaa remove {0}` goes on without them",
                        input.input_id
                    )));
                }
                unresolved.push(UnresolvedInput::new(&input.input_id, &error));
                first_error.get_or_insert(error);
                continue;
            }
        };
        for run in &mut resolved {
            apply_overrides(run, overrides, fence)?;
        }
        runs.extend(resolved);
    }
    if let Some(error) = first_error.filter(|_| runs.is_empty()) {
        return Err(error);
    }
    for table in unused_tables(tables, overrides, &runs) {
        warnings.push(format!(
            "the metadata table {} describes none of the {} runs; check its accessions",
            table.source_path,
            runs.len()
        ));
    }
    let mut known = table_columns(overrides);
    known.extend(fields.iter().cloned());
    warnings.extend(check_selectors(
        &runs,
        selectors,
        include_filters,
        exclude_filters,
        &known,
    )?);
    runs = filter_runs_by_selectors(
        runs,
        &selectors.include_samples,
        &selectors.exclude_samples,
        include_filters,
        exclude_filters,
        fence,
    )?;
    if runs.is_empty() {
        let message = "the filters of this project leave no run";
        if !include_filters.is_empty() || !selectors.include_samples.is_empty() {
            return Err(Condition::InvalidInput
                .with_message(format_args!("{message}; `rnaa remove` lists them")));
        }
        warnings.push(message.into());
    }
    // Overlapping accessions commonly return the same run. Compare provider
    // metadata after aligning the local observation timestamps.
    let mut unique: BTreeMap<String, RunRecord> = BTreeMap::new();
    for run in runs {
        fence.check()?;
        match unique.entry(run.run_accession.clone()) {
            std::collections::btree_map::Entry::Vacant(entry) => {
                entry.insert(run);
            }
            std::collections::btree_map::Entry::Occupied(mut entry) => {
                entry.get_mut().updated_at.clone_from(&run.updated_at);
                if entry.get() != &run {
                    bail!(
                        "conflicting metadata for overlapping run {}",
                        run.run_accession
                    );
                }
                entry.insert(run);
            }
        }
    }
    Ok((unique.into_values().collect(), unresolved, warnings))
}

pub(super) fn metadata_columns(runs: &[RunRecord]) -> Vec<String> {
    runs.iter()
        .flat_map(|run| run.metadata.keys())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .cloned()
        .collect()
}

/// Whether the current cohort has runs that this accession selects.
pub(super) fn has_runs_of(db: &Database, accession: &str) -> Result<bool> {
    let Some(cohort) = db.active_cohort()? else {
        return Ok(false);
    };
    for member in &cohort.members {
        let Some(run) = db.get_run_for_ingest(&member.run)? else {
            continue;
        };
        let selects = |value: &str| value.eq_ignore_ascii_case(accession);
        if selects(&run.run_accession)
            || selects(&run.study_accession)
            || run.source_study_accession.as_deref().is_some_and(selects)
            || run.sample_accession.as_deref().is_some_and(selects)
            || run.experiment_accession.as_deref().is_some_and(selects)
            || run.metadata.values().any(|value| selects(value))
        {
            return Ok(true);
        }
    }
    Ok(false)
}

pub(super) fn record_resolution(
    db: &Database,
    inputs: &[InputRecord],
    parameters: &ResolveParameters<'_>,
    warnings: &[String],
) -> Result<()> {
    db.append_event(
        "resolve",
        None,
        rnaa_storage::model::ResolvedProject::EVENT,
        json!({
            "inputs": inputs.iter().map(|input| input.input_id.clone()).collect::<Vec<_>>(),
            "run_count": parameters.samplesheet_rows,
            "cohort_id": parameters.cohort_id,
            "include_samples": parameters.include_samples,
            "exclude_samples": parameters.exclude_samples,
            "include_filters": parameters.include_filters,
            "exclude_filters": parameters.exclude_filters,
            "unresolved": parameters.unresolved,
            "warnings": warnings
        }),
    )
}

pub(super) fn write_resolve_manifest(
    path: &Path,
    project_id: &str,
    started_at: String,
    parameters: ResolveParameters<'_>,
    metadata: &Publication,
    measurement: &rnaa_runtime::metrics::Measurement,
    fence: &Fence<'_>,
) -> Result<()> {
    let envelope = StageManifest::completed("resolve", project_id, started_at);
    let mut manifest = StageManifest {
        parameters: serde_json::to_value(parameters)?,
        input_artifacts: metadata.sources.clone(),
        output_artifacts: vec![
            metadata.generated.clone(),
            metadata.merged.clone(),
            metadata.column_map.clone(),
        ],
        notes: vec![
            "Resolver response fields are preserved in run.metadata with an `ena_` prefix."
                .to_string(),
            "Canonical study_accession prefers secondary_study_accession when ENA provides one."
                .to_string(),
        ],
        ..envelope
    };
    manifest.set_execution_metrics(measurement)?;
    write_json_pretty_fenced(path, &manifest, None, fence)
}

#[derive(serde::Serialize)]
pub(super) struct ResolveParameters<'a> {
    pub(super) provider: &'static str,
    pub(super) archive_discovery: &'static str,
    pub(super) download_preference: rnaa_storage::config::DownloadPreference,
    pub(super) fields: &'a [String],
    pub(super) merge_strategy: MetadataMergeStrategy,
    pub(super) samplesheet_rows: usize,
    pub(super) cohort_id: &'a str,
    pub(super) include_samples: Vec<&'a String>,
    pub(super) exclude_samples: Vec<&'a String>,
    pub(super) include_filters: &'a [String],
    pub(super) exclude_filters: &'a [String],
    #[serde(skip_serializing_if = "<[_]>::is_empty")]
    pub(super) unresolved: &'a [UnresolvedInput],
}
