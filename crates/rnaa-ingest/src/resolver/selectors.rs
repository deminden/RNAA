use super::*;

#[derive(Debug, Default)]
pub(super) struct InputSelectors<'a> {
    pub(super) query_inputs: Vec<&'a InputRecord>,
    pub(super) include_samples: BTreeSet<String>,
    pub(super) exclude_samples: BTreeSet<String>,
    pub(super) include_filters_raw: Vec<String>,
    pub(super) exclude_filters_raw: Vec<String>,
}

pub(super) fn split_inputs(inputs: &[InputRecord]) -> InputSelectors<'_> {
    let mut query_inputs = Vec::new();
    let mut include_samples = BTreeSet::new();
    let mut exclude_samples = BTreeSet::new();
    let mut include_filters = Vec::new();
    let mut exclude_filters = Vec::new();
    for input in inputs {
        match input.input_type {
            InputType::SampleInclude => {
                include_samples.insert(normalize_sample_selector(&input.input_id));
            }
            InputType::SampleExclude => {
                exclude_samples.insert(normalize_sample_selector(&input.input_id));
            }
            InputType::FilterInclude => include_filters.push(input.input_id.clone()),
            InputType::FilterExclude => exclude_filters.push(input.input_id.clone()),
            _ => query_inputs.push(input),
        }
    }
    InputSelectors {
        query_inputs,
        include_samples,
        exclude_samples,
        include_filters_raw: include_filters,
        exclude_filters_raw: exclude_filters,
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum PredicateOp {
    Eq,
    Neq,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct FieldPredicate {
    field: String,
    op: PredicateOp,
    value: String,
}

impl FieldPredicate {
    pub(super) fn field(&self) -> &str {
        &self.field
    }
}

pub(super) fn parse_filter_predicates(raw: &[String]) -> Result<Vec<FieldPredicate>> {
    raw.iter()
        .map(|item| parse_filter_predicate(item))
        .collect()
}

fn parse_filter_predicate(spec: &str) -> Result<FieldPredicate> {
    let trimmed = spec.trim();
    if let Some((field, value)) = trimmed.split_once("!=") {
        return build_filter_predicate(field, PredicateOp::Neq, value, spec);
    }
    if let Some((field, value)) = trimmed.split_once('=') {
        return build_filter_predicate(field, PredicateOp::Eq, value, spec);
    }
    Err(Condition::InvalidInput.with_message(format!(
        "invalid filter predicate '{}'; expected 'field=value' or 'field!=value'",
        spec
    )))
}

fn build_filter_predicate(
    field: &str,
    op: PredicateOp,
    value: &str,
    original: &str,
) -> Result<FieldPredicate> {
    let field = field.trim().to_ascii_lowercase();
    let value = value.trim().to_ascii_lowercase();
    if field.is_empty() || value.is_empty() {
        return Err(Condition::InvalidInput.with_message(format!(
            "invalid filter predicate '{}'; field and value must be non-empty",
            original
        )));
    }
    Ok(FieldPredicate { field, op, value })
}

pub(super) fn filter_runs_by_selectors(
    runs: Vec<RunRecord>,
    include_samples: &BTreeSet<String>,
    exclude_samples: &BTreeSet<String>,
    include_filters: &[FieldPredicate],
    exclude_filters: &[FieldPredicate],
    fence: &Fence<'_>,
) -> Result<Vec<RunRecord>> {
    let mut selected = Vec::new();
    for run in runs {
        fence.check()?;
        let sample = run
            .sample_accession
            .as_deref()
            .map(normalize_sample_selector)
            .unwrap_or_default();
        if (include_samples.is_empty() || include_samples.contains(&sample))
            && (exclude_samples.is_empty() || !exclude_samples.contains(&sample))
            && include_filters
                .iter()
                .all(|predicate| run_matches_predicate(&run, predicate))
            && !exclude_filters
                .iter()
                .any(|predicate| run_matches_predicate(&run, predicate))
        {
            selected.push(run);
        }
    }
    Ok(selected)
}

pub(super) fn normalize_sample_selector(value: &str) -> String {
    value.trim().to_ascii_uppercase()
}

pub(super) fn run_matches_predicate(run: &RunRecord, predicate: &FieldPredicate) -> bool {
    let Some(field_value) = run_field_value(run, &predicate.field) else {
        return false;
    };
    let normalized = field_value.trim().to_ascii_lowercase();
    match predicate.op {
        PredicateOp::Eq => normalized == predicate.value,
        PredicateOp::Neq => normalized != predicate.value,
    }
}

pub(super) fn run_field_value<'a>(run: &'a RunRecord, field: &str) -> Option<&'a str> {
    match field {
        "run_accession" => Some(run.run_accession.as_str()),
        "sample_accession" => run.sample_accession.as_deref(),
        "study_accession" => Some(run.study_accession.as_str()),
        "source_study_accession" => run.source_study_accession.as_deref(),
        "experiment_accession" => run.experiment_accession.as_deref(),
        "library_layout" => Some(run.library_layout.as_str()),
        "instrument_platform" => run.instrument_platform.as_deref(),
        "instrument_model" => run.instrument_model.as_deref(),
        _ => metadata_value(run, field).or_else(|| metadata_value(run, &format!("ena_{field}"))),
    }
}

/// Predicates have lowercase names, but a column of a table can be `Condition`.
fn metadata_value<'a>(run: &'a RunRecord, field: &str) -> Option<&'a str> {
    let exact = run.metadata.get(field);
    exact
        .or_else(|| {
            let mut entries = run.metadata.iter();
            entries.find_map(|(name, value)| name.eq_ignore_ascii_case(field).then_some(value))
        })
        .map(String::as_str)
}

/// Fields of ENA that filters name and `known` lacks.
pub(super) fn missing_fields(
    predicates: &[FieldPredicate],
    known: &BTreeSet<String>,
) -> BTreeSet<String> {
    let names = predicates.iter().map(|predicate| {
        let field = &predicate.field;
        field.strip_prefix("ena_").unwrap_or(field).to_owned()
    });
    names
        .filter(|name| !known.contains(name) && !RUN_FIELDS.contains(&name.as_str()))
        .collect()
}

/// Fields that every run has a place for.
const RUN_FIELDS: [&str; 9] = [
    "run_accession",
    "sample_accession",
    "study_accession",
    "source_study_accession",
    "experiment_accession",
    "library_layout",
    "instrument_platform",
    "instrument_model",
    "primary_study_accession",
];

/// Tell the user, not only the log.
pub(super) fn warn(message: std::fmt::Arguments<'_>) {
    eprintln!("warning: {message}");
    tracing::warn!("{message}");
}

/// Refuse filters that name an unknown field, and return warnings about those without effect.
/// Otherwise a mistyped filter would look like one that worked.
pub(super) fn check_selectors(
    runs: &[RunRecord],
    selectors: &InputSelectors<'_>,
    include: &[FieldPredicate],
    exclude: &[FieldPredicate],
    known: &BTreeSet<String>,
) -> Result<Vec<String>> {
    let mut warnings = Vec::new();
    let total = runs
        .iter()
        .map(|run| &run.run_accession)
        .collect::<BTreeSet<_>>()
        .len();
    for (option, raw, predicates) in [
        ("--where", &selectors.include_filters_raw, include),
        ("--exclude-where", &selectors.exclude_filters_raw, exclude),
    ] {
        for (raw, predicate) in raw.iter().zip(predicates) {
            let mut values: BTreeMap<&str, BTreeSet<&str>> = BTreeMap::new();
            for run in runs {
                if let Some(value) = run_field_value(run, &predicate.field) {
                    values.entry(value).or_default().insert(&run.run_accession);
                }
            }
            if values.is_empty()
                && !missing_fields(std::slice::from_ref(predicate), known).is_empty()
            {
                return Err(Condition::InvalidInput.with_message(format_args!(
                    "{option} {raw:?}: there is no field {:?}. Fields of these runs: {}. A filter can use these, the columns of your metadata tables and the fields of ENA. `rnaa remove {option} {raw:?}` forgets this filter",
                    predicate.field,
                    field_names(runs)
                )));
            }
            if runs.iter().any(|run| run_matches_predicate(run, predicate)) {
                let with_value = values.values().flatten().collect::<BTreeSet<_>>().len();
                if with_value < total {
                    warnings.push(format!(
                        "{option} {raw:?}: {} of {total} runs have no value for this field, so they do not match",
                        total - with_value
                    ));
                }
                continue;
            }
            let found = if values.is_empty() {
                "none of them has a value for it".into()
            } else {
                format!("they have {}", common_values(&values))
            };
            let filter = effect::written(option, raw);
            let message = format!("{filter} matches none of {total} runs; {found}");
            if option == "--where" {
                return Err(Condition::InvalidInput.with_message(format_args!(
                    "{message}. `rnaa remove {option} {raw:?}` forgets this filter"
                )));
            }
            warnings.push(format!(
                "{message}. `rnaa remove {filter}` forgets this filter"
            ));
        }
    }
    let samples: BTreeSet<_> = runs
        .iter()
        .filter_map(|run| run.sample_accession.as_deref())
        .map(normalize_sample_selector)
        .collect();
    for (option, wanted) in [
        ("--include-sample", &selectors.include_samples),
        ("--exclude-sample", &selectors.exclude_samples),
    ] {
        for sample in wanted.difference(&samples) {
            warnings.push(format!(
                "{option} {sample}: none of {total} runs is from this sample. `rnaa remove {option} {sample}` forgets this filter"
            ));
        }
    }
    Ok(warnings)
}

/// The most common values and their numbers of runs.
pub(super) fn common_values(values: &BTreeMap<&str, BTreeSet<&str>>) -> String {
    const SHOWN: usize = 6;
    let mut counts: Vec<_> = values
        .iter()
        .map(|(value, runs)| (runs.len(), *value))
        .collect();
    counts.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(b.1)));
    let mut text = counts
        .iter()
        .take(SHOWN)
        .map(|(count, value)| {
            let short: String = value.chars().take(60).collect();
            format!("{short:?} ({count})")
        })
        .collect::<Vec<_>>()
        .join(", ");
    if counts.len() > SHOWN {
        text.push_str(&format!(" and {} more", counts.len() - SHOWN));
    }
    text
}

fn field_names(runs: &[RunRecord]) -> String {
    let names: BTreeSet<_> = runs
        .iter()
        .flat_map(|run| run.metadata.keys())
        .map(|name| name.strip_prefix("ena_").unwrap_or(name))
        .chain(RUN_FIELDS)
        .collect();
    names.into_iter().collect::<Vec<_>>().join(", ")
}
