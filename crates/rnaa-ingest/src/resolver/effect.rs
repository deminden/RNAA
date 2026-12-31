//! Filters that would change nothing, found before they become part of a project.
use super::{
    selectors::{common_values, normalize_sample_selector, run_field_value, run_matches_predicate},
    *,
};
use rnaa_storage::cohorts::CohortSnapshot;

const RUN_FIELD: &str = "run_accession";

/// The filter that leaves out one run. Earlier versions of RNAA know it too.
pub fn excluding_run(run: &str) -> String {
    format!("{RUN_FIELD}={}", run.trim())
}

/// The run that a filter of [`excluding_run`] leaves out.
pub fn excluded_run(filter: &str) -> Option<&str> {
    let (field, run) = filter.split_once('=')?;
    (field.trim().eq_ignore_ascii_case(RUN_FIELD)).then_some(run.trim())
}

/// How a filter is written on the command line.
pub(super) fn written(option: &str, filter: &str) -> String {
    match excluded_run(filter) {
        Some(run) if option == "--exclude-where" => format!("--exclude-run {run}"),
        _ => format!("{option} {filter:?}"),
    }
}

/// Say which of these new filters match no run of the project. Filters that cannot be judged
/// yet are not named: before the first resolution, after other changes of the selection, or
/// for a field that no run has, because ENA can still know it.
pub fn without_effect(db: &Database, filters: &[(InputType, String)]) -> Result<Vec<String>> {
    let known = db.list_inputs()?;
    let is_known = |kind: InputType, value: &str| {
        let mut inputs = known.iter();
        inputs.any(|input| input.input_type == kind && input.input_id.eq_ignore_ascii_case(value))
    };
    let new: Vec<_> = filters
        .iter()
        .filter(|(kind, value)| !is_known(*kind, value))
        .collect();
    if new.is_empty() || db.active_cohort()?.is_none() {
        return Ok(Vec::new());
    }
    let runs = match CohortSnapshot::capture(db) {
        Ok((_, runs)) => runs,
        Err(error) if rnaa_storage::error::condition(&error) == Some(Condition::InputChanged) => {
            return Ok(Vec::new());
        }
        Err(error) => return Err(error),
    };
    // With another --include-sample, a sample can be absent because of that one.
    let includes = known
        .iter()
        .any(|input| input.input_type == InputType::SampleInclude);
    let total = runs.len();
    let mut idle = Vec::new();
    for (kind, value) in new {
        let option = match kind {
            InputType::SampleInclude if includes => continue,
            InputType::SampleInclude => "--include-sample",
            InputType::SampleExclude => "--exclude-sample",
            InputType::FilterInclude => "--where",
            InputType::FilterExclude => "--exclude-where",
            _ => continue,
        };
        if matches!(kind, InputType::SampleInclude | InputType::SampleExclude) {
            let wanted = normalize_sample_selector(value);
            let mut samples = runs
                .iter()
                .filter_map(|run| run.sample_accession.as_deref());
            if !samples.any(|sample| normalize_sample_selector(sample) == wanted) {
                idle.push(format!(
                    "{option} {value}: none of the {total} runs is from this sample"
                ));
            }
            continue;
        }
        let predicates = parse_filter_predicates(std::slice::from_ref(value))?;
        let predicate = &predicates[0];
        if runs.iter().any(|run| run_matches_predicate(run, predicate)) {
            continue;
        }
        if *kind == InputType::FilterExclude && excluded_run(value).is_some() {
            idle.push(format!(
                "{}: the project has {total} runs, but not this one",
                written(option, value)
            ));
            continue;
        }
        let mut values: BTreeMap<&str, BTreeSet<&str>> = BTreeMap::new();
        for run in &runs {
            if let Some(value) = run_field_value(run, predicate.field()) {
                values.entry(value).or_default().insert(&run.run_accession);
            }
        }
        if !values.is_empty() {
            idle.push(format!(
                "{option} {value:?} matches none of the {total} runs; they have {}",
                common_values(&values)
            ));
        }
    }
    Ok(idle)
}
