//! Checks of filters before they are added, and help for names that are not inputs.
use crate::cli::AddArgs;
use anyhow::Result;
use rnaa_ingest::resolver::{excluded_run, excluding_run, without_effect};
use rnaa_storage::{
    Database,
    error::Condition,
    model::{InputRecord, InputType},
};

/// The filters of an `rnaa add`, as the project keeps them.
pub(super) fn of(args: &AddArgs) -> Vec<(InputType, String)> {
    let runs = args.exclude_runs.iter().map(|run| excluding_run(run));
    let mut filters: Vec<_> = runs
        .map(|filter| (InputType::FilterExclude, filter))
        .collect();
    for (values, kind) in [
        (&args.include_samples, InputType::SampleInclude),
        (&args.exclude_samples, InputType::SampleExclude),
        (&args.where_predicates, InputType::FilterInclude),
        (&args.exclude_where_predicates, InputType::FilterExclude),
    ] {
        filters.extend(values.iter().map(|value| (kind, value.clone())));
    }
    filters
}

/// Refuse filters that change nothing: a mistyped one would stay in the project, with a
/// warning at each resolution. `adds_runs` says that this command brings other runs or
/// tables, for which the filters can be meant.
pub(super) fn check(db: &Database, filters: &[(InputType, String)], adds_runs: bool) -> Result<()> {
    for (kind, value) in filters {
        let option = match kind {
            InputType::SampleInclude => "--include-sample",
            InputType::SampleExclude => "--exclude-sample",
            _ => continue,
        };
        if matches!(InputType::from_accession(value.trim()), Ok(InputType::Run)) {
            let instead = match kind {
                InputType::SampleExclude => format!("`--exclude-run {value}` leaves it out"),
                _ => "runs are added by accession, and this option takes samples".into(),
            };
            return Err(refused(&format!(
                "{option} {value}: this is the accession of a run; {instead}"
            )));
        }
    }
    if adds_runs {
        return Ok(());
    }
    let idle = without_effect(db, filters)?;
    if idle.is_empty() {
        return Ok(());
    }
    Err(refused(&idle.join("; ")))
}

fn refused(why: &str) -> anyhow::Error {
    Condition::InvalidInput.with_message(format_args!(
        "{why}. Nothing was added; `--force` adds it all the same"
    ))
}

/// Why a name that was not added cannot be removed, if the project knows it.
pub(super) fn known_otherwise(db: &Database, inputs: &[InputRecord], name: &str) -> Option<String> {
    let is = |value: &str| value.eq_ignore_ascii_case(name.trim());
    let left_out = inputs
        .iter()
        .filter(|input| input.input_type == InputType::FilterExclude)
        .find_map(|input| excluded_run(&input.input_id).filter(|run| is(run)));
    if let Some(run) = left_out {
        return Some(format!(
            "{run} is already left out of this project. `rnaa remove --exclude-run {run}` takes it back"
        ));
    }
    let cohort = db.active_cohort().ok().flatten()?;
    if let Some(member) = cohort.members.iter().find(|member| is(&member.run)) {
        let run = &member.run;
        return Some(format!(
            "{run} is a run of this project, but it was not added by this name: it came with another accession or a table. To leave it out: `rnaa add --exclude-run {run}`"
        ));
    }
    let runs = db.list_active_runs_for_progress().ok()?;
    let mut samples = runs
        .iter()
        .filter_map(|run| run.sample_accession.as_deref());
    let sample = samples.find(|sample| is(sample))?;
    Some(format!(
        "{sample} is a sample of this project, but it was not added by this name: its runs came with another accession or a table. To leave it out: `rnaa add --exclude-sample {sample}`"
    ))
}
