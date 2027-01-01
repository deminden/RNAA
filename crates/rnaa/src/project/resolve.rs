//! Looking up the runs of the project.
use super::*;
use crate::cli::ResolveArgs;
use rnaa_ingest::resolver::{EnaResolver, Reuse};

pub(crate) fn cmd_resolve(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    args: ResolveArgs,
) -> Result<()> {
    let unresolved = resolve_runs(paths, db, config, args)?;
    crate::design::warn(paths, config);
    crate::assay::warn(db, config);
    crate::failures::with_unresolved(Ok(()), unresolved)
}

/// Resolve the project. Accessions that cannot be used are returned as the error to
/// end the command with; the others can go on.
pub(crate) fn resolve_runs(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    args: ResolveArgs,
) -> Result<Option<crate::failures::RunFailures>> {
    let before = db.active_cohort()?;
    tables::follow(paths, db)?;
    let reuse = match (args.force, args.by_run) {
        (true, _) => Reuse::Nothing,
        (false, true) => Reuse::All,
        (false, false) => Reuse::Runs,
    };
    let resolver = EnaResolver::new(config.resolver.fields.clone())?
        .with_metadata_conflicts(args.metadata_conflicts)
        .with_earlier_answers(reuse);
    // Beside a command that downloads or counts, its settings hold: with others, the
    // runs that it works on would get other sources.
    let at_work;
    let config = if rnaa_storage::jobs::ingest_session(db)?.is_some() {
        db.set_project_config(config)?;
        config
    } else {
        at_work = db.catalog_config()?;
        &at_work
    };
    let known = args.known.as_deref().map(rnaa_ingest::resolver::read_known);
    let known = known.transpose()?;
    let mut attempts = 1..5;
    let resolved = loop {
        let resolved = match &known {
            Some(known) => resolver.adopt_runs(db, paths, config, known),
            None => resolver.resolve_project(db, paths, config),
        };
        match resolved {
            // Something was added in the meantime, so the answer is incomplete.
            Err(error)
                if attempts.next().is_some()
                    && rnaa_storage::error::condition(&error)
                        == Some(rnaa_storage::error::Condition::InputChanged) =>
            {
                tracing::info!("{error:#}; resolving again");
            }
            resolved => break resolved?,
        }
    };
    println!("resolved_runs\t{}", resolved.runs.len());
    println!("samplesheet\t{}", paths.samplesheet_path().display());
    if let Some(before) = before {
        note_changed_runs(&before, &resolved.runs);
    }
    Ok(crate::failures::report_unresolved(config, &resolved))
}

/// Say when runs left or joined the project: a filter on a column of a metadata
/// table can do that without a word about it.
fn note_changed_runs(
    before: &rnaa_storage::cohorts::ActiveCohort,
    runs: &[rnaa_storage::RunRecord],
) {
    use std::collections::BTreeSet;
    let before: BTreeSet<&str> = before.members.iter().map(|run| run.run.as_str()).collect();
    let now: BTreeSet<&str> = runs.iter().map(|run| run.run_accession.as_str()).collect();
    let list = |runs: Vec<&str>| {
        let more = if runs.len() > 5 { ", ..." } else { "" };
        let shown = &runs[..runs.len().min(5)];
        format!("{} ({}{more})", runs.len(), shown.join(", "))
    };
    let changes: Vec<String> = [
        ("left", before.difference(&now)),
        ("joined", now.difference(&before)),
    ]
    .into_iter()
    .filter_map(|(what, runs)| {
        let runs: Vec<&str> = runs.copied().collect();
        (!runs.is_empty()).then(|| format!("{what}: {}", list(runs)))
    })
    .collect();
    if !changes.is_empty() {
        eprintln!(
            "note: the project has {} run(s) now and had {} before; {}. Accessions, filters and metadata tables decide this; `rnaa remove` lists them",
            now.len(),
            before.len(),
            changes.join("; ")
        );
    }
}
