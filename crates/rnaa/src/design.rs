//! Judge the design and the contrasts from the sample table, before anything is fitted.
use crate::cli::LastStep;
use anyhow::{Context, Result, bail};
use rnaa_analysis::{
    design::{DesignFit, PreparedDesign, confounding},
    metadata::FrozenMetadata,
};
use rnaa_storage::{
    Database, Fence, ProjectConfig, ProjectPaths, config::Adjustment, model::ContrastSpec,
    state::RunState,
};
use std::collections::BTreeSet;

/// The model variables of the samples. An error means that the table lacks something.
/// `keep` selects runs; without it, the table counts as a whole.
fn read(
    paths: &ProjectPaths,
    formula: &str,
    config: &ProjectConfig,
    keep: Option<&BTreeSet<String>>,
) -> Result<FrozenMetadata> {
    let (headers, rows) = table(paths, formula, config, keep)?;
    FrozenMetadata::resolve(&headers, &rows, formula, &config.metadata)
}

type Table = (Vec<String>, Vec<Vec<String>>);

fn table(
    paths: &ProjectPaths,
    formula: &str,
    config: &ProjectConfig,
    keep: Option<&BTreeSet<String>>,
) -> Result<Table> {
    let mut sheet = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(paths.samplesheet_path())?;
    let headers: Vec<String> = sheet.headers()?.iter().map(str::to_owned).collect();
    let names = rnaa_analysis::metadata::variables(formula, &headers, &config.metadata)?;
    let mut rows = sheet
        .records()
        .map(|row| Ok(row?.iter().map(str::to_owned).collect()))
        .collect::<Result<Vec<Vec<String>>>>()?;
    if let Some(keep) = keep {
        let run = headers.iter().position(|header| header == "run_accession");
        let run = run.context("the sample table has no column run_accession")?;
        rows.retain(|row| keep.contains(&row[run]));
    }
    for name in names {
        let column = headers.iter().position(|header| *header == name);
        let value = |row: &&Vec<String>| {
            column
                .and_then(|column| row.get(column))
                .is_none_or(|value| value.trim().is_empty())
        };
        let empty = rows.iter().filter(value).count();
        if empty > 0 {
            bail!(
                "the design `{formula}` uses {name}, which has no value for {empty} of {} runs",
                rows.len()
            );
        }
    }
    Ok((headers, rows))
}

/// Everything that fitting checks before it reads counts: the rank, the remaining
/// degrees of freedom and the levels of the contrasts.
pub(crate) fn check_fit(
    paths: &ProjectPaths,
    config: &ProjectConfig,
    contrasts: &[ContrastSpec],
    keep: Option<&BTreeSet<String>>,
) -> Result<()> {
    let formula = &config.deseq2.design;
    let (headers, rows) = table(paths, formula, config, keep)?;
    let ids: Vec<String> = (1..=rows.len()).map(|row| row.to_string()).collect();
    let fence = Fence::never();
    let design = PreparedDesign::prepare(
        &headers,
        &rows,
        &ids,
        formula,
        &config.metadata,
        DesignFit::DifferentialExpression(contrasts),
        &fence,
    )?;
    match &config.deseq2.reduced_design {
        Some(reduced) => design.validate_likelihood_ratio(reduced, &fence),
        None => Ok(()),
    }
}

/// Why effects of an additive design cannot be told apart.
fn confounded(formula: &str, metadata: &FrozenMetadata) -> Option<String> {
    confounding::only_adds_columns(formula)
        .then(|| confounding::explain(metadata))
        .flatten()
}

fn check(paths: &ProjectPaths, formula: &str, config: &ProjectConfig) -> Result<()> {
    match confounded(formula, &read(paths, formula, config, None)?) {
        Some(why) => bail!("the design `{formula}` cannot be fitted: {why}"),
        None => Ok(()),
    }
}

/// The first model of the requested steps that cannot be fitted.
pub(crate) fn check_models(
    paths: &ProjectPaths,
    config: &ProjectConfig,
    until: LastStep,
) -> Result<()> {
    check(paths, &config.deseq2.design, config)?;
    if until == LastStep::Corr && config.corr.adjust == Adjustment::Residualize {
        check(paths, &config.corr.model, config)
            .context("corr.model, which correlation removes from the counts")?;
    }
    Ok(())
}

/// Refuse in seconds what would fail after hours of downloads and counting.
pub(crate) fn require(paths: &ProjectPaths, config: &ProjectConfig, until: LastStep) -> Result<()> {
    check_models(paths, config, until).context(
        "nothing was downloaded or counted, because a later step would fail. Correct the table with `rnaa add --metadata`, change the model in rnaa.toml, or count the runs without analysis: `rnaa run --until quant`",
    )
}

/// Say before a long download that the design of `rnaa.toml` cannot be fitted to
/// the samples. A table that is not complete yet is no reason for a warning.
pub(crate) fn warn(paths: &ProjectPaths, config: &ProjectConfig) {
    if let Some(problem) = problem(paths, config) {
        eprintln!("warning: {problem}");
    }
}

pub(crate) fn problem(paths: &ProjectPaths, config: &ProjectConfig) -> Option<String> {
    let formula = &config.deseq2.design;
    let why = confounded(formula, &read(paths, formula, config, None).ok()?)?;
    Some(format!(
        "`rnaa deseq2` cannot fit the design `{formula}`: {why}"
    ))
}

pub(crate) fn counted_runs(db: &Database) -> Result<BTreeSet<String>> {
    let runs = db.list_active_runs_for_progress()?.into_iter();
    Ok(runs
        .filter(|run| run.state == RunState::QuantDone)
        .map(|run| run.run_accession)
        .collect())
}

/// The variables of these runs, if the table is complete.
pub(crate) fn variables(
    paths: &ProjectPaths,
    config: &ProjectConfig,
    keep: Option<&BTreeSet<String>>,
) -> Option<FrozenMetadata> {
    read(paths, &config.deseq2.design, config, keep).ok()
}

/// Contrasts of levels that no batch joins: valid, but less certain than they look.
pub(crate) fn contrast_notes(
    metadata: &Option<FrozenMetadata>,
    contrasts: &[ContrastSpec],
) -> Vec<String> {
    let Some(metadata) = metadata else {
        return Vec::new();
    };
    contrasts
        .iter()
        .filter_map(|contrast| {
            let levels = [contrast.level_a.as_str(), contrast.level_b.as_str()];
            let why = confounding::indirect(metadata, &contrast.factor, levels)?;
            Some(format!(
                "{} {} against {} is an indirect comparison: {why}",
                contrast.factor, levels[0], levels[1]
            ))
        })
        .collect()
}

/// `. condition has 3 levels: a (2 runs), ...` for each factor of the design.
pub(crate) fn list_levels(metadata: &Option<FrozenMetadata>) -> String {
    const NAMED: usize = 8;
    let factors = metadata.iter().flat_map(confounding::levels);
    factors
        .map(|(name, levels)| {
            let mut named: Vec<_> = levels
                .iter()
                .take(NAMED)
                .map(|(level, runs)| format!("{level} ({runs})"))
                .collect();
            if levels.len() > NAMED {
                named.push("...".into());
            }
            format!(
                ". {name} has {} level(s) with these numbers of runs: {}",
                levels.len(),
                named.join(", ")
            )
        })
        .collect()
}
