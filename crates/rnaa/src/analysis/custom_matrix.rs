//! Admission and metadata for user-supplied correlation matrices.
use crate::analysis::inputs::{capture_filtered_samplesheet, write_corr_sample_plan};
use crate::context::ProjectCtx;
use crate::quality;
use anyhow::{Result, anyhow};
use rnaa_stages::corr::MetadataInputPlan;
use rnaa_storage::{
    Fence, ManifestArtifact, RunRecord,
    error::{Condition, tag},
};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::{Path, PathBuf},
};

pub(crate) struct CustomInputs {
    pub sheet: PathBuf,
    pub source: ManifestArtifact,
    pub runs: Vec<RunRecord>,
}

/// Byte limits admitted for the filtered metadata copy.
pub(crate) struct Limits {
    pub output_bytes: u64,
    pub memory_bytes: u64,
}

pub(crate) fn prepare_checked(
    ctx: ProjectCtx<'_>,
    runs: &[RunRecord],
    columns: &[String],
    staging: &Path,
    table: &MetadataInputPlan,
    limits: Limits,
    fence: &Fence<'_>,
) -> Result<CustomInputs> {
    let ProjectCtx { paths, db, config } = ctx;
    let Limits {
        output_bytes: maximum_output,
        memory_bytes: maximum_memory,
    } = limits;
    let mut runs = runs.to_vec();
    let column_set = columns.iter().map(String::as_str).collect::<BTreeSet<_>>();
    let metadata_source = table.source();
    let active = db
        .list_active_runs_for_progress()?
        .into_iter()
        .map(|run| run.run_accession)
        .collect::<BTreeSet<_>>();
    let invalid = |error| tag(error, Condition::InvalidInput);
    let mut known = BTreeMap::new();
    for (run, sample) in db.run_sample_identities()? {
        fence.check()?;
        if !column_set.contains(run.as_str()) && !column_set.contains(sample.id.as_str()) {
            continue;
        }
        if !active.contains(&run) {
            return Err(invalid(anyhow!(
                "custom matrix includes inactive run {run}"
            )));
        }
        if !quality::allowed(db, config, &run)? {
            return Err(invalid(anyhow!(
                "custom matrix includes QC-ineligible run {run}"
            )));
        }
        for alias in [&run, &sample.id] {
            if column_set.contains(alias.as_str())
                && let Some(previous) = known.insert(alias.clone(), sample.id.clone())
                && previous != sample.id
            {
                return Err(invalid(anyhow!(
                    "custom matrix identifier '{alias}' ambiguously names different biological samples"
                )));
            }
        }
    }
    let mut independent = BTreeSet::new();
    for column in columns {
        fence.check()?;
        if let Some(sample) = known.get(column)
            && !independent.insert(sample)
        {
            return Err(invalid(anyhow!(
                "custom matrix contains multiple columns for biological sample '{sample}'; pool technical runs before correlation"
            )));
        }
    }
    let sheet = if columns
        .iter()
        .all(|column| known.get(column).is_some_and(|sample| sample == column))
    {
        runs.retain(|run| {
            rnaa_storage::cohorts::BiologicalSample::for_run(run)
                .is_ok_and(|sample| column_set.contains(sample.id.as_str()))
        });
        let filtered = capture_filtered_samplesheet(
            table,
            &runs,
            staging,
            (maximum_output, maximum_memory),
            fence,
        )?;
        let sheet = staging.join("sample_metadata.tsv");
        write_corr_sample_plan(&filtered, config, &sheet, Some(maximum_output), fence)?;
        sheet
    } else {
        paths.samplesheet_path()
    };
    metadata_source.require_current(fence, "custom matrix metadata changed during preparation")?;
    Ok(CustomInputs {
        sheet,
        source: metadata_source.clone(),
        runs,
    })
}
