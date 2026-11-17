//! Admission and metadata for user-supplied correlation matrices.
use crate::analysis::inputs::write_filtered_deseq2_samplesheet_planned;
use crate::context::StageCtx;
use crate::quality;
use anyhow::{Result, bail};
use rnaa_core::{ManifestArtifact, RunRecord};
use rnaa_stages::corr::MetadataInputPlan;
use std::path::{Path, PathBuf};

pub(crate) struct CustomInputs {
    pub sheet: PathBuf,
    pub source: ManifestArtifact,
    pub runs: Vec<RunRecord>,
}

pub(crate) fn prepare(
    ctx: StageCtx<'_>,
    runs: &[RunRecord],
    columns: &[String],
    staging: &Path,
) -> Result<CustomInputs> {
    let check = || ctx.check();
    let table = MetadataInputPlan::capture_checked(&ctx.paths.samplesheet_path(), None, &check)?;
    prepare_checked(
        ctx,
        runs,
        columns,
        staging,
        &table,
        Limits {
            output_bytes: u64::MAX,
            memory_bytes: u64::MAX,
        },
    )
}

/// Byte limits admitted for the filtered metadata copy.
pub(super) struct Limits {
    pub output_bytes: u64,
    pub memory_bytes: u64,
}

pub(super) fn prepare_checked(
    ctx: StageCtx<'_>,
    runs: &[RunRecord],
    columns: &[String],
    staging: &Path,
    table: &MetadataInputPlan,
    limits: Limits,
) -> Result<CustomInputs> {
    let StageCtx { paths, db, config } = ctx;
    let Limits {
        output_bytes: maximum_output,
        memory_bytes: maximum_memory,
    } = limits;
    let check = || db.check_job();
    let mut runs = runs.to_vec();
    let column_set = columns
        .iter()
        .map(String::as_str)
        .collect::<std::collections::BTreeSet<_>>();
    let mut metadata_source = table.source().clone();
    let mut custom_metadata = None;
    let active = db
        .list_active_runs()?
        .into_iter()
        .map(|run| run.run_accession)
        .collect::<std::collections::BTreeSet<_>>();
    let mut known = std::collections::BTreeMap::new();
    for run in db.list_runs()? {
        check()?;
        let sample = rnaa_core::cohorts::BiologicalSample::for_run(&run)?;
        let included = column_set.contains(run.run_accession.as_str())
            || column_set.contains(sample.id.as_str());
        if included && !active.contains(&run.run_accession) {
            bail!("custom matrix includes inactive run {}", run.run_accession);
        }
        if included && !quality::allowed(db, config, &run.run_accession)? {
            bail!(
                "custom matrix includes QC-ineligible run {}",
                run.run_accession
            );
        }
        if included {
            for alias in [&run.run_accession, &sample.id] {
                if column_set.contains(alias.as_str())
                    && let Some(previous) = known.insert(alias.clone(), sample.id.clone())
                    && previous != sample.id
                {
                    bail!(
                        "custom matrix identifier '{alias}' ambiguously names different biological samples"
                    );
                }
            }
        }
    }
    let mut independent = std::collections::BTreeSet::new();
    for column in columns {
        check()?;
        if let Some(sample) = known.get(column)
            && !independent.insert(sample)
        {
            bail!(
                "custom matrix contains multiple columns for biological sample '{sample}'; pool technical runs before correlation"
            );
        }
    }
    if columns
        .iter()
        .all(|column| known.get(column).is_some_and(|sample| sample == column))
    {
        runs.retain(|run| {
            rnaa_core::cohorts::BiologicalSample::for_run(run)
                .is_ok_and(|sample| column_set.contains(sample.id.as_str()))
        });
        let filtered = staging.join("samplesheet_quantified.tsv");
        metadata_source = write_filtered_deseq2_samplesheet_planned(
            table,
            &runs,
            &filtered,
            maximum_output,
            &check,
        )?;
        let filtered = MetadataInputPlan::capture_checked(&filtered, Some(maximum_output), &check)?;
        if filtered.memory_bytes() > maximum_memory {
            bail!("custom matrix metadata exceeds its admitted decoded-memory allowance");
        }
        let plan = filtered.sample_plan_checked(
            if config.corr.adjust == "none" {
                "~ 1"
            } else {
                &config.corr.model
            },
            &[],
            &config.metadata,
            &check,
        )?;
        let sheet = staging.join("sample_metadata.tsv");
        let remaining = maximum_output
            .checked_sub(filtered.source().bytes)
            .ok_or_else(|| anyhow::anyhow!("metadata output exceeded its admitted byte limit"))?;
        plan.write_sheet_checked(&sheet, Some(remaining), &check)?;
        custom_metadata = Some(sheet);
    }
    if !metadata_source.matches_file_checked(&check)? {
        bail!("custom matrix metadata changed during preparation");
    }
    Ok(CustomInputs {
        sheet: custom_metadata.unwrap_or_else(|| paths.samplesheet_path()),
        source: metadata_source,
        runs,
    })
}
