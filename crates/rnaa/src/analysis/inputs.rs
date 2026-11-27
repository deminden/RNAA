//! Analysis input admission, metadata snapshots and design checks.
use crate::context::{ProjectCtx, StageCtx};
use crate::ingest::quant::{CountInspection, count_validation_failure};
use anyhow::Context;
use anyhow::{Result, bail};
use rnaa_stages::corr::MetadataInputPlan;
use rnaa_stages::matrix_io::MatrixReadAdmission;
use rnaa_storage::config::ProjectConfig;
use rnaa_storage::model::RunRecord;
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::state::RunState;
use rnaa_storage::{
    Database, Fence, ManifestArtifact, ReferenceBundle,
    error::Condition,
    references::ReferenceSelection,
    resources::{ResourceRequest, ResourceReservation},
    samplesheet::RunSheet,
};
use serde_json::json;
use std::path::{Path, PathBuf};

/// A previous stage can leave allocator pages resident above the cold process
/// allowance. Preserve inspection headroom after accounting for those pages.
pub(super) fn admission_process_overhead() -> u64 {
    let retained = rnaa_storage::generations::GenerationMetadataPlan::retained_process_memory(0);
    retained.saturating_add(u64::from(retained > 0) * 16 * 1024 * 1024)
}

/// Size the effective configuration shared by correlation's admission phases.
#[derive(Clone, Copy)]
pub(super) struct CorrelationConfigSize {
    pub encoded: u64,
    pub memory: u64,
}

impl CorrelationConfigSize {
    pub fn capture(config: &ProjectConfig, fence: &Fence<'_>) -> Result<Self> {
        let encoded = rnaa_storage::util::json_size_checked(config, fence)?;
        let memory = encoded
            .checked_mul(128)
            .context("correlation configuration estimate overflow")?;
        Ok(Self { encoded, memory })
    }

    pub fn inspection_request(
        self,
        matrix_memory: u64,
        resident_bytes: u64,
    ) -> Result<ResourceRequest> {
        let memory = self
            .memory
            .checked_add(matrix_memory)
            .and_then(|memory| memory.checked_add(resident_bytes))
            .context("correlation inspection estimate overflow")?;
        Ok(ResourceRequest::compute(1, memory))
    }
}

/// Authenticate exactly the observed bytes while the inspection claim is held.
pub(super) fn admit_matrix_inspection(
    ctx: StageCtx<'_>,
    matrix: MatrixReadAdmission,
    phase: &str,
    kind: &str,
    extra_memory: u64,
    overflow: &'static str,
) -> Result<(ResourceReservation, ManifestArtifact)> {
    let mut request = matrix.request();
    request.memory_bytes = request
        .memory_bytes
        .checked_add(extra_memory)
        .context(overflow)?;
    let inspection = ctx.resources.reserve(phase, request, ctx.fence)?;
    Ok((inspection, matrix.snapshot_checked(kind, ctx.fence)?))
}

pub(super) fn quantified_runs(db: &Database) -> Result<Vec<RunRecord>> {
    let mut runs = db.list_active_runs_for_progress()?;
    runs.retain(|run| rnaa_storage::eligibility::quantified(run.state));
    Ok(runs)
}

pub(super) fn validate_deseq2_quant_inputs<'a>(
    project: ProjectCtx<'_>,
    reference: (&ReferenceBundle, &ReferenceSelection),
    runs: impl Iterator<Item = &'a str>,
) -> Result<Vec<&'a str>> {
    let db = project.db;
    let mut valid = Vec::new();
    let fence = &db.job_fence();
    for accession in runs {
        let accepted = db
            .with_idle_run(accession, |db| {
                let Some(run) = db.get_run_for_ingest(accession)? else {
                    return Ok(false);
                };
                if !rnaa_storage::eligibility::quantified(run.state) {
                    return Ok(false);
                }
                validate_quant_run(ProjectCtx { db, ..project }, reference, &run, fence)
            })?
            .ok_or_else(|| {
                anyhow::anyhow!("run {accession} is busy; retry analysis after its worker finishes")
            })?;
        if accepted {
            valid.push(accession);
        }
    }
    Ok(valid)
}
fn validate_quant_run(
    project: ProjectCtx<'_>,
    reference: (&ReferenceBundle, &ReferenceSelection),
    run: &RunRecord,
    fence: &Fence<'_>,
) -> Result<bool> {
    let ProjectCtx { db, config, .. } = project;
    // Report corruption affects admission, not the validity of completed counts.
    // The cohort snapshot below records the blocked decision independently.
    if !rnaa_storage::eligibility::assess(db, config, &run.run_accession, fence)?
        .descriptor
        .eligible()
    {
        return Ok(false);
    }

    let Some(reason) = count_validation_failure(
        project,
        reference,
        run,
        CountInspection::AnalysisAdmission,
        fence,
    )?
    else {
        return Ok(true);
    };
    invalidate_quant_input(db, &run.run_accession, reason)?;
    Ok(false)
}

fn invalidate_quant_input(db: &Database, run: &str, message: &str) -> Result<()> {
    db.atomic(|db| {
        db.set_run_state(run, RunState::QuantFailed, Some(message))?;
        db.invalidate_analysis(rnaa_storage::AnalysisInvalidation::Existing, message)?;
        db.append_event(
            "deseq2",
            Some(run),
            "run excluded from DE due to invalid quant outputs",
            json!({"error":message,"error_condition":rnaa_storage::error::Condition::InputChanged}),
        )
    })
}

pub(crate) fn write_filtered_deseq2_samplesheet_checked(
    paths: &ProjectPaths,
    runs: &[RunRecord],
    output_path: &Path,
    admitted_bytes: Option<u64>,
    fence: &Fence<'_>,
) -> Result<(ManifestArtifact, MetadataInputPlan)> {
    let (source, table) = rnaa_storage::ManifestArtifact::snapshot_parsed_checked(
        "SAMPLESHEET_SOURCE",
        &paths.samplesheet_path(),
        admitted_bytes,
        fence,
        |input| RunSheet::from_reader(input, fence),
    )?;
    let filtered = write_filtered_metadata(table, runs, &source, output_path, None, fence)?;
    Ok((source, filtered))
}

pub(super) fn capture_filtered_samplesheet(
    plan: &MetadataInputPlan,
    runs: &[RunRecord],
    staging: &Path,
    (output_bytes, memory_bytes): (u64, u64),
    fence: &Fence<'_>,
) -> Result<MetadataInputPlan> {
    let path = staging.join("samplesheet_quantified.tsv");
    let table = plan.with_reader_checked(fence, |reader| RunSheet::from_reader(reader, fence))?;
    let filtered =
        write_filtered_metadata(table, runs, plan.source(), &path, Some(output_bytes), fence)?;
    if filtered.memory_bytes() > memory_bytes {
        return Err(Condition::ResourceRefused.with_message(
            "filtered sample metadata exceeds its admitted decoded-memory allowance",
        ));
    }
    Ok(filtered)
}

pub(super) fn write_corr_sample_plan(
    filtered: &MetadataInputPlan,
    config: &ProjectConfig,
    staging: &Path,
    output_bytes: u64,
    fence: &Fence<'_>,
) -> Result<PathBuf> {
    let model = if config.corr.adjust == rnaa_storage::config::Adjustment::None {
        "~ 1"
    } else {
        &config.corr.model
    };
    let plan = filtered.sample_plan_checked(model, &[], &config.metadata, fence)?;
    let sheet = staging.join("sample_metadata.tsv");
    let remaining = output_bytes
        .checked_sub(filtered.source().bytes)
        .context("metadata output exceeded its admitted byte limit")?;
    plan.write_sheet_checked(&sheet, Some(remaining), fence)?;
    Ok(sheet)
}

fn write_filtered_metadata(
    table: RunSheet,
    runs: &[RunRecord],
    source: &rnaa_storage::ManifestArtifact,
    output_path: &Path,
    maximum: Option<u64>,
    fence: &Fence<'_>,
) -> Result<MetadataInputPlan> {
    MetadataInputPlan::publish_table(output_path, maximum, fence, |output| {
        table.write_selected(runs, output, fence)?;
        if !source.matches_file_checked(fence)? {
            bail!("samplesheet changed while capturing analysis metadata; retry analysis");
        }
        Ok(())
    })
}

pub(crate) fn bind_metadata<P>(
    request: &mut rnaa_stages::analysis_request::AnalysisRequest<P>,
    source: &rnaa_storage::ManifestArtifact,
) {
    request.inputs.push(source.clone());
    request.observe_input(source.clone());
}

pub(crate) fn freeze_metadata_source_checked<P>(
    request: &mut rnaa_stages::analysis_request::AnalysisRequest<P>,
    source: &rnaa_storage::ManifestArtifact,
    root: &Path,
    fence: &Fence<'_>,
) -> Result<()> {
    let dir = root.join("metadata_source");
    std::fs::create_dir_all(&dir)?;
    let target = dir.join(
        Path::new(&source.path)
            .file_name()
            .context("metadata source has no file name")?,
    );
    request.copy_input_checked("SAMPLESHEET_SOURCE", &target, fence)?;
    request.verify_inputs(fence)
}

pub(crate) fn read_samplesheet_header(path: &Path) -> Result<Vec<String>> {
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(path)
        .with_context(|| format!("failed to read samplesheet {}", path.display()))?;
    let headers = reader
        .headers()
        .with_context(|| format!("failed to parse samplesheet header {}", path.display()))?;
    Ok(headers.iter().map(ToString::to_string).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn strict_metadata_rejects_growth_after_size_admission_before_output() -> Result<()> {
        let root = tempfile::tempdir()?;
        let paths = ProjectPaths::new(root.path());
        paths.ensure_layout()?;
        let original = "run_accession\tcondition\nR1\tA\n";
        std::fs::write(paths.samplesheet_path(), original)?;
        let output = root.path().join("filtered.tsv");
        std::fs::write(paths.samplesheet_path(), format!("{original}R2\tB\n"))?;
        let error = write_filtered_deseq2_samplesheet_checked(
            &paths,
            &[],
            &output,
            Some(original.len() as u64),
            &Fence::never(),
        )
        .unwrap_err();
        assert_eq!(
            rnaa_storage::error::condition(&error),
            Some(rnaa_storage::error::Condition::InputChanged)
        );
        assert!(!output.exists());
        Ok(())
    }
}
