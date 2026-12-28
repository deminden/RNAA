//! Analysis input admission, metadata snapshots and design checks.
use crate::context::{ProjectCtx, StageCtx};
use crate::ingest::quant::{CountInspection, count_validation_failure};
use anyhow::Context;
use anyhow::{Result, bail};
use rnaa_ingest::quant::QuantSettings;
use rnaa_stages::corr::MetadataInputPlan;
use rnaa_stages::matrix_io::MatrixReadAdmission;
use rnaa_storage::config::ProjectConfig;
use rnaa_storage::generations::OutputGroup;
use rnaa_storage::model::RunRecord;
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::state::RunState;
use rnaa_storage::{
    Database, Fence, ManifestArtifact,
    error::Condition,
    references::ReferenceSelection,
    resources::{ResourceRequest, ResourceReservation},
    samplesheet::RunSheet,
};
use serde_json::json;
use std::path::Path;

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
    runs.retain(|run| run.state == RunState::QuantDone);
    Ok(runs)
}

/// How many runs were counted with other settings than `config` has, and which.
fn count_setting_differences(
    db: &Database,
    config: &ProjectConfig,
    runs: &[RunRecord],
) -> Result<(
    usize,
    std::collections::BTreeSet<rnaa_ingest::quant::SettingDifference>,
)> {
    let mut differences = std::collections::BTreeSet::new();
    let mut differing = 0;
    for run in runs {
        let Some(head) = db.generation_head(OutputGroup::Quant, &run.run_accession)? else {
            continue;
        };
        let Some(request) = db.scientific_request(&head.request_sha256)? else {
            continue;
        };
        let Ok(settings) = serde_json::from_value::<QuantSettings>(request.parameters) else {
            continue;
        };
        let mut found = settings.differences(config);
        let configured = config.download.prefer;
        if let Some(used) = rnaa_ingest::download::other_preference(db, run, configured)? {
            let name = |value| serde_json::to_string(&value).unwrap_or_default();
            found.push(rnaa_ingest::quant::SettingDifference {
                key: "download.prefer",
                counts: name(used),
                config: name(configured),
            });
        }
        differing += usize::from(!found.is_empty());
        differences.extend(found);
    }
    Ok((differing, differences))
}

fn as_toml(
    differences: &std::collections::BTreeSet<rnaa_ingest::quant::SettingDifference>,
) -> String {
    differences
        .iter()
        .map(|setting| format!("{} = {}", setting.key, setting.counts))
        .collect::<Vec<_>>()
        .join(", ")
}

/// Options hold for one command, but the analysis compares counts with
/// `rnaa.toml`. Say so after counting and not when the analysis refuses them.
pub(crate) fn note_count_settings(db: &Database, saved: &ProjectConfig) -> Result<()> {
    let (_, differences) = count_setting_differences(db, saved, &quantified_runs(db)?)?;
    if !differences.is_empty() {
        eprintln!(
            "note: to analyse these counts with `rnaa deseq2`, set {} in rnaa.toml",
            as_toml(&differences)
        );
    }
    Ok(())
}

/// Refuse to analyse when every run was counted with other settings than those
/// in `rnaa.toml`, for example with options given only on the command line.
pub(super) fn require_count_settings(
    db: &Database,
    config: &ProjectConfig,
    runs: &[RunRecord],
    stage: &str,
) -> Result<()> {
    let (differing, differences) = count_setting_differences(db, config, runs)?;
    if differing == 0 {
        return Ok(());
    }
    let list = differences
        .iter()
        .map(|setting| {
            format!(
                "{}: counts {}, rnaa.toml {}",
                setting.key, setting.counts, setting.config
            )
        })
        .collect::<Vec<_>>()
        .join("; ");
    if differing < runs.len() {
        eprintln!(
            "warning: {stage} leaves out {differing} of {} runs, whose counts were made with other settings ({list}); run `rnaa quant` to update them",
            runs.len()
        );
        return Ok(());
    }
    let settings = as_toml(&differences);
    Err(Condition::InvalidConfiguration.with_message(format_args!(
        "the counts were made with other settings than rnaa.toml has ({list}). To use these counts, set {settings} in rnaa.toml and repeat {stage}. To replace them, run `rnaa quant`"
    )))
}

pub(super) enum CountQc {
    VerifiedUnderRunLock,
    Recheck,
}

/// Verify counts while their writer is excluded. Count damage demotes the run.
pub(super) fn validate_deseq2_quant_input(
    project: ProjectCtx<'_>,
    reference: &ReferenceSelection,
    accession: &str,
    qc: CountQc,
    fence: &Fence<'_>,
) -> Result<bool> {
    let db = project.db;
    let Some(run) = db.get_run_for_ingest(accession)? else {
        return Ok(false);
    };
    if run.state != RunState::QuantDone {
        return Ok(false);
    }
    if matches!(qc, CountQc::Recheck)
        && !rnaa_storage::eligibility::assess(db, project.config, accession, fence)?
            .descriptor
            .eligible()
    {
        return Ok(false);
    }

    let Some(reason) = count_validation_failure(
        project,
        reference,
        &run,
        CountInspection::AnalysisAdmission,
        fence,
    )?
    else {
        return Ok(true);
    };
    invalidate_quant_input(db, accession, reason)?;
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

pub(crate) fn write_corr_sample_plan(
    filtered: &MetadataInputPlan,
    config: &ProjectConfig,
    sheet: &Path,
    output_bytes: Option<u64>,
    fence: &Fence<'_>,
) -> Result<()> {
    let model = if config.corr.adjust == rnaa_storage::config::Adjustment::None {
        "~ 1"
    } else {
        &config.corr.model
    };
    let plan = filtered.sample_plan_checked(model, &[], &config.metadata, fence)?;
    let remaining = output_bytes
        .map(|bytes| {
            bytes
                .checked_sub(filtered.source().bytes)
                .context("metadata output exceeded its admitted byte limit")
        })
        .transpose()?;
    plan.write_sheet_checked(sheet, remaining, fence)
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
