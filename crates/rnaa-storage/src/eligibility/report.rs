//! Read and judge a trimming report.
use crate::{
    Database, Fence, ManifestArtifact, PreprocessQcRecord, error::Condition, util::now_rfc3339,
};
use anyhow::{Context, Result};
use std::{io::Read, path::Path};

pub(super) fn read_verified_report(
    db: &Database,
    report: &ManifestArtifact,
    fence: &Fence<'_>,
) -> Result<Vec<u8>> {
    fence.poll()?;
    if report.checksum_type != "sha256" || report.checksum.len() != 64 {
        return Err(
            Condition::InputChanged.with_message("preprocessing QC report has no valid digest")
        );
    }
    if db
        .inspection_limits
        .is_some_and(|limits| report.bytes > limits.max_json_bytes)
    {
        return Err(Condition::ResourceRefused
            .with_message("preprocessing QC report exceeds its admitted inspection byte limit"));
    }
    let mut reader = report.reader_checked(fence)?;
    let mut bytes = Vec::new();
    reader.read_to_end(&mut bytes)?;
    reader.finish()?;
    Ok(bytes)
}

/// Decode the exact report registered by the preprocessing producer.
pub(super) fn parse_report_admitted(
    db: &Database,
    run: &str,
    report: &ManifestArtifact,
    gate: &crate::PreprocessQcGate,
    fence: &Fence<'_>,
) -> Result<crate::PreprocessQcRecord> {
    let bytes = read_verified_report(db, report, fence)?;
    parse_report_bytes(db.project_id(), run, Path::new(&report.path), gate, &bytes)
}

pub(super) fn parse_report_bytes(
    project_id: &str,
    run_accession: &str,
    report_path: &Path,
    gate: &crate::PreprocessQcGate,
    report_text: &[u8],
) -> Result<crate::PreprocessQcRecord> {
    let report: serde_json::Value = serde_json::from_slice(report_text).with_context(|| {
        format!(
            "failed to parse preprocess QC report {}",
            report_path.display()
        )
    })?;

    let filtering = &report["filtering_result"];
    let adapters = &report["adapter_cutting"];
    let passed_reads = filtering["passed_filter_reads"]
        .as_u64()
        .or_else(|| report["passed_reads"].as_u64())
        .unwrap_or(0);
    let low_quality_reads = filtering["low_quality_reads"].as_u64().unwrap_or(0);
    let low_complexity_reads = filtering["low_complexity_reads"].as_u64().unwrap_or(0);
    let too_many_n_reads = filtering["too_many_N_reads"].as_u64().unwrap_or(0);
    let too_short_reads = filtering["too_short_reads"].as_u64().unwrap_or(0);
    let failed_reads = match report["failed_reads"].as_u64() {
        Some(failed_reads) => failed_reads,
        None => [
            low_quality_reads,
            low_complexity_reads,
            too_many_n_reads,
            too_short_reads,
        ]
        .into_iter()
        .try_fold(0u64, u64::checked_add)
        .context("preprocessing report failure counts overflow")?,
    };
    let total_reads_before = report["summary"]["before_filtering"]["total_reads"]
        .as_u64()
        .unwrap_or(passed_reads.saturating_add(failed_reads));
    let total_reads_before = total_reads_before.max(passed_reads.saturating_add(failed_reads));
    let pass_rate = ratio(passed_reads, total_reads_before);
    let failed_rate = ratio(failed_reads, total_reads_before);
    let duplicated_reads = report["duplicated_reads"].as_u64().unwrap_or(0);
    let duplication_rate = report["duplication"]["rate"].as_f64();
    let adapter_count = |field: &str| adapters[field].as_u64().unwrap_or(0);
    let mode = report["mode"].as_str().unwrap_or("unknown").to_owned();
    let threads = report["threads"].as_u64().unwrap_or(1);

    let mut qc = PreprocessQcRecord {
        project_id: project_id.to_string(),
        run_accession: run_accession.to_string(),
        report_path: report_path.display().to_string(),
        mode,
        threads,
        total_reads_before,
        passed_reads,
        failed_reads,
        pass_rate,
        failed_rate,
        low_quality_reads,
        low_complexity_reads,
        too_many_n_reads,
        too_short_reads,
        duplicated_reads,
        duplication_rate,
        adapter_trimmed_reads: adapter_count("adapter_trimmed_reads"),
        adapter_trimmed_bases: adapter_count("adapter_trimmed_bases"),
        gate_passed: true,
        gate_reason: None,
        updated_at: now_rfc3339(),
    };
    qc.gate_reason = gate_failure_reason(&qc, gate);
    qc.gate_passed = qc.gate_reason.is_none();
    Ok(qc)
}

pub(super) fn gate_failure_reason(
    qc: &PreprocessQcRecord,
    gate: &crate::PreprocessQcGate,
) -> Option<String> {
    let mut failures = Vec::new();
    if qc.passed_reads == 0 {
        failures.push("no reads passed preprocessing".into());
    }
    if let Some(minimum) = gate.min_pass_rate
        && qc.pass_rate < minimum
    {
        failures.push(format!("pass_rate {:.4} < {minimum:.4}", qc.pass_rate));
    }
    let total = qc.total_reads_before;
    for (reason, rate, maximum) in [
        (
            "low_quality_rate",
            ratio(qc.low_quality_reads, total),
            gate.max_low_quality_rate,
        ),
        (
            "low_complexity_rate",
            ratio(qc.low_complexity_reads, total),
            gate.max_low_complexity_rate,
        ),
        (
            "too_many_n_rate",
            ratio(qc.too_many_n_reads, total),
            gate.max_too_many_n_rate,
        ),
        (
            "too_short_rate",
            ratio(qc.too_short_reads, total),
            gate.max_too_short_rate,
        ),
        (
            "duplication_rate",
            qc.duplication_rate.unwrap_or(0.0),
            gate.max_duplication_rate,
        ),
    ] {
        if let Some(maximum) = maximum
            && rate > maximum
        {
            failures.push(format!("{reason} {rate:.4} > {maximum:.4}"));
        }
    }
    (!failures.is_empty()).then(|| failures.join("; "))
}

pub(super) fn ratio(numerator: u64, denominator: u64) -> f64 {
    if denominator == 0 {
        0.0
    } else {
        numerator as f64 / denominator as f64
    }
}
