//! Structured status assembled from the same durable projections as text status.
use super::StatusSnapshot;
use crate::progress::ProgressSnapshot;
use anyhow::Result;
use rnaa_storage::{ProjectConfig, ProjectPaths};
use serde_json::{Value, json};
use std::time::Duration;

fn seconds(value: Option<Duration>) -> Option<f64> {
    value.map(|duration| duration.as_secs_f64())
}

pub(super) fn print_status(
    paths: &ProjectPaths,
    config: &ProjectConfig,
    status: &StatusSnapshot,
) -> Result<()> {
    let reference = &status.reference;
    let selected = reference.selection.as_ref().map(|value| {
        json!({
            "reference_id": value.reference_id,
            "generation_id": value.generation.generation_id,
            "index_sha256": value.index.checksum,
        })
    });
    let project = &status.project;
    let ready = status.cohort_error.is_none();
    let active_runs = ready.then(|| {
        status
            .runs
            .iter()
            .map(|run| {
                let mut value = json!({
                    "run_accession":run.run_accession, "sample_accession":run.sample_accession,
                    "state":run.state.as_str(), "last_error":run.last_error, "updated_at":run.updated_at,
                    "eligibility":status.eligibility.get(&run.run_accession),
                });
                if let Some(failed) = status.failures.get(&run.run_accession) {
                    value["failed_stage"] = json!(failed.stage);
                    value["failure_class"] = json!(failed.failure.class);
                    value["failure_setting"] = json!(failed.failure.setting);
                    value["failure_resource"] = json!(failed.failure.resource);
                    if let Some(Value::Object(advice)) =
                        failed.failure.layout.as_ref().map(|advice| json!(advice))
                    {
                        value.as_object_mut().expect("run entry").extend(advice);
                    }
                }
                value
            })
            .collect::<Vec<_>>()
    });
    let layout_changes: Vec<Value> = status
        .runs
        .iter()
        .filter_map(|run| {
            let mut value = json!(run.layout_change()?);
            value["run_accession"] = json!(run.run_accession);
            value["layout_used"] = json!(run.library_layout.as_str());
            Some(value)
        })
        .collect();
    let stages: Vec<Value> = status
        .stages
        .iter()
        .map(|stage| {
            json!({
                "stage":stage.stage, "state":stage.state.as_str(), "last_error":stage.last_error,
                "updated_at":stage.updated_at
            })
        })
        .collect();
    let errors: Vec<Value> = status
        .errors
        .iter()
        .map(|(run, state, error)| json!({"run_accession":run,"state":state,"error":error}))
        .collect();
    let report = json!({
        "schema_version":1,
        "next":status.next_step(),
        "now":status.now,"states_are_stale":status.is_stale(),"catalog_copy":status.shown,
        "project":{"id":project.project_id,"root":project.root_dir,"inputs":status.counts.inputs,
            "metadata_overrides":status.counts.overrides,"samplesheet":paths.samplesheet_path(),
            "metadata_tables":status.tables.iter().map(|table| &table.source_path).collect::<Vec<_>>()},
        "unresolved":status.unresolved,
        "reference":{"ready":reference.reason.is_none(),"selected":selected,"reason":reference.reason},
        "cohort":{"ready":ready,"reason":status.cohort_error,"active":status.cohort},
        "runs_catalog_total":status.counts.runs,"active_runs":active_runs,"layout_changes":layout_changes,"fragment_lengths_assumed":status.assumed_lengths,"state_counts":ready.then_some(&status.run_counts),
        "progress":status.progress.as_ref().map(progress),"qc_failed":ready.then_some(status.qc_failed),
        "qc_records":status.counts.preprocess_qc,"stages":stages,"generation_heads":status.heads,"recent_errors":errors,
        "storage":{"disk_usage_bytes":status.disk_usage,"active_bytes":status.active_storage,"limit_bytes":status.storage_limit},
        "quant_match_cache_mb_per_run":config.quant.match_cache_mb,
        "consistency":"observational; reconciliation may update state and concurrent work may change it"
    });
    crate::print_json(&report)
}

fn progress(progress: &ProgressSnapshot) -> Value {
    json!({
        "total_runs":progress.total_runs, "download_done":progress.download_done,
        "preprocess_enabled":progress.preprocess_enabled, "preprocess_done":progress.preprocess_done,
        "quant_done":progress.quant_done, "normalize_done":progress.normalize_done,
        "correlation_done":progress.corr_stage_done,
        "downloaded_bytes":progress.downloaded_bytes, "expected_total_download_bytes":progress.expected_total_bytes,
        "download_rate_bytes_per_second":(progress.download_rate_bps > 0.0).then_some(progress.download_rate_bps),
        "quant_rate_runs_per_second":(progress.quant_rate_runs_per_sec > 0.0).then_some(progress.quant_rate_runs_per_sec),
        "download_eta_seconds":seconds(progress.download_eta), "processing_eta_seconds":seconds(progress.processing_eta),
        "total_eta_seconds":seconds(progress.total_eta), "active_stage":progress.active_stage,
        "active_detail":progress.active_detail, "limiting_stage":progress.limiting_stage,
    })
}
