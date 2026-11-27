//! Normalized preprocessing QC catalog access.
use super::{Connection, Database};
use crate::model::PreprocessQcRecord;
use anyhow::{Context, Result};
use rusqlite::params;

impl Database {
    pub(crate) fn record_preprocess_qc_tx(
        conn: &Connection,
        qc: &PreprocessQcRecord,
    ) -> Result<()> {
        conn.execute(
            "INSERT INTO preprocess_qc (
                   project_id, run_accession, report_path, mode, threads, total_reads_before,
                   passed_reads, failed_reads, pass_rate, failed_rate, low_quality_reads,
                   low_complexity_reads, too_many_n_reads, too_short_reads, duplicated_reads,
                   duplication_rate, adapter_trimmed_reads, adapter_trimmed_bases, gate_passed,
                   gate_reason, updated_at
                 ) VALUES (
                   ?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9, ?10, ?11, ?12, ?13, ?14, ?15, ?16,
                   ?17, ?18, ?19, ?20, ?21
                 )
                 ON CONFLICT(project_id, run_accession) DO UPDATE SET
                   report_path = excluded.report_path,
                   mode = excluded.mode,
                   threads = excluded.threads,
                   total_reads_before = excluded.total_reads_before,
                   passed_reads = excluded.passed_reads,
                   failed_reads = excluded.failed_reads,
                   pass_rate = excluded.pass_rate,
                   failed_rate = excluded.failed_rate,
                   low_quality_reads = excluded.low_quality_reads,
                   low_complexity_reads = excluded.low_complexity_reads,
                   too_many_n_reads = excluded.too_many_n_reads,
                   too_short_reads = excluded.too_short_reads,
                   duplicated_reads = excluded.duplicated_reads,
                   duplication_rate = excluded.duplication_rate,
                   adapter_trimmed_reads = excluded.adapter_trimmed_reads,
                   adapter_trimmed_bases = excluded.adapter_trimmed_bases,
                   gate_passed = excluded.gate_passed,
                   gate_reason = excluded.gate_reason,
                   updated_at = excluded.updated_at",
            params![
                qc.project_id,
                qc.run_accession,
                qc.report_path,
                qc.mode,
                qc.threads as i64,
                qc.total_reads_before as i64,
                qc.passed_reads as i64,
                qc.failed_reads as i64,
                qc.pass_rate,
                qc.failed_rate,
                qc.low_quality_reads as i64,
                qc.low_complexity_reads as i64,
                qc.too_many_n_reads as i64,
                qc.too_short_reads as i64,
                qc.duplicated_reads as i64,
                qc.duplication_rate,
                qc.adapter_trimmed_reads as i64,
                qc.adapter_trimmed_bases as i64,
                if qc.gate_passed { 1_i64 } else { 0_i64 },
                qc.gate_reason,
                qc.updated_at,
            ],
        )
        .with_context(|| format!("failed to record preprocess QC for {}", qc.run_accession))?;
        Ok(())
    }
}
