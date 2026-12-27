//! Command-level execution metrics requested with `--metrics` or `--metrics-json`.
use anyhow::{Context, Result};
use rnaa_runtime::metrics::{Snapshot, TransferRecord, collect_transfers, take_transfers};
use rnaa_storage::error::{Condition, condition};
use serde::Serialize;
use std::path::PathBuf;
use std::time::Instant;

pub(crate) struct CommandMetrics {
    command: &'static str,
    start: Snapshot,
    started: Instant,
    print: bool,
    json: Option<PathBuf>,
}

#[derive(Serialize)]
struct Report<'a> {
    schema_version: u32,
    command: &'a str,
    rnaa_version: &'a str,
    succeeded: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    error_condition: Option<Condition>,
    wall_ns: u64,
    ownership_probe_interval_ns: u64,
    metrics: Snapshot,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    downloads: Vec<TransferRecord>,
    #[serde(skip_serializing_if = "Option::is_none")]
    utilisation: Option<crate::ingest::usage::Record>,
}

impl CommandMetrics {
    /// Start measuring only when the user asked for metrics.
    pub(crate) fn begin(command: &'static str, print: bool, json: Option<PathBuf>) -> Option<Self> {
        if json.is_some() {
            collect_transfers();
        }
        (print || json.is_some()).then(|| Self {
            command,
            start: Snapshot::now(),
            started: Instant::now(),
            print,
            json,
        })
    }

    /// Report counter growth during the command. Metrics never change the outcome.
    pub(crate) fn finish(self, result: &Result<()>) -> Result<()> {
        let wall_ns = u64::try_from(self.started.elapsed().as_nanos()).unwrap_or(u64::MAX);
        let metrics = Snapshot::now().since(&self.start);
        if self.print {
            eprintln!(
                "metrics\t{}\twall={:.3}s\t{}",
                self.command,
                wall_ns as f64 / 1e9,
                metrics.summary_line()
            );
        }
        if let Some(path) = &self.json {
            let report = Report {
                schema_version: 1,
                command: self.command,
                rnaa_version: env!("CARGO_PKG_VERSION"),
                succeeded: result.is_ok(),
                error_condition: result.as_ref().err().and_then(condition),
                wall_ns,
                ownership_probe_interval_ns: rnaa_runtime::ProbeThrottle::from_env()
                    .interval()
                    .as_nanos() as u64,
                metrics,
                downloads: take_transfers(),
                utilisation: crate::ingest::usage::take_record(),
            };
            std::fs::write(path, serde_json::to_vec_pretty(&report)?)
                .with_context(|| format!("failed to write metrics to {}", path.display()))?;
        }
        Ok(())
    }
}
