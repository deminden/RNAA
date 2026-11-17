//! Command-level execution metrics requested with `--metrics` or `--metrics-json`.
use anyhow::{Context, Result};
use rnaa_runtime::metrics::Snapshot;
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
    wall_ns: u64,
    metrics: Snapshot,
}

impl CommandMetrics {
    /// Start measuring only when the user asked for metrics.
    pub(crate) fn begin(command: &'static str, print: bool, json: Option<PathBuf>) -> Option<Self> {
        (print || json.is_some()).then(|| Self {
            command,
            start: Snapshot::now(),
            started: Instant::now(),
            print,
            json,
        })
    }

    /// Report counter growth during the command. Metrics never change the outcome.
    pub(crate) fn finish(self, succeeded: bool) -> Result<()> {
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
                succeeded,
                wall_ns,
                metrics,
            };
            std::fs::write(path, serde_json::to_vec_pretty(&report)?)
                .with_context(|| format!("failed to write metrics to {}", path.display()))?;
        }
        Ok(())
    }
}
