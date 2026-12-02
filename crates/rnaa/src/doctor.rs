//! Read-only diagnostics for project configuration and the SQLite catalog.
use anyhow::{Context, Result, anyhow};
use rnaa_storage::{
    Database,
    config::ProjectConfig,
    error::{Condition, condition, tag},
    paths::ProjectPaths,
};
use serde::Serialize;
use std::path::Path;

#[derive(Serialize)]
struct Check {
    name: &'static str,
    status: &'static str,
    detail: String,
    #[serde(skip)]
    condition: Option<Condition>,
}

impl Check {
    fn new(name: &'static str, status: &'static str, detail: impl Into<String>) -> Self {
        Self {
            name,
            status,
            detail: detail.into(),
            condition: None,
        }
    }
}

#[derive(Serialize)]
struct Report {
    schema_version: u32,
    root: String,
    project_id: Option<String>,
    checks: Vec<Check>,
    engines: serde_json::Value,
    ok: bool,
}

fn check(name: &'static str, result: Result<String>) -> Check {
    match result {
        Ok(detail) => Check::new(name, "ok", detail),
        Err(error) => Check {
            name,
            status: "error",
            detail: format!("{error:#}"),
            condition: condition(&error),
        },
    }
}

pub(crate) fn run(root: &Path, json: bool) -> Result<()> {
    let paths = ProjectPaths::new(root);
    let mut checks = Vec::new();
    let catalog = if paths.db_path.exists() {
        match Database::inspect_catalog(&paths.db_path) {
            Ok((id, config)) => {
                checks.push(check("catalog", Ok(id.clone())));
                Some((id, config))
            }
            Err(error) => {
                checks.push(check("catalog", Err(error)));
                None
            }
        }
    } else {
        checks.push(Check::new(
            "catalog",
            "uninitialized",
            "No project catalog found",
        ));
        None
    };
    let project_id = catalog.as_ref().map(|(id, _)| id.clone());
    let config = if paths.config_path.exists() {
        Some(("file", ProjectConfig::load(&paths.config_path)))
    } else if let Some((_, stored)) = &catalog {
        Some((
            "catalog",
            (|| {
                let config: ProjectConfig = serde_json::from_str(stored)
                    .context("failed to parse catalog configuration")
                    .map_err(|error| tag(error, Condition::InvalidConfiguration))?;
                config.validate().context("invalid catalog configuration")?;
                Ok(config)
            })(),
        ))
    } else {
        None
    };
    if let Some((source, config)) = config {
        match config {
            Ok(config) => {
                let tool = rnaa_ingest::extract::XsraOptions::from_config(&config.extract)?
                    .executable_path();
                checks.push(match tool {
                    Ok(path)=>Check::new("xsra", "available", format!("Optional SRA tool at {}; version 0.2.29 is verified before extraction",path.display())),
                    Err(error)=>Check::new("xsra", "optional_missing", format!("SRA-only processing requires separately installed xsra 0.2.29: {error:#}")),
                });
                checks.push(Check::new(
                    "configuration",
                    "ok",
                    format!("Configuration from {source} is valid"),
                ));
                checks.push(check(
                    "resources",
                    config.resources.limits().map(|limits| {
                        format!(
                            "{} CPUs, {} bytes memory, {} bytes disk headroom",
                            limits.cpu_threads, limits.memory_bytes, limits.disk_headroom_bytes
                        )
                    }),
                ));
            }
            Err(error) => checks.push(check("configuration", Err(error))),
        }
    } else {
        checks.push(Check::new(
            "configuration",
            "missing",
            "No configuration file or readable project catalog",
        ));
    }
    if root.exists() {
        checks.push(filesystem_check(root));
    }
    let ok = checks.iter().all(|item| item.status != "error");
    let report = Report {
        schema_version: 1,
        root: root.display().to_string(),
        project_id,
        checks,
        engines: serde_json::json!({"kallistors": rnaa_storage::engines::KALLISTORS, "rsdeseq2": rnaa_storage::engines::RSDESEQ2, "rsfgsea": rnaa_storage::engines::RSFGSEA, "mincorr": rnaa_storage::engines::MINCORR, "mincorr_revision": rnaa_storage::engines::MINCORR_REVISION}),
        ok,
    };
    print_report(&report, json)?;
    if !ok {
        let error = anyhow!("project diagnostics found errors");
        return Err(
            match report.checks.iter().find_map(|check| check.condition) {
                Some(condition) => tag(error, condition),
                None => error,
            },
        );
    }
    Ok(())
}

fn filesystem_check(root: &Path) -> Check {
    match rnaa_storage::filesystem::network_warning(root) {
        Some(warning) => Check::new("filesystem", "warning", warning),
        None => Check::new(
            "filesystem",
            "ok",
            rnaa_storage::filesystem::type_name(root)
                .map(|name| format!("Project on a local {name} filesystem"))
                .unwrap_or_else(|| "Filesystem type not detected".into()),
        ),
    }
}

fn print_report(report: &Report, json: bool) -> Result<()> {
    if json {
        crate::print_json(report)?;
    } else {
        println!(
            "project_id\t{}",
            report.project_id.as_deref().unwrap_or("uninitialized")
        );
        println!("root\t{}", report.root);
        for item in &report.checks {
            println!(
                "check\t{}\t{}\t{}",
                item.name,
                item.status,
                item.detail.replace(['\n', '\r', '\t'], " ")
            );
        }
        println!("tool\tnative_http\tOK\treqwest");
        println!(
            "analysis_engines\tOK\tkallistors {} + rsdeseq2 {} (in-process Rust)",
            rnaa_storage::engines::KALLISTORS,
            rnaa_storage::engines::RSDESEQ2
        );
    }
    Ok(())
}
