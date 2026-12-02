//! Storage admission accounting and shared-blob materialization.
use crate::cli::{
    FileStorageCommand, GcArgs, GenerationStorageCommand, StorageArgs, StorageCommand,
};
use crate::print_json;
use anyhow::{Context, Result, bail};
use rnaa_storage::Database;
use rnaa_storage::config::ProjectConfig;
use rnaa_storage::error::Condition;
use rnaa_storage::generations::{CleanupReport, GenerationGcOptions};
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::shared_store::SharedStore;
use rnaa_storage::storage_usage::ACTIVE_ROOTS;
use rnaa_storage::util::dir_size;
use std::path::{Path, PathBuf};
mod maintenance_signals;

pub(crate) fn project_active_storage_bytes(paths: &ProjectPaths) -> u64 {
    ACTIVE_ROOTS
        .iter()
        .map(|directory| dir_size(&paths.root.join(directory)))
        .sum()
}

pub(crate) fn resolve_shared_root(config: &ProjectConfig, project_root: &Path) -> Option<PathBuf> {
    SharedStore::configured_root(&config.storage.shared_root, project_root)
}

pub(crate) fn open_shared_store(
    config: &ProjectConfig,
    project_root: &Path,
) -> Result<Option<SharedStore>> {
    resolve_shared_root(config, project_root)
        .map(|path| SharedStore::open(&path))
        .transpose()
}

pub(crate) fn cmd_storage(project_root: &Path, args: StorageArgs) -> Result<()> {
    let config_path = ProjectPaths::new(project_root).config_path;
    let config = if config_path.exists() {
        ProjectConfig::load(&config_path)?
    } else {
        ProjectConfig::default()
    };
    let shared_root = || {
        args.shared_root
            .clone()
            .or_else(|| resolve_shared_root(&config, project_root))
            .context("no shared store configured; provide --shared-root or storage.shared_root")
    };
    let open_store = || SharedStore::open(&shared_root()?);
    match args.command {
        StorageCommand::MigrateViews { apply, generation } => {
            migrate_views(project_root, &shared_root()?, &config, apply, &generation)?;
        }
        StorageCommand::Usage {
            include_shared,
            details,
        } => {
            usage(
                project_root,
                &config,
                args.shared_root.clone(),
                include_shared,
                details,
            )?;
        }
        StorageCommand::Files { command } => {
            if args.shared_root.is_some() {
                bail!("project file operations use --root, not --shared-root");
            }
            cmd_files(&Database::open(project_root)?, &config, command)?;
        }
        StorageCommand::Generations { command } => {
            if args.shared_root.is_some() {
                bail!("project generation operations use --root, not --shared-root");
            }
            cmd_generations(&Database::open(project_root)?, &config, command)?;
        }
        StorageCommand::Status => {
            let store = open_store()?;
            print_json(&serde_json::json!({
                "schema_version":1,"shared_root":store.root(),"blobs":store.status()?,
                "scientific_result_candidates":store.indexed_result_candidates()?,"unindexed_files":"preserved",
            }))?;
        }
        StorageCommand::Gc(args) => {
            gc(&open_store()?, &config, args)?;
        }
        StorageCommand::Restore { blob } => {
            let store = open_store()?;
            let hash = blob.strip_prefix("sha256:").unwrap_or(&blob);
            store.restore(hash)?;
            println!(
                "{}",
                serde_json::json!({"blob_id":format!("sha256:{hash}"),"state":"LIVE"})
            );
        }
    }
    Ok(())
}

fn migrate_views(
    project_root: &Path,
    root: &Path,
    config: &ProjectConfig,
    apply: bool,
    generation: &[String],
) -> Result<()> {
    let db = Database::open(project_root)?;
    let signals = maintenance_signals::Signals::install()?;
    let fence = rnaa_storage::Fence::for_probe(&signals);
    match db.migrate_retained_views(root, generation, apply, &config.resources, &fence) {
        Ok(report) => {
            print_json(report.report())?;
            if report.report().busy {
                bail!("project is busy; retry view migration after its workers and readers finish");
            }
        }
        Err(error) => {
            print_json(&serde_json::json!({
                "schema_version":1,"applied":apply,"complete":false,"error":format!("{error:#}"),
            }))?;
            return Err(error);
        }
    }
    Ok(())
}

fn usage(
    project_root: &Path,
    config: &ProjectConfig,
    shared_root: Option<PathBuf>,
    include_shared: bool,
    details: bool,
) -> Result<()> {
    let shared = if include_shared {
        Some(
            shared_root
                .clone()
                .or_else(|| resolve_shared_root(config, project_root))
                .context("--include-shared requires --shared-root or storage.shared_root")?,
        )
    } else {
        if shared_root.is_some() {
            bail!("use --include-shared with an explicit --shared-root for accounting");
        }
        None
    };
    let report = Database::open(project_root)?.storage_usage(shared.as_deref(), details)?;
    print_json(&report)?;
    if !report.complete {
        bail!("storage accounting could not inspect all paths; inspect the JSON errors");
    }
    Ok(())
}

fn gc(store: &SharedStore, config: &ProjectConfig, args: GcArgs) -> Result<()> {
    let report = store.gc(generation_gc_options(args, config))?;
    print_json(&report)?;
    if !report.errors.is_empty() {
        bail!(
            "shared collection retained {} blob(s) with errors; inspect the JSON diagnostics",
            report.errors.len()
        );
    }
    Ok(())
}

fn generation_gc_options(args: GcArgs, config: &ProjectConfig) -> GenerationGcOptions {
    GenerationGcOptions {
        apply: args.apply,
        purge_expired: args.purge_expired,
        trash_days: args.trash_days.unwrap_or(config.quant.trash_days),
    }
}

fn print_cleanup<Entry: serde::Serialize>(
    report: CleanupReport<Entry>,
    busy: &str,
    diagnostics: impl FnOnce(usize) -> String,
) -> Result<()> {
    print_json(&report)?;
    if report.busy {
        return Err(Condition::ResourceRefused.with_message(busy));
    }
    if !report.errors.is_empty() {
        bail!("{}", diagnostics(report.errors.len()));
    }
    Ok(())
}

fn cmd_files(db: &Database, config: &ProjectConfig, command: FileStorageCommand) -> Result<()> {
    use rnaa_storage::generations::FileCleanupOptions;
    let options = match command {
        FileStorageCommand::Status => {
            return print_json(&db.file_trash_status()?);
        }
        FileStorageCommand::Restore { trash_id } => {
            return print_json(&db.restore_file_trash(&trash_id)?);
        }
        FileStorageCommand::Clean {
            mode,
            run,
            apply,
            trash_days,
        } => FileCleanupOptions {
            mode: mode.unwrap_or(config.quant.cleanup),
            run,
            apply,
            purge_expired: false,
            trash_days: trash_days.unwrap_or(config.quant.trash_days),
            expected_policy: None,
        },
        FileStorageCommand::Gc {
            apply,
            purge_expired,
            run,
        } => FileCleanupOptions {
            mode: rnaa_storage::CleanupMode::None,
            run,
            apply,
            purge_expired,
            trash_days: config.quant.trash_days,
            expected_policy: None,
        },
    };
    print_cleanup(
        db.cleanup_files(options)?,
        "project inputs are in use; retry after readers and workers finish",
        |count| format!("input cleanup held {count} file(s); inspect the JSON diagnostics"),
    )
}

fn cmd_generations(
    db: &Database,
    config: &ProjectConfig,
    command: GenerationStorageCommand,
) -> Result<()> {
    match command {
        GenerationStorageCommand::Unpublished { command } => {
            cmd_unpublished(db, config, command)?;
        }
        GenerationStorageCommand::Status => print_json(&db.generation_storage_status()?)?,
        GenerationStorageCommand::Gc(args) => print_cleanup(
            db.generation_gc(generation_gc_options(args, config))?,
            "project generations are in use; retry after workers and pinned readers finish",
            |count| {
                format!(
                    "generation cleanup preserved {count} invalid result(s); inspect the JSON errors"
                )
            },
        )?,
        GenerationStorageCommand::Restore { generation } => {
            db.generation_restore(&generation)?;
            println!(
                "{}",
                serde_json::json!({"generation_id":generation,"state":"LIVE"})
            );
        }
        GenerationStorageCommand::Keep { generation, label } => {
            db.generation_keep(&generation, Some(&label))?;
            println!(
                "{}",
                serde_json::json!({"generation_id":generation,"keep":label})
            );
        }
        GenerationStorageCommand::Unkeep { generation } => {
            db.generation_keep(&generation, None)?;
            println!(
                "{}",
                serde_json::json!({"generation_id":generation,"keep":null})
            );
        }
    }
    Ok(())
}

fn cmd_unpublished(
    db: &Database,
    config: &ProjectConfig,
    command: crate::cli::UnpublishedStorageCommand,
) -> Result<()> {
    use crate::cli::UnpublishedStorageCommand;
    match command {
        UnpublishedStorageCommand::Status => {
            print_json(&db.unpublished_generation_status()?)?;
        }
        UnpublishedStorageCommand::Restore { generation } => {
            db.restore_unpublished_generation(&generation)?;
            println!(
                "{}",
                serde_json::json!({"generation_id":generation,"state":"ABANDONED","published":false})
            );
        }
        UnpublishedStorageCommand::Gc(args) => print_cleanup(
            db.unpublished_generation_gc(generation_gc_options(args, config))?,
            "project is busy; retry unpublished cleanup after readers and workers finish",
            |_| "unpublished cleanup held invalid or pending data; inspect the JSON errors".into(),
        )?,
    }
    Ok(())
}
