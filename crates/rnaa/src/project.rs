//! Project membership, metadata resolution and reference preparation commands.
mod add;
mod filters;
mod refs;
mod remove;
mod resolve;
pub(crate) mod tables;
use crate::{bootstrap::init_logging, cli::InitArgs};
pub(crate) use add::cmd_add;
use anyhow::{Result, bail};
pub(crate) use refs::cmd_refs;
pub(crate) use remove::cmd_remove;
pub(crate) use resolve::{cmd_resolve, resolve_runs};
use rnaa_storage::{Database, config::ProjectConfig, model::InputType, paths::ProjectPaths};
use std::path::Path;

pub(crate) fn cmd_init(root: &Path, args: InitArgs, log_file: Option<&Path>) -> Result<()> {
    let paths = ProjectPaths::new(root);
    if paths.db_path.exists() {
        bail!("RNAA project already exists at {}", root.display());
    }
    let chosen = [Some(&paths.config_path), args.config.as_ref()]
        .into_iter()
        .flatten()
        .find(|path| path.exists());
    let chosen = chosen.map(|path| ProjectConfig::load(path)).transpose()?;
    let network =
        rnaa_storage::catalog_home::warning(&existing_part(root), &chosen.unwrap_or_default());
    if let Some(warning) = &network
        && !args.allow_network_filesystem
    {
        bail!(
            "{warning}. Remove storage.catalog_dir from the configuration, so that commands work on a local copy, or use this place all the same with `rnaa init --allow-network-filesystem`"
        );
    }
    paths.ensure_layout()?;
    let _log_guard = init_logging(&paths, "init", log_file)?;

    let config = if paths.config_path.try_exists()? {
        if let Some(source) = args.config
            && source.canonicalize()? != paths.config_path.canonicalize()?
        {
            bail!(
                "{} already exists; edit it to configure this project",
                paths.config_path.display()
            );
        }
        ProjectConfig::load(&paths.config_path)?
    } else {
        let mut config = if let Some(path) = args.config {
            ProjectConfig::load(&path)?
        } else {
            ProjectConfig::default()
        };
        if config.project.name == "rnaa-project"
            && let Some(name) = root.file_name().and_then(|value| value.to_str())
        {
            config.project.name = name.to_string();
        }
        config.create_file(&paths.config_path)?;
        config
    };
    let db = Database::create(root, &config)?;

    if let Some(warning) = network {
        eprintln!("warning: {warning}");
        tracing::warn!("{warning}");
    }
    println!("project_id\t{}", db.project_id());
    println!("root\t{}", root.display());
    println!("config\t{}", paths.config_path.display());
    println!("database\t{}", paths.db_path.display());
    Ok(())
}

/// The project directory, or the one that it will be created in.
fn existing_part(root: &Path) -> std::path::PathBuf {
    let root = std::path::absolute(root).unwrap_or_else(|_| root.into());
    let existing = root.ancestors().find(|path| path.exists());
    existing.unwrap_or(&root).to_path_buf()
}
