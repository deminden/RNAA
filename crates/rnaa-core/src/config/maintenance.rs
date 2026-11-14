//! Existing sealed science does not depend on today's model/worker settings.
//! Read only operational settings, with an explicit bounded saved-policy fallback.
use crate::{Database, ManifestArtifact, paths::ProjectPaths, resources::ResourceConfig};
use anyhow::{Context, Result, bail};
use serde::{Deserialize, Serialize};
use std::{fs, io::Read};

const CONFIG_BYTES: u64 = 1024 * 1024;

/// Snapshot policy for one explicit maintenance command. Unrelated scientific
/// sections are ignored; operational field types and resource policy stay strict.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct MaintenanceConfig {
    pub resources: ResourceConfig,
    pub shared_root: String,
}
#[derive(Default, Deserialize)]
#[serde(default)]
struct Operational {
    project: Header,
    resources: ResourceConfig,
    storage: Storage,
}
#[derive(Default, Deserialize)]
#[serde(default)]
struct Header {
    schema_version: Option<u64>,
}
#[derive(Default, Deserialize)]
#[serde(default)]
struct Storage {
    shared_root: String,
}
impl Operational {
    fn policy(self) -> Result<MaintenanceConfig> {
        if self
            .project
            .schema_version
            .is_some_and(|version| version != 1)
        {
            bail!("unsupported maintenance configuration schema_version");
        }
        self.resources.validate()?;
        if self.storage.shared_root.len() > 16 * 1024 {
            bail!("maintenance shared root exceeds its path envelope");
        }
        Ok(MaintenanceConfig {
            resources: self.resources,
            shared_root: self.storage.shared_root,
        })
    }
}

impl Database {
    /// Bounded bootstrap before the configured pool is known. The selected
    /// operational policy is fixed for this command. Missing TOML uses the saved
    /// project's policy, rather than silently switching to a different pool.
    pub fn maintenance_config(&self, check: &impl Fn() -> Result<()>) -> Result<MaintenanceConfig> {
        check()?;
        let path = ProjectPaths::new(
            self.path()
                .parent()
                .context("maintenance project root missing")?,
        )
        .config_path;
        let config = match fs::symlink_metadata(&path) {
            Ok(metadata) => {
                if !metadata.is_file() || metadata.file_type().is_symlink() {
                    bail!("maintenance configuration must be a regular non-symlink file");
                }
                if metadata.len() > CONFIG_BYTES {
                    bail!("maintenance configuration exceeds the 1 MiB bootstrap bound");
                }
                let witness = ManifestArtifact::snapshot_exact_checked(
                    "MAINTENANCE_CONFIG",
                    &path,
                    metadata.len(),
                    check,
                )?;
                let mut input = witness.reader_checked(check)?;
                let mut text = String::new();
                input.read_to_string(&mut text)?;
                input.finish()?;
                toml::from_str::<Operational>(&text)
                    .context("invalid maintenance TOML configuration")?
            }
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
                let text: Option<String> = self.read(|conn| Ok(conn.query_row(
                    "SELECT CASE WHEN octet_length(config_json)<=?2 THEN config_json ELSE NULL END FROM projects WHERE project_id=?1",
                    rusqlite::params![self.project_id(), i64::try_from(CONFIG_BYTES)?], |row| row.get(0))?))?;
                let text = text
                    .context("saved maintenance configuration exceeds the 1 MiB bootstrap bound")?;
                serde_json::from_str::<Operational>(&text)
                    .context("invalid saved maintenance JSON configuration")?
            }
            Err(error) => return Err(error.into()),
        };
        check()?;
        config.policy()
    }
}
