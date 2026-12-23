use super::*;
use crate::db::Connection;
use crate::shared_store::{COPY_PART, blob_relative, copy_relative, trash_relative, validate_hash};
use anyhow::bail;
use rusqlite::OpenFlags;
pub(super) struct Catalog {
    project: PathBuf,
    shared: Option<PathBuf>,
    generations: BTreeMap<String, String>,
    trash: BTreeMap<String, BTreeSet<String>>,
    artifacts: BTreeSet<PathBuf>,
    blobs: BTreeMap<PathBuf, String>,
    project_epoch: i64,
    pub active: bool,
    shared_connection: Option<Connection>,
    shared_version: Option<i64>,
}
fn epoch(db: &Database) -> Result<(i64, bool)> {
    db.read_row("SELECT (SELECT coalesce(max(id),0) FROM events WHERE project_id=?1),EXISTS(SELECT 1 FROM job_attempts WHERE project_id=?1 AND state='RUNNING')",[db.project_id()],|row|Ok((row.get(0)?,row.get(1)?)))
}
impl Catalog {
    pub fn capture(db: &Database, project: &Path, shared: Option<&Path>) -> Result<Self> {
        let (project_epoch, active) = epoch(db)?;
        let (generations, trash) = db.read(|conn| {
            let mut query = conn.prepare(
                "SELECT NULL,generation_id,state FROM artifact_generations WHERE project_id=?1
                 UNION ALL SELECT 'generations',generation_id,NULL FROM generation_retirements WHERE project_id=?1
                 UNION ALL SELECT 'files',trash_id,NULL FROM file_trash WHERE project_id=?1
                 UNION ALL SELECT 'unpublished',generation_id,NULL FROM unpublished_generation_trash WHERE project_id=?1",
            )?;
            let mut generations = BTreeMap::new();
            let mut trash = BTreeMap::<String, BTreeSet<String>>::new();
            let mut rows = query.query([db.project_id()])?;
            while let Some(row) = rows.next()? {
                let id = row.get(1)?;
                if let Some(directory) = row.get::<_, Option<String>>(0)? {
                    trash.entry(directory).or_default().insert(id);
                } else {
                    generations.insert(id, row.get(2)?);
                }
            }
            Ok((generations, trash))
        })?;
        let artifacts = db
            .list_artifacts()?
            .into_iter()
            .map(|record| crate::generations::canonical_missing_path(Path::new(&record.path)))
            .collect::<Result<BTreeSet<_>>>()?;
        let mut value = Self {
            project: project.into(),
            shared: shared.map(PathBuf::from),
            generations,
            trash,
            artifacts,
            blobs: BTreeMap::new(),
            project_epoch,
            active,
            shared_connection: None,
            shared_version: None,
        };
        if let Some(shared) = shared {
            let path = shared.join("catalog.sqlite3");
            if path.exists() {
                if !path.symlink_metadata()?.is_file() {
                    bail!("shared accounting catalog must be a regular file");
                }
                let conn = Connection::open_with_flags(path, OpenFlags::SQLITE_OPEN_READ_ONLY)?;
                conn.busy_timeout(std::time::Duration::from_secs(5))?;
                crate::shared_store::SharedStore::validate_catalog(&conn, false)?;
                value.shared_version =
                    Some(conn.query_row("PRAGMA data_version", [], |row| row.get(0))?);
                {
                    let mut query = conn.prepare(
                        "SELECT b.sha256,c.sha256 IS NOT NULL FROM blobs b
                         LEFT JOIN blob_copies c ON c.sha256=b.sha256",
                    )?;
                    for row in query.query_map([], |row| {
                        Ok((row.get::<_, String>(0)?, row.get::<_, bool>(1)?))
                    })? {
                        let (hash, pending) = row?;
                        validate_hash(&hash).context("invalid shared accounting blob identity")?;
                        value
                            .blobs
                            .insert(shared.join(blob_relative(&hash)), "shared_blob".into());
                        value.blobs.insert(
                            shared.join(trash_relative(&hash)),
                            "shared_blob_trash".into(),
                        );
                        if pending {
                            value.blobs.insert(
                                shared.join(copy_relative(&hash)).join(COPY_PART),
                                "shared_blob_staging".into(),
                            );
                        }
                    }
                }
                value.shared_connection = Some(conn);
            }
        }
        Ok(value)
    }
    pub fn classify(&self, path: &Path) -> String {
        if let Some(category) = self.blobs.get(path) {
            return category.clone();
        }
        if let Some(shared) = &self.shared
            && let Ok(relative) = path.strip_prefix(shared)
            && (relative.starts_with("blobs")
                || relative.starts_with(".blob-staging")
                || relative.starts_with("trash")
                    && relative.extension().is_some_and(|ext| ext == "blob"))
        {
            return "unindexed_shared".into();
        }
        if let Ok(relative) = path.strip_prefix(&self.project) {
            let mut parts = relative.components();
            let first = parts.next().and_then(|part| part.as_os_str().to_str());
            let second = parts.next();
            let dir = second.and_then(|part| part.as_os_str().to_str());
            return match first {
                Some(".rnaa_generations") => {
                    match dir.and_then(|id| self.generations.get(id).map(String::as_str)) {
                        Some("COMMITTED") => "committed_generation",
                        Some("ABANDONED") => "abandoned_generation",
                        Some("BUILDING" | "SEALED") => "unpublished_generation",
                        _ => "unindexed_generation",
                    }
                }
                Some("trash") => {
                    match dir.zip(parts.next().and_then(|part| part.as_os_str().to_str())) {
                        Some((directory, id))
                            if self
                                .trash
                                .get(directory)
                                .is_some_and(|ids| ids.contains(id)) =>
                        {
                            match directory {
                                "generations" => "generation_trash",
                                "files" => "input_trash",
                                "unpublished" => "unpublished_trash",
                                _ => "unindexed_trash",
                            }
                        }
                        _ => "unindexed_trash",
                    }
                }
                _ if self.artifacts.contains(path) => "legacy_registered",
                Some(".rnaa_transfers") => "transfer_cache",
                Some(".rnaa_support") => "support_and_temporary",
                Some("metadata" | "logs" | ".rnaa-locks") => "project_metadata",
                Some(name)
                    if second.is_none()
                        && (name.starts_with("state.sqlite")
                            || name.starts_with(crate::manifest::digest_store::FILE_NAME)
                            || name == "rnaa.toml") =>
                {
                    "project_metadata"
                }
                _ => "legacy_or_unindexed",
            }
            .into();
        }
        "shared_metadata_or_unindexed".into()
    }
    pub fn finish(&mut self, db: &Database) -> Result<(bool, Option<bool>, bool)> {
        let (project, active) = epoch(db)?;
        let shared = self
            .shared_connection
            .as_ref()
            .map(|conn| -> Result<bool> {
                let version: i64 = conn.query_row("PRAGMA data_version", [], |row| row.get(0))?;
                Ok(Some(version) != self.shared_version)
            })
            .transpose()?;
        Ok((project != self.project_epoch, shared, active))
    }
}
