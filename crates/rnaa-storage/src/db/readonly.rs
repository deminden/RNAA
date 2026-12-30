//! Foreign result inspection never migrates, recovers or mutates a source project.
use super::*;
use crate::generations::{GenerationMetadataPlan, OutputGroup};
use rusqlite::{OpenFlags, OptionalExtension};

impl Database {
    /// Check and read the project record without opening a writable catalog.
    pub fn inspect_catalog(path: &Path) -> Result<(String, String)> {
        use crate::error::{Condition, tag};
        use rusqlite::ErrorCode;
        let read = || -> Result<_> {
            let db = Connection::open_with_flags(path, OpenFlags::SQLITE_OPEN_READ_ONLY)?;
            Self::require_current_schema(&db)?;
            let result: String = db.query_row("PRAGMA quick_check(1)", [], |row| row.get(0))?;
            if result != "ok" {
                return Err(Condition::InvalidInput
                    .with_message(format_args!("SQLite quick_check: {result}")));
            }
            let mut statement =
                db.prepare("SELECT project_id, config_json FROM projects LIMIT 2")?;
            let mut rows = statement.query([])?;
            let record_count_error =
                || Condition::InvalidInput.with_message("expected exactly one project record");
            let row = rows.next()?.ok_or_else(record_count_error)?;
            let record = (row.get(0)?, row.get(1)?);
            if rows.next()?.is_some() {
                return Err(record_count_error());
            }
            Ok(record)
        };
        read().map_err(|error| {
            match error
                .downcast_ref::<rusqlite::Error>()
                .and_then(rusqlite::Error::sqlite_error_code)
            {
                Some(ErrorCode::DatabaseCorrupt | ErrorCode::NotADatabase) => {
                    tag(error, Condition::InvalidInput)
                }
                _ => error,
            }
        })
    }

    /// Inspect an exact recorded catalog path without following aliases.
    pub(crate) fn inspect_read_snapshot<T>(
        path: &Path,
        project: &str,
        operation: impl FnOnce(&Self) -> Result<T>,
    ) -> Result<T> {
        Self::catalog_handle(path.into(), project.into(), true)
            .read_on_snapshot(open_catalog_no_follow(path)?, operation)
    }

    /// Keep related catalog reads coherent, including inside publication transactions.
    pub(crate) fn read_snapshot<T>(&self, operation: impl FnOnce(&Self) -> Result<T>) -> Result<T> {
        if self.has_atomic_session() {
            return operation(self);
        }
        let mut context = self.clone();
        context.read_only = true;
        let connection = Self::open_read_only_path(self.checked_source_path()?)?;
        context.read_on_snapshot(connection, operation)
    }

    fn read_on_snapshot<T>(
        self,
        connection: Connection,
        operation: impl FnOnce(&Self) -> Result<T>,
    ) -> Result<T> {
        self.transaction_on(PooledConnection::detached(connection), |db| {
            db.read(|conn| db.validate_source(conn))?;
            operation(db)
        })
    }

    /// Open a supported existing project for bounded read-only inspection.
    /// This never opens a writer, creates a catalog, or runs migrations.
    pub fn open_read_only_inspection(root: &Path) -> Result<Self> {
        // Resolve directory aliases (notably macOS /var -> /private/var) while
        // still refusing a symbolic link substituted for the catalog itself.
        let path = crate::catalog_home::catalog_path(&std::fs::canonicalize(root)?);
        if !path.symlink_metadata()?.is_file() {
            bail!("read-only inspection requires a regular project catalog");
        }
        let connection = PooledConnection::take_read_only(&path)?;
        Self::require_current_schema(&connection)?;
        let project = source_project_id(&connection)?;
        Ok(Self::catalog_handle(path, project, true))
    }

    pub(crate) fn shared_result_metadata_plan(
        &self,
        group: OutputGroup,
        generation: &str,
        request: &str,
    ) -> Result<GenerationMetadataPlan> {
        if group.allows_pruned_inputs() {
            return self.pruned_result_metadata_plan();
        }
        // A complete result holds the target inventory and registry, and can
        // read the currently selected generation. Direct dependency records stay live,
        // but their producer seals are checked one at a time.
        let encoded: i64 = self.read(|conn| {
            let mut query = conn.prepare_cached(
                "SELECT 512 + COALESCE(octet_length(g.inventory_json),0)
                    + COALESCE(octet_length(g.artifacts_json),0)
                    + COALESCE(octet_length(selected.inventory_json),0)
                    + COALESCE(octet_length(r.request_json),0)
                    + COALESCE((SELECT SUM(256 + octet_length(d.artifact_json) + octet_length(d.path)
                        + octet_length(d.role) + octet_length(d.producer_generation_id)
                        + octet_length(d.producer_seal_sha256))
                        FROM generation_dependencies d WHERE d.consumer_generation_id=?2),0)
                    + COALESCE((SELECT MAX(octet_length(p.inventory_json))
                        FROM generation_dependencies d JOIN artifact_generations p
                            ON p.generation_id=d.producer_generation_id
                        WHERE d.consumer_generation_id=?2 AND p.project_id=?1 AND p.state='COMMITTED'),0)
                    + COALESCE((SELECT SUM(f.bytes) FROM generation_files f
                        WHERE f.generation_id=?2 AND f.path LIKE '%.json'),0)
                FROM artifact_generations g LEFT JOIN scientific_requests r
                    ON r.project_id=g.project_id AND r.request_sha256=?3
                LEFT JOIN generation_heads h ON h.project_id=g.project_id
                    AND h.output_group=g.output_group AND h.subject=g.subject
                LEFT JOIN artifact_generations selected ON selected.generation_id=h.generation_id
                    AND selected.generation_id<>g.generation_id AND selected.state='COMMITTED'
                    AND selected.project_id=g.project_id AND selected.output_group=g.output_group
                    AND selected.subject=g.subject
                WHERE g.project_id=?1 AND g.generation_id=?2 AND g.state='COMMITTED'",
            )?;
            Ok(query
                .query_row(params![self.project_id(), generation, request], |row| row.get(0))
                .optional()?
                .unwrap_or(0))
        })?;
        GenerationMetadataPlan::from_encoded(encoded.try_into()?)
    }

    fn pruned_result_metadata_plan(&self) -> Result<GenerationMetadataPlan> {
        let encoded = self.read(|conn| {
            let bytes = conn.catalog_rows_bytes(&[
                ("artifact_generations", "inventory_json,artifacts_json", 256, ""),
                ("scientific_requests", "request_json", 256, ""),
                ("generation_input_bindings", "binding_json", 256, ""),
                ("generation_binding_pruning", "artifact_json", 256, ""),
                ("generation_dependencies", "artifact_json", 256, ""),
                ("generation_shared_views", "descriptor_json,view_identity_json", 512, ""),
            ], [])?;
            // Stage manifests are decoded by consumers; include their witnessed
            // sizes before materializing any catalog or payload JSON.
            let manifests:i64=conn.query_row("SELECT COALESCE(SUM(f.bytes),0) FROM generation_files f JOIN artifact_generations g ON g.generation_id=f.generation_id WHERE g.state='COMMITTED' AND f.path LIKE '%.json'",[],|r|r.get(0))?;
            bytes.checked_add(manifests.try_into()?).context("shared result manifest estimate overflow")
        })?;
        GenerationMetadataPlan::from_encoded(encoded)
    }

    pub(crate) fn open_result_source(
        path: &Path,
        project_id: &str,
        owner: Option<&Database>,
    ) -> Result<Self> {
        let mut db = Self::catalog_handle(path.into(), project_id.into(), true);
        db.inspection_owner = owner.cloned().map(Arc::new);
        db.read_only_connection()?;
        Ok(db)
    }

    pub(super) fn ensure_writable(&self) -> Result<()> {
        if self.read_only {
            bail!("shared result source catalog is read-only");
        }
        Ok(())
    }

    pub(super) fn connect_read_only(&self) -> Result<Connection> {
        let conn = Self::open_read_only_path(self.checked_source_path()?)?;
        self.validate_source(&conn)?;
        Ok(conn)
    }

    pub(super) fn read_only_connection(&self) -> Result<PooledConnection> {
        let conn = PooledConnection::take_read_only(self.checked_source_path()?)?;
        self.validate_source(&conn)?;
        Ok(conn)
    }

    fn checked_source_path(&self) -> Result<&Path> {
        self.check_job()?;
        if !self.path.symlink_metadata()?.is_file() {
            bail!("shared result source catalog must be a regular file");
        }
        Ok(&self.path)
    }

    pub(super) fn open_read_only_path(path: &Path) -> Result<Connection> {
        // SQLite's NOFOLLOW checks parent directories as well as the final
        // file. Allow directory aliases while refusing a linked catalog.
        let parent = path.parent().context("project catalog has no directory")?;
        let name = path
            .file_name()
            .context("project catalog has no file name")?;
        open_catalog_no_follow(&std::fs::canonicalize(parent)?.join(name))
    }

    fn validate_source(&self, conn: &Connection) -> Result<()> {
        Self::require_current_schema(conn)?;
        if source_project_id(conn)? != self.project_id {
            return Err(project_identity_changed());
        }
        Ok(())
    }
}

fn open_catalog_no_follow(path: &Path) -> Result<Connection> {
    let conn = Connection::open_with_flags(
        path,
        OpenFlags::SQLITE_OPEN_READ_ONLY | OpenFlags::SQLITE_OPEN_NOFOLLOW,
    )?;
    conn.busy_timeout(Duration::from_secs(5))?;
    conn.execute_batch("PRAGMA query_only = 1; PRAGMA cache_size = -256;")?;
    Ok(conn)
}

fn project_identity_changed() -> anyhow::Error {
    crate::error::Condition::InputChanged.with_message("project catalog identity changed")
}

fn source_project_id(conn: &Connection) -> Result<String> {
    let mut query = conn.prepare_cached("SELECT project_id FROM projects LIMIT 2")?;
    let mut rows = query.query([])?;
    let row = rows.next()?.ok_or_else(project_identity_changed)?;
    let project = super::catalog_text(row, 0, 16 * 1024)?.to_owned();
    if rows.next()?.is_some() {
        return Err(project_identity_changed());
    }
    Ok(project)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn read_snapshots_are_consistent_read_only_and_cannot_escape() -> Result<()> {
        let (_root, source) = crate::test_support::temp_project()?;
        let recorded = source.path().canonicalize()?;
        let error =
            Database::inspect_read_snapshot(&recorded, "other project", |_| Ok(())).unwrap_err();
        assert_eq!(
            crate::error::condition(&error),
            Some(crate::error::Condition::InputChanged),
            "{error:#}"
        );
        for (foreign, threads) in [(true, 3), (false, 4)] {
            let inspect = |db: &Database| {
                let original = db.project()?.config_json;
                let mut changed = ProjectConfig::default();
                changed.resources.cpu_threads = threads;
                source.set_project_config(&changed)?;
                assert_eq!(db.project()?.config_json, original);
                assert_ne!(source.project()?.config_json, original);
                assert!(db.set_project_config(&changed).is_err());
                Ok(db.clone())
            };
            let escaped = if foreign {
                Database::inspect_read_snapshot(&recorded, source.project_id(), inspect)?
            } else {
                source.read_snapshot(inspect)?
            };
            assert!(escaped.project().is_err());
        }
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn read_only_inspection_neither_creates_a_missing_project_nor_follows_a_catalog_link()
    -> Result<()> {
        let root = tempfile::tempdir()?;
        let absent = root.path().join("missing");
        assert!(Database::open_read_only_inspection(&absent).is_err());
        assert!(!absent.exists());
        let project = root.path().join("real");
        std::fs::create_dir(&project)?;
        let db = Database::create(&project, &ProjectConfig::default())?;
        let alias = root.path().join("alias");
        std::fs::create_dir(&alias)?;
        std::os::unix::fs::symlink(db.path(), alias.join("state.sqlite"))?;
        let before = std::fs::read(db.path())?;
        assert!(Database::open_read_only_inspection(&alias).is_err());
        assert_eq!(std::fs::read(db.path())?, before);
        let directory_alias = root.path().join("directory-alias");
        std::os::unix::fs::symlink(&project, &directory_alias)?;
        let source = Database::open_result_source(
            &directory_alias.join("state.sqlite"),
            db.project_id(),
            None,
        )?;
        assert_eq!(source.project()?.project_id, db.project_id());
        Ok(())
    }

    #[test]
    fn unsupported_project_formats_are_refused_without_writing() -> Result<()> {
        use crate::db::{APPLICATION_ID, SCHEMA_VERSION};

        for (application_id, version) in [
            (0, 0),
            (0, SCHEMA_VERSION),
            (APPLICATION_ID, 1),
            (APPLICATION_ID, SCHEMA_VERSION + 1),
        ] {
            let (root, source) = crate::test_support::temp_project()?;
            Connection::open(source.path())?.execute_batch(&format!(
                "PRAGMA application_id = {application_id};
                 PRAGMA user_version = {version};
                 PRAGMA journal_mode = DELETE;"
            ))?;
            let before = std::fs::read(source.path())?;
            for error in [
                Database::open(root.path()).unwrap_err(),
                Database::open_read_only_inspection(root.path()).unwrap_err(),
                Database::open_result_source(source.path(), source.project_id(), None).unwrap_err(),
                Database::inspect_catalog(source.path()).unwrap_err(),
            ] {
                assert_eq!(
                    error.chain().find_map(crate::error::Condition::from_cause),
                    Some(crate::error::Condition::InvalidInput)
                );
            }
            assert_eq!(std::fs::read(source.path())?, before);
            assert!(!root.path().join("state.sqlite-wal").exists());
        }
        Ok(())
    }
}
