//! Foreign result inspection never migrates, recovers or mutates a source project.
use super::*;
use rusqlite::OpenFlags;
#[cfg(test)]
mod representation_tests;

impl Database {
    /// Keep all nested provenance readers on the caller's existing read-only
    /// connection and one snapshot. This never promotes a foreign catalog to a
    /// writer. The caller authenticates project identity and schema in-snapshot.
    pub(crate) fn with_existing_read_snapshot<T>(
        path: &Path,
        project: &str,
        connection: Connection,
        operation: impl FnOnce(&Self) -> Result<T>,
    ) -> Result<T> {
        connection.pragma_update(None, "query_only", true)?;
        connection.execute_batch("BEGIN DEFERRED")?;
        let shared = Arc::new(Mutex::new(AtomicConnection {
            connection,
            active: true,
        }));
        let _scope = AtomicScope(shared.clone());
        let context = Self {
            path: path.into(),
            project_id: project.into(),
            read_only: true,
            inspection_owner: None,
            job: None,
            job_checks: None,
            transaction: Some(shared),
            generation_maintenance: false,
            inspection_limits: None,
        };
        operation(&context)
    }

    /// Open a supported existing project for bounded retained-format inspection.
    /// This never opens a writer, creates a catalog, or runs migrations/backfills.
    pub fn open_representation_inspection(root: &Path) -> Result<Self> {
        // Resolve directory aliases (notably macOS /var -> /private/var) while
        // still refusing a symbolic link substituted for the catalog itself.
        let path = std::fs::canonicalize(root)?.join("state.sqlite");
        if !path.symlink_metadata()?.is_file() {
            bail!("representation inspection requires a regular project catalog");
        }
        let connection = Connection::open_with_flags(
            &path,
            OpenFlags::SQLITE_OPEN_READ_ONLY | OpenFlags::SQLITE_OPEN_NOFOLLOW,
        )?;
        let project: String =
            connection.query_row("SELECT project_id FROM projects LIMIT 1", [], |row| {
                let value = row
                    .get_ref(0)?
                    .as_str()
                    .map_err(|_| rusqlite::Error::InvalidQuery)?;
                if value.len() > 16384 {
                    return Err(rusqlite::Error::InvalidQuery);
                }
                Ok(value.to_string())
            })?;
        drop(connection);
        Self::open_result_source(&path, &project, None)
    }

    pub(crate) fn representation_writer(
        &self,
        guard: &crate::generations::pins::MaintenanceGuard,
    ) -> Result<Self> {
        if !self.read_only
            || self.job.is_some()
            || self.inspection_owner.is_some()
            || self.has_atomic_session()
        {
            bail!("representation migration cannot promote a worker or foreign-source context");
        }
        // Revalidates the complete known prefix before opening a writer. The
        // caller retains exclusive project access for this entire handoff.
        self.connect_read_only()?;
        let mut writable = self.clone();
        writable.read_only = false;
        writable.generation_maintenance = true;
        guard.validate(&writable)?;
        Ok(writable)
    }

    pub(crate) fn upgrade_representation_catalog(
        &self,
        guard: &crate::generations::pins::MaintenanceGuard,
    ) -> Result<()> {
        guard.validate(self)?;
        self.connect_read_only()?;
        let operational = MIGRATIONS
            .get(22..25)
            .context("format migration schema suffix missing")?;
        if operational.iter().map(|(version, _)| *version).ne([
            "0023_retained_views",
            "0024_representations",
            "0025_shared_representations",
        ]) {
            bail!("format migration schema suffix requires an explicit compatibility review");
        }
        let connection = Self::connect_path(self.path())?;
        let transaction = rusqlite::Transaction::new_unchecked(
            &connection,
            rusqlite::TransactionBehavior::Immediate,
        )?;
        // Do not call generic migrate/open: future scientific migrations and
        // backfills must not silently become part of a format-only operation.
        for (version, sql) in operational {
            let present: bool = transaction.query_row(
                "SELECT EXISTS(SELECT 1 FROM schema_migrations WHERE version=?1)",
                [version],
                |row| row.get(0),
            )?;
            if !present {
                transaction.execute_batch(sql)?;
                transaction.execute(
                    "INSERT INTO schema_migrations(version,applied_at) VALUES(?1,?2)",
                    params![version, now_rfc3339()],
                )?;
            }
        }
        transaction.commit()?;
        Ok(())
    }

    pub(crate) fn shared_result_metadata_plan(
        &self,
    ) -> Result<crate::generations::GenerationMetadataPlan> {
        let encoded = self.read(|conn| {
            let sources = [
                ("artifact_generations", "inventory_json,artifacts_json"),
                ("scientific_requests", "request_json"),
                ("generation_input_bindings", "binding_json"),
                ("generation_binding_pruning", "artifact_json"),
                ("generation_lineage_imports", "descriptor_json"),
                ("generation_dependencies", "artifact_json"),
                ("generation_import_dependencies", "artifact_json"),
            ];
            let mut bytes = 0_u64;
            for (table, columns) in sources {
                let terms = columns.split(',').map(|c| format!("COALESCE(octet_length({c}),0)")).collect::<Vec<_>>().join("+");
                let amount:i64 = conn.query_row(&format!("SELECT COALESCE(SUM(256+{terms}),0) FROM {table}"),[],|r|r.get(0))?;
                bytes=bytes.checked_add(amount.try_into()?).context("shared result metadata size overflow")?;
            }
            if crate::generations::retained_views::catalog::table_exists(conn)? {
                let views:i64 = conn.query_row("SELECT COALESCE(SUM(512+octet_length(descriptor_json)+COALESCE(octet_length(view_identity_json),0)),0) FROM generation_shared_views",[],|r|r.get(0))?;
                bytes=bytes.checked_add(views.try_into()?).context("shared view metadata size overflow")?;
            }
            // Stage manifests are decoded by consumers; include their witnessed
            // sizes before materializing any catalog or payload JSON.
            let manifests:i64=conn.query_row("SELECT COALESCE(SUM(f.bytes),0) FROM generation_files f JOIN artifact_generations g ON g.generation_id=f.generation_id WHERE g.state='COMMITTED' AND f.path LIKE '%.json'",[],|r|r.get(0))?;
            bytes.checked_add(manifests.try_into()?).context("shared result manifest estimate overflow")
        })?;
        crate::generations::GenerationMetadataPlan::from_encoded(encoded)
    }

    pub(crate) fn open_result_source(
        path: &Path,
        project_id: &str,
        owner: Option<&Database>,
    ) -> Result<Self> {
        let db = Self {
            path: path.into(),
            project_id: project_id.into(),
            read_only: true,
            inspection_owner: owner.cloned().map(Arc::new),
            job: None,
            job_checks: None,
            transaction: None,
            generation_maintenance: false,
            inspection_limits: None,
        };
        db.connect_read_only()?;
        Ok(db)
    }

    pub(super) fn ensure_writable(&self) -> Result<()> {
        if self.read_only {
            bail!("shared result source catalog is read-only");
        }
        Ok(())
    }

    pub(super) fn connect_read_only(&self) -> Result<Connection> {
        self.check_job()?;
        if !self.path.symlink_metadata()?.is_file() {
            bail!("shared result source catalog must be a regular file");
        }
        let mut conn = Connection::open_with_flags(&self.path, OpenFlags::SQLITE_OPEN_READ_ONLY)?;
        super::count_connection(&mut conn)?;
        conn.busy_timeout(Duration::from_secs(5))?;
        conn.pragma_update(None, "query_only", true)?;
        let ids = conn
            .prepare("SELECT project_id FROM projects LIMIT 2")?
            .query_map([], |row| {
                let value = row.get_ref(0)?.as_str().map_err(|e| {
                    rusqlite::Error::FromSqlConversionFailure(
                        0,
                        rusqlite::types::Type::Text,
                        Box::new(e),
                    )
                })?;
                if value.len() > 16384 {
                    return Err(rusqlite::Error::InvalidQuery);
                }
                Ok(value.to_string())
            })?
            .collect::<std::result::Result<Vec<_>, _>>()?;
        if ids != [self.project_id.clone()] {
            bail!("shared result source project identity changed");
        }
        // Recheck on every connection: a concurrent source upgrade cannot
        // silently change the provenance contract after initial discovery.
        let versions = conn
            .prepare("SELECT version FROM schema_migrations ORDER BY version LIMIT ?1")?
            .query_map([i64::try_from(MIGRATIONS.len() + 1)?], |row| {
                let value = row.get_ref(0)?.as_str().map_err(|e| {
                    rusqlite::Error::FromSqlConversionFailure(
                        0,
                        rusqlite::types::Type::Text,
                        Box::new(e),
                    )
                })?;
                if value.len() > 16384 {
                    return Err(rusqlite::Error::InvalidQuery);
                }
                Ok(value.to_string())
            })?
            .collect::<std::result::Result<Vec<_>, _>>()?;
        // Schemas 23 through 25 add operational associations without replacing
        // original scientific payload authority. Inspect complete known prefixes
        // without opening a writer or silently upgrading a foreign project.
        // A future migration requires an explicit compatibility review here.
        let expected: Vec<_> = MIGRATIONS.iter().map(|(v, _)| v.to_string()).collect();
        if !matches!(versions.len(), 22..=25) || versions != expected[..versions.len()] {
            bail!("shared result source requires the current project schema");
        }
        Ok(conn)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nested_readers_share_one_existing_snapshot_and_cannot_escape_it() -> Result<()> {
        let root = tempfile::tempdir()?;
        let source = Database::create(root.path(), &ProjectConfig::default())?;
        let connection =
            Connection::open_with_flags(source.path(), OpenFlags::SQLITE_OPEN_READ_ONLY)?;
        let mut escaped = None;
        Database::with_existing_read_snapshot(
            source.path(),
            source.project_id(),
            connection,
            |db| {
                let original = db.project()?.config_json;
                let mut changed = ProjectConfig::default();
                changed.resources.cpu_threads = 3;
                source.set_project_config(&changed)?;
                assert_eq!(db.project()?.config_json, original);
                assert_ne!(source.project()?.config_json, original);
                assert!(db.set_project_config(&changed).is_err());
                escaped = Some(db.clone());
                Ok(())
            },
        )?;
        assert!(escaped.unwrap().project().is_err());
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn representation_inspection_neither_creates_a_missing_project_nor_follows_a_catalog_link()
    -> Result<()> {
        let root = tempfile::tempdir()?;
        let absent = root.path().join("missing");
        assert!(Database::open_representation_inspection(&absent).is_err());
        assert!(!absent.exists());
        let project = root.path().join("real");
        std::fs::create_dir(&project)?;
        let db = Database::create(&project, &ProjectConfig::default())?;
        let alias = root.path().join("alias");
        std::fs::create_dir(&alias)?;
        std::os::unix::fs::symlink(db.path(), alias.join("state.sqlite"))?;
        let before = std::fs::read(db.path())?;
        assert!(Database::open_representation_inspection(&alias).is_err());
        assert_eq!(std::fs::read(db.path())?, before);
        Ok(())
    }

    #[test]
    fn previous_scientific_schemas_are_inspected_without_upgrading_them() -> Result<()> {
        for version in [22, 23, 24] {
            let root = tempfile::tempdir()?;
            let source = Database::create(root.path(), &ProjectConfig::default())?;
            let conn = Connection::open(source.path())?;
            conn.execute_batch("DROP TRIGGER shared_representation_blocks_retirement_insert; DROP TRIGGER shared_representation_blocks_retirement_update; DROP TRIGGER shared_representation_requires_live_generation; DROP TRIGGER shared_representation_state_is_monotonic; DROP TABLE generation_shared_representations; DELETE FROM schema_migrations WHERE version='0025_shared_representations';")?;
            if version < 24 {
                conn.execute_batch("DROP TABLE generation_representations; ALTER TABLE generation_retirements DROP COLUMN representations_json; DELETE FROM schema_migrations WHERE version='0024_representations';")?;
            }
            if version == 22 {
                conn.execute_batch("DROP TABLE generation_shared_views; DELETE FROM schema_migrations WHERE version='0023_retained_views';")?;
            }
            conn.execute_batch("PRAGMA wal_checkpoint(TRUNCATE);")?;
            drop(conn);
            let bytes = std::fs::read(source.path())?;
            let readonly = Database::open_result_source(source.path(), source.project_id(), None)?;
            let public = Database::open_representation_inspection(root.path())?;
            assert_eq!(public.project_id(), source.project_id());
            assert!(
                public
                    .set_project_config(&ProjectConfig::default())
                    .is_err()
            );
            public.representation_metadata_plan()?;
            readonly.shared_result_metadata_plan()?;
            readonly.analysis_metadata_plan()?;
            readonly.quant_metadata_plan()?;
            readonly.run_generation_metadata_plan("RUN")?;
            assert!(readonly.list_artifacts()?.is_empty());
            assert_eq!(std::fs::read(source.path())?, bytes);
            let conn = Connection::open(source.path())?;
            assert_eq!(
                crate::generations::retained_views::catalog::table_exists(&conn)?,
                version >= 23
            );
            assert_eq!(
                crate::generations::representations::catalog::table_exists(&conn)?,
                version >= 24
            );
            let count: i64 =
                conn.query_row("SELECT COUNT(*) FROM schema_migrations", [], |r| r.get(0))?;
            assert_eq!(count, version);
            // An earlier scientific migration may never be treated as an
            // optional operational-association difference.
            conn.execute("DELETE FROM schema_migrations WHERE version=(SELECT MIN(version) FROM schema_migrations)",[])?;
            assert!(
                Database::open_result_source(source.path(), source.project_id(), None).is_err()
            );
        }
        Ok(())
    }
}
