//! Foreign result inspection never migrates, recovers or mutates a source project.
use super::*;
use rusqlite::OpenFlags;

impl Database {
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
        let conn = Connection::open_with_flags(&self.path, OpenFlags::SQLITE_OPEN_READ_ONLY)?;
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
        // Schema 23 adds only optional operational view associations. The
        // scientific authority from schema 22 remains readable without opening
        // a writer or silently upgrading another project's catalog.
        let expected: Vec<_> = MIGRATIONS.iter().map(|(v, _)| v.to_string()).collect();
        if versions != expected && versions != expected[..22] {
            bail!("shared result source requires the current project schema");
        }
        Ok(conn)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn previous_scientific_schema_is_inspected_without_upgrading_it() -> Result<()> {
        let root = tempfile::tempdir()?;
        let source = Database::create(root.path(), &ProjectConfig::default())?;
        let conn = Connection::open(source.path())?;
        conn.execute_batch("DROP TABLE generation_shared_views; DELETE FROM schema_migrations WHERE version='0023_retained_views'; PRAGMA wal_checkpoint(TRUNCATE);")?;
        drop(conn);
        let bytes = std::fs::read(source.path())?;
        let readonly = Database::open_result_source(source.path(), source.project_id(), None)?;
        readonly.shared_result_metadata_plan()?;
        readonly.analysis_metadata_plan()?;
        readonly.quant_metadata_plan()?;
        readonly.run_generation_metadata_plan("RUN")?;
        assert!(readonly.list_artifacts()?.is_empty());
        assert_eq!(std::fs::read(source.path())?, bytes);
        let conn = Connection::open(source.path())?;
        assert!(!crate::generations::retained_views::catalog::table_exists(
            &conn
        )?);
        // Removing any earlier scientific migration cannot be mistaken for the
        // supported optional-association difference.
        conn.execute("DELETE FROM schema_migrations WHERE version=(SELECT MIN(version) FROM schema_migrations)",[])?;
        assert!(Database::open_result_source(source.path(), source.project_id(), None).is_err());
        Ok(())
    }
}
