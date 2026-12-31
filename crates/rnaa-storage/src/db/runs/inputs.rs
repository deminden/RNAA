//! What a project was asked to hold: accessions, and tables of metadata.
use super::*;

impl Database {
    pub fn add_input(&self, input_id: &str, input_type: InputType) -> Result<()> {
        self.write(|conn| {
            let changed = conn.execute(
                "INSERT OR IGNORE INTO inputs (project_id, input_id, input_type, added_at) VALUES (?1, ?2, ?3, ?4)",
                params![self.project_id, input_id, input_type.as_str(), now_rfc3339()],
            )
            .with_context(|| format!("failed to add input {input_id}"))?;
            if changed > 0 {
                self.invalidate_analysis_tx(conn, crate::AnalysisInvalidation::Existing, "cohort selectors changed; resolve again")?;
            }
            Ok(())
        })
    }

    /// Forget an input. Returns whether the project had it.
    pub fn remove_input(&self, input_id: &str, input_type: InputType) -> Result<bool> {
        self.remove_selector(
            "DELETE FROM inputs WHERE project_id = ?1 AND input_id = ?2 AND input_type = ?3",
            params![self.project_id, input_id, input_type.as_str()],
        )
    }

    /// Forget a metadata table. Its copy stays on disk.
    pub fn remove_metadata_override(&self, id: i64) -> Result<bool> {
        self.remove_selector(
            "DELETE FROM metadata_overrides WHERE project_id = ?1 AND id = ?2",
            params![self.project_id, id],
        )
    }

    pub(super) fn remove_selector(
        &self,
        statement: &str,
        values: impl rusqlite::Params,
    ) -> Result<bool> {
        self.write(|conn| {
            let removed = conn.execute(statement, values)? > 0;
            if removed {
                self.invalidate_analysis_tx(
                    conn,
                    crate::AnalysisInvalidation::Existing,
                    "cohort selectors changed; resolve again",
                )?;
            }
            Ok(removed)
        })
    }

    pub fn list_inputs(&self) -> Result<Vec<InputRecord>> {
        self.read_cached_rows(
            "SELECT project_id, input_id, input_type, added_at FROM inputs ORDER BY added_at, input_id",
            [],
            |row| {
                Ok(InputRecord {
                    project_id: row.get(0)?,
                    input_id: row.get(1)?,
                    input_type: InputType::from_str(row.get_ref(2)?.as_str()?)?,
                    added_at: row.get(3)?,
                })
            },
        )
    }

    pub fn add_metadata_override(
        &self,
        source_path: &Path,
        stored_path: &Path,
        merge_strategy: MetadataMergeStrategy,
    ) -> Result<()> {
        self.replace_metadata_override(source_path, stored_path, merge_strategy, |_| false)
            .map(drop)
    }

    /// Add a table as the last one, in place of those with a source path that
    /// `replaces` accepts. Returns how many it replaced; their copies stay on disk.
    pub fn replace_metadata_override(
        &self,
        source_path: &Path,
        stored_path: &Path,
        merge_strategy: MetadataMergeStrategy,
        replaces: impl Fn(&Path) -> bool,
    ) -> Result<usize> {
        let earlier: Vec<i64> = self
            .list_metadata_overrides()?
            .into_iter()
            .filter(|table| replaces(Path::new(&table.source_path)))
            .map(|table| table.id)
            .collect();
        self.write(|conn| {
            for id in &earlier {
                conn.execute(
                    "DELETE FROM metadata_overrides WHERE project_id = ?1 AND id = ?2",
                    params![self.project_id, id],
                )?;
            }
            conn.execute(
                "INSERT INTO metadata_overrides (project_id, source_path, stored_path, merge_strategy, added_at) VALUES (?1, ?2, ?3, ?4, ?5)",
                params![
                    self.project_id,
                    source_path.display().to_string(),
                    stored_path.display().to_string(),
                    serde_json::to_string(&merge_strategy)?,
                    now_rfc3339()
                ],
            )
            .with_context(|| {
                format!(
                    "failed to register metadata override {}",
                    stored_path.display()
                )
            })?;
            self.invalidate_analysis_tx(conn, crate::AnalysisInvalidation::Existing, "metadata overrides changed; resolve again")?;
            Ok(earlier.len())
        })
    }

    pub fn list_metadata_overrides(&self) -> Result<Vec<MetadataOverrideRecord>> {
        self.read_cached_rows(
            "SELECT id, project_id, source_path, stored_path, merge_strategy, added_at FROM metadata_overrides ORDER BY id",
            [],
            |row| {
                Ok(MetadataOverrideRecord {
                    id: row.get(0)?,
                    project_id: row.get(1)?,
                    source_path: row.get(2)?,
                    stored_path: row.get(3)?,
                    merge_strategy: serde_json::from_str(row.get_ref(4)?.as_str()?)
                        .context("failed to parse stored merge strategy")?,
                    added_at: row.get(5)?,
                })
            },
        )
    }
}
