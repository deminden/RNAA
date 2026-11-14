//! Scoped limits for catalog JSON and payload verification during inspection.
use crate::Database;
use anyhow::{Context, Result, bail};
use rusqlite::Row;
use std::{fs::File, io::Read, path::Path};

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
pub struct GenerationInspectionLimits {
    pub max_json_bytes: u64,
    pub max_tree_entries: u64,
    pub max_catalog_rows: u64,
    pub config_file_bytes: Option<u64>,
    pub max_tree_depth: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
pub struct GenerationMetadataPlan {
    pub limits: GenerationInspectionLimits,
    pub memory_bytes: u64,
}
impl GenerationMetadataPlan {
    pub fn with_additional_metadata(mut self, bytes: u64) -> Result<Self> {
        let extra = bytes
            .checked_mul(4)
            .context("publication metadata estimate overflow")?;
        self.limits.max_json_bytes = self
            .limits
            .max_json_bytes
            .checked_add(extra)
            .context("publication JSON limit overflow")?;
        self.memory_bytes = extra
            .checked_mul(32)
            .and_then(|n| self.memory_bytes.checked_add(n))
            .context("publication memory estimate overflow")?;
        self.limits.max_catalog_rows = (self.limits.max_json_bytes / 32).max(4096);
        self.limits.max_tree_entries = self.limits.max_catalog_rows;
        Ok(self)
    }
    pub(crate) fn from_encoded(encoded: u64) -> Result<Self> {
        // Pretty seal witnesses can be larger than compact catalog JSON. Keep
        // room for that representation and decoded structures, not just bytes.
        let json = encoded
            .checked_mul(4)
            .and_then(|n| n.checked_add(4096))
            .context("generation inspection JSON estimate overflow")?;
        let memory = json
            .checked_mul(32)
            .and_then(|n| n.checked_add(64 * 1024 * 1024))
            .context("generation inspection memory estimate overflow")?;
        Ok(GenerationMetadataPlan {
            limits: GenerationInspectionLimits {
                max_json_bytes: json,
                max_tree_entries: (json / 32).max(4096),
                max_catalog_rows: (json / 32).max(4096),
                config_file_bytes: None,
                max_tree_depth: 64,
            },
            memory_bytes: memory,
        })
    }

    pub fn with_config_file(mut self, path: &Path) -> Result<Self> {
        let metadata = std::fs::metadata(path)?;
        if !metadata.is_file() {
            bail!("configuration must be a regular file");
        }
        let bytes = metadata.len();
        self.memory_bytes = bytes
            .checked_mul(128)
            .and_then(|n| self.memory_bytes.checked_add(n))
            .context("configuration inspection memory estimate overflow")?;
        self.limits.config_file_bytes = Some(bytes);
        Ok(self)
    }
}

pub(crate) struct CatalogReadBudget {
    limits: Option<GenerationInspectionLimits>,
    bytes: u64,
    rows: u64,
}
impl CatalogReadBudget {
    /// Check borrowed SQLite cells before any owned strings or JSON trees exist.
    pub(crate) fn charge(&mut self, row: &Row<'_>) -> rusqlite::Result<()> {
        let Some(limits) = self.limits else {
            return Ok(());
        };
        let mut bytes = 64_u64;
        for column in 0..row.as_ref().column_count() {
            let size = match row.get_ref(column)? {
                rusqlite::types::ValueRef::Text(value) | rusqlite::types::ValueRef::Blob(value) => {
                    value.len() as u64
                }
                rusqlite::types::ValueRef::Null => 0,
                _ => 8,
            };
            bytes = bytes.saturating_add(size);
        }
        self.bytes = self.bytes.saturating_add(bytes);
        self.rows = self.rows.saturating_add(1);
        if self.bytes > limits.max_json_bytes || self.rows > limits.max_catalog_rows {
            return Err(rusqlite::Error::FromSqlConversionFailure(
                0,
                rusqlite::types::Type::Text,
                std::io::Error::other("catalog rows exceed admitted inspection byte/row limits")
                    .into(),
            ));
        }
        Ok(())
    }
}
impl Database {
    /// Size one ingest subject and its committed variants without retaining the
    /// rest of the cohort. All lengths are measured in SQLite before decoding.
    pub fn run_generation_metadata_plan(&self, run: &str) -> Result<GenerationMetadataPlan> {
        self.check_job()?;
        let mut encoded: i64 = self.read(|connection| {
            Ok(connection.query_row(
                "SELECT
                COALESCE((SELECT SUM(128 + octet_length(remote_files_json) + octet_length(metadata_json)) FROM runs WHERE project_id=?1 AND run_accession=?2),0) +
                COALESCE((SELECT SUM(128 + octet_length(field_name) + octet_length(field_value)) FROM run_metadata WHERE project_id=?1 AND run_accession=?2),0) +
                COALESCE((SELECT SUM(256 + octet_length(path) + octet_length(kind) + octet_length(checksum_type) + octet_length(checksum) + COALESCE(octet_length(shared_path),0) + COALESCE(octet_length(blob_id),0)) FROM artifacts WHERE project_id=?1 AND run_accession=?2),0) +
                COALESCE((SELECT octet_length(config_json) FROM projects WHERE project_id=?1),0) +
                COALESCE((SELECT SUM(256 + COALESCE(octet_length(inventory_json),0) + COALESCE(octet_length(artifacts_json),0)) FROM artifact_generations WHERE project_id=?1 AND subject=?2 AND state='COMMITTED'),0) +
                COALESCE((SELECT SUM(128 + octet_length(r.request_json)) FROM artifact_generations g JOIN scientific_requests r ON r.project_id=g.project_id AND r.request_sha256=g.request_sha256 WHERE g.project_id=?1 AND g.subject=?2 AND g.state='COMMITTED'),0) +
                COALESCE((SELECT SUM(128 + octet_length(b.binding_json)) FROM generation_input_bindings b JOIN artifact_generations g ON g.generation_id=b.generation_id WHERE g.project_id=?1 AND g.subject=?2),0)",
                rusqlite::params![self.project_id(), run],
                |row| row.get(0),
            )?)
        })?;
        if self.read(crate::generations::retained_views::catalog::table_exists)? {
            let views: i64 = self.read(|conn| Ok(conn.query_row("SELECT COALESCE(SUM(512+octet_length(v.descriptor_json)+COALESCE(octet_length(v.view_identity_json),0)),0) FROM generation_shared_views v JOIN artifact_generations g ON g.project_id=v.project_id AND g.generation_id=v.generation_id WHERE g.project_id=?1 AND g.subject=?2",rusqlite::params![self.project_id(),run],|r|r.get(0))?))?;
            encoded = encoded
                .checked_add(views)
                .context("run shared-view metadata size overflow")?;
        }
        self.check_job()?;
        GenerationMetadataPlan::from_encoded(encoded.try_into()?)
    }

    pub(crate) fn inspection_budget(&self) -> CatalogReadBudget {
        CatalogReadBudget {
            limits: self.inspection_limits,
            bytes: 0,
            rows: 0,
        }
    }
    /// Inspect only lengths in SQLite, before copying or decoding JSON values.
    /// Both project analysis heads are included because strict correlation export
    /// can also require the selected DE request.
    pub fn analysis_metadata_plan(&self) -> Result<GenerationMetadataPlan> {
        self.analysis_metadata_plan_with_cohort(false)
    }

    /// Include run/selector metadata when strict export will reconstruct a cohort.
    pub fn analysis_metadata_plan_with_cohort(
        &self,
        include_cohort: bool,
    ) -> Result<GenerationMetadataPlan> {
        self.selected_metadata_plan(include_cohort, false)
    }

    /// All selected per-run quantification heads, including reachable ancestry.
    /// Measure encoded catalog cells before decoding a transcript export inventory.
    pub fn quant_metadata_plan(&self) -> Result<GenerationMetadataPlan> {
        self.selected_metadata_plan(false, true)
    }

    fn selected_metadata_plan(
        &self,
        include_cohort: bool,
        quant: bool,
    ) -> Result<GenerationMetadataPlan> {
        let encoded: i64 = self.read(|connection| {
            let views = if crate::generations::retained_views::catalog::table_exists(connection)? {
                "SELECT generation_id,SUM(512+octet_length(descriptor_json)+COALESCE(octet_length(view_identity_json),0)) AS bytes FROM generation_shared_views WHERE project_id=?1 GROUP BY generation_id"
            } else { "SELECT NULL AS generation_id,0 AS bytes WHERE 0" };
            let sql=format!("WITH RECURSIVE
                roots(id) AS (SELECT generation_id FROM generation_heads WHERE project_id=?1 AND
                    ((?2 AND output_group='quant') OR (NOT ?2 AND subject=?1 AND output_group IN ('de','corr')))),
                edges(consumer,producer) AS (SELECT consumer_generation_id,producer_generation_id FROM generation_dependencies UNION SELECT consumer_generation_id,producer_generation_id FROM generation_import_dependencies),
                reachable(id) AS (SELECT id FROM roots UNION SELECT e.producer FROM edges e JOIN reachable p ON e.consumer=p.id),
                views(generation_id,bytes) AS ({views}),
                sizes(id,bytes) AS (SELECT g.generation_id,
                    length(CAST(COALESCE(g.inventory_json,'') AS BLOB)) +
                    length(CAST(COALESCE(g.artifacts_json,'') AS BLOB)) +
                    length(CAST(COALESCE(r.request_json,'') AS BLOB)) +
                    length(CAST(COALESCE(i.descriptor_json,'') AS BLOB)) + COALESCE(v.bytes,0)
                    FROM reachable p JOIN artifact_generations g ON g.generation_id=p.id
                    LEFT JOIN scientific_requests r ON r.project_id=g.project_id AND r.request_sha256=g.request_sha256
                    LEFT JOIN generation_lineage_imports i ON i.project_id=g.project_id AND i.generation_id=g.generation_id
                    LEFT JOIN views v ON v.generation_id=g.generation_id
                    WHERE g.project_id=?1)
                SELECT COALESCE(SUM(CASE WHEN id IN (SELECT id FROM roots) THEN bytes ELSE 0 END),0) + COALESCE(MAX(bytes),0) FROM sizes");
            Ok(connection.query_row(&sql,
                rusqlite::params![self.project_id(), quant], |row| row.get(0))?)

        })?;
        let mut encoded = u64::try_from(encoded).context("invalid generation metadata size")?;
        if include_cohort {
            let cohort = self.cohort_metadata_bytes()?;
            encoded = encoded
                .checked_add(cohort)
                .context("cohort metadata estimate overflow")?;
        }
        GenerationMetadataPlan::from_encoded(encoded)
    }

    pub(super) fn cohort_metadata_bytes(&self) -> Result<u64> {
        let cohort: i64 = self.read(|connection| {
                let sources = [
                    ("runs", "project_id,study_accession,source_study_accession,run_accession,sample_accession,experiment_accession,library_layout,instrument_platform,instrument_model,remote_files_json,metadata_json,state,last_error,updated_at", "project_id"),
                    ("run_metadata", "run_accession,field_name,field_value", "project_id"),
                    ("inputs", "input_id,input_type", "project_id"),
                    ("metadata_overrides", "id,stored_path,merge_strategy", "project_id"),
                    ("projects", "project_id,root_dir,created_at,config_json", "project_id"),
                    ("cohort_heads h JOIN cohorts c ON c.cohort_id=h.cohort_id", "c.descriptor_json", "h.project_id"),
                ];
                let mut total = 0_i64;
                for (source, columns, project) in sources {
                    // octet_length(column) reads stored byte lengths without
                    // loading or casting an entire large SQLite text value.
                    let lengths = columns.split(',').map(|column|
                        format!("COALESCE(octet_length({column}),0)"))
                        .collect::<Vec<_>>().join(" + ");
                    let sql = format!("SELECT COALESCE(SUM(128 + {lengths}),0) FROM {source} WHERE {project}=?1");
                    let bytes: i64 = connection.query_row(&sql, [self.project_id()], |row| row.get(0))?;
                    total = total.checked_add(bytes).context("cohort metadata size overflow")?;
                }
                Ok(total)
            })?;
        cohort.try_into().context("invalid cohort metadata size")
    }

    /// Preserve ownership/transaction fences on a clone while limiting its reads.
    pub fn with_inspection_limits(&self, limits: GenerationInspectionLimits) -> Result<Self> {
        if limits.max_json_bytes == 0
            || limits.max_tree_entries == 0
            || limits.max_catalog_rows == 0
            || limits.max_tree_depth == 0
            || limits.max_tree_depth > 1024
            || limits.max_json_bytes == u64::MAX
        {
            bail!("invalid generation inspection limits");
        }
        let mut bounded = self.clone();
        bounded.inspection_limits = Some(limits);
        Ok(bounded)
    }

    pub fn load_inspection_config(&self, path: &Path) -> Result<crate::ProjectConfig> {
        if let Some(bytes) = self
            .inspection_limits
            .and_then(|limits| limits.config_file_bytes)
        {
            crate::ProjectConfig::load_checked(path, bytes, &|| self.check_job())
        } else {
            crate::ProjectConfig::load(path)
        }
    }

    pub(crate) fn inspection_text(&self, row: &Row<'_>, index: usize) -> rusqlite::Result<String> {
        let text = row.get_ref(index)?.as_str().map_err(|error| {
            rusqlite::Error::FromSqlConversionFailure(
                index,
                rusqlite::types::Type::Text,
                Box::new(error),
            )
        })?;
        if self
            .inspection_limits
            .is_some_and(|limits| text.len() as u64 > limits.max_json_bytes)
        {
            return Err(rusqlite::Error::FromSqlConversionFailure(
                index,
                rusqlite::types::Type::Text,
                std::io::Error::other("catalog JSON exceeds its admitted inspection byte limit")
                    .into(),
            ));
        }
        Ok(text.to_owned())
    }

    pub(crate) fn inspection_optional_text(
        &self,
        row: &Row<'_>,
        index: usize,
    ) -> rusqlite::Result<Option<String>> {
        if matches!(row.get_ref(index)?, rusqlite::types::ValueRef::Null) {
            Ok(None)
        } else {
            self.inspection_text(row, index).map(Some)
        }
    }

    pub(super) fn read_seal_witness(&self, path: &Path) -> Result<Vec<u8>> {
        self.read_inspection_document(path, "seal witness")
    }

    /// Read a document under this handle's admitted byte cap and job fence.
    /// Unscoped handles retain their existing unrestricted inspection contract.
    pub fn read_inspection_document(&self, path: &Path, kind: &str) -> Result<Vec<u8>> {
        let Some(limits) = self.inspection_limits else {
            return Ok(std::fs::read(path)?);
        };
        let file = File::open(path)?;
        if file.metadata()?.len() > limits.max_json_bytes {
            bail!("{kind} exceeds its admitted inspection byte limit");
        }
        let mut input = file.take(limits.max_json_bytes + 1);
        let mut bytes = Vec::new();
        let mut buffer = [0; 64 * 1024];
        loop {
            self.check_job()?;
            let count = input.read(&mut buffer)?;
            if count == 0 {
                break;
            }
            if bytes.len() as u64 + count as u64 > limits.max_json_bytes {
                bail!("{kind} grew past its admitted inspection byte limit");
            }
            bytes.extend_from_slice(&buffer[..count]);
        }
        Ok(bytes)
    }
}
