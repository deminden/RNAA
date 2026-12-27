//! Scoped limits for catalog JSON and payload verification during inspection.
use crate::db::{catalog_text, optional_catalog_text};
use crate::error::{Condition, io_error, tag};
use crate::resources::{DiskRequest, ResourceRequest};
use crate::shared_store::ViewBudget;
use crate::{Database, Fence, db::Connection};
use anyhow::{Context, Result, anyhow, bail};
use rusqlite::Row;
use std::{fs::File, io::Read, path::Path};

enum InspectionRoots {
    Analysis,
    Quant,
    Report,
}

const RUN_COLUMNS: &str = "project_id,study_accession,source_study_accession,run_accession,sample_accession,experiment_accession,library_layout,instrument_platform,instrument_model,remote_files_json,state,last_error,updated_at";
const PROJECT_COLUMNS: &str = "project_id,root_dir,created_at,config_json";

pub(super) enum CohortMetadataScope<'a> {
    All,
    Run(&'a str),
    Selected(&'a str),
}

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
    /// Fixed process allowance included in each metadata reservation.
    pub const PROCESS_MEMORY_BYTES: u64 = 64 * 1024 * 1024;
    /// Process and streaming workspace for a download worker.
    pub const DOWNLOAD_PROCESS_MEMORY_BYTES: u64 = 48 * 1024 * 1024;
    pub(super) const CATALOG_MEMORY_FACTOR: u64 = 32;
    // Analysis holds typed catalog records alongside bounded scientific model
    // and table workspaces. Charge 16 bytes of workspace per admitted JSON byte
    // after the fourfold compact-to-witness expansion.
    pub(super) const ANALYSIS_CATALOG_MEMORY_FACTOR: u64 = 16;

    /// Account for pages left resident by the preceding engine after its data drops.
    pub fn retained_process_memory(fallback_bytes: u64) -> u64 {
        crate::process_memory::current_process_data_rss()
            .unwrap_or(fallback_bytes)
            .saturating_sub(Self::PROCESS_MEMORY_BYTES)
    }

    /// Allow for publication documents, catalog writes and any local view copies.
    pub fn publication_disk_bytes(&self, view_bytes: u64) -> Result<u64> {
        self.limits
            .max_json_bytes
            .checked_mul(16)
            .and_then(|bytes| bytes.checked_add(16 * 1024 * 1024))
            .and_then(|bytes| bytes.checked_add(view_bytes))
            .context("publication disk estimate overflow")
    }

    /// Budget the project documents and both sides of any shared view fallback.
    pub fn publication_request(
        &self,
        project: &Path,
        shared: Option<(&Path, ViewBudget)>,
        working_memory: u64,
    ) -> Result<ResourceRequest> {
        let view = shared.map(|(_, budget)| budget);
        let memory_bytes = self
            .memory_bytes
            .checked_add(working_memory)
            .and_then(|bytes| bytes.checked_add(view.map_or(0, |view| view.memory_bytes)))
            .context("publication memory estimate overflow")?;
        let local_bytes = self.publication_disk_bytes(view.map_or(0, |view| view.local_bytes))?;
        let mut request = ResourceRequest::on_disk(1, memory_bytes, project.into(), local_bytes);
        if let Some((root, view)) = shared {
            request
                .disks
                .push(DiskRequest::new(root, view.shared_bytes));
        }
        Ok(request)
    }

    pub fn with_additional_metadata(self, bytes: u64) -> Result<Self> {
        self.with_publication_documents(bytes, 0)
    }

    /// Extend the JSON limit for both decoded documents and streamed writes.
    /// The caller accounts separately for the data used to encode those writes.
    pub fn with_publication_documents(mut self, decoded: u64, streamed: u64) -> Result<Self> {
        let extra = decoded
            .checked_add(streamed)
            .and_then(|bytes| bytes.checked_mul(4))
            .context("publication metadata estimate overflow")?;
        self.limits.max_json_bytes = self
            .limits
            .max_json_bytes
            .checked_add(extra)
            .context("publication JSON limit overflow")?;
        self.memory_bytes = decoded
            .checked_mul(128)
            .and_then(|bytes| bytes.checked_add(streamed.checked_mul(4)?))
            .and_then(|n| self.memory_bytes.checked_add(n))
            .context("publication memory estimate overflow")?;
        self.limits.max_catalog_rows = (self.limits.max_json_bytes / 32).max(4096);
        self.limits.max_tree_entries = self.limits.max_catalog_rows;
        Ok(self)
    }
    pub(crate) fn from_encoded(encoded: u64) -> Result<Self> {
        Self::from_encoded_with_memory_factor(encoded, Self::CATALOG_MEMORY_FACTOR)
    }

    pub(super) fn from_encoded_with_memory_factor(encoded: u64, factor: u64) -> Result<Self> {
        // Pretty seal witnesses can be larger than compact catalog JSON. Keep
        // room for that representation and decoded structures, not just bytes.
        let json = encoded
            .checked_mul(4)
            .and_then(|n| n.checked_add(4096))
            .context("generation inspection JSON estimate overflow")?;
        Ok(GenerationMetadataPlan {
            limits: GenerationInspectionLimits {
                max_json_bytes: json,
                max_tree_entries: (json / 32).max(4096),
                max_catalog_rows: (json / 32).max(4096),
                config_file_bytes: None,
                max_tree_depth: 64,
            },
            memory_bytes: Self::memory_for_json(json, factor)?,
        })
    }

    pub(crate) fn memory_for_json(json: u64, factor: u64) -> Result<u64> {
        json.checked_mul(factor)
            .and_then(|n| n.checked_add(Self::PROCESS_MEMORY_BYTES))
            .context("generation inspection memory estimate overflow")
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
    /// Collect decoded records only after charging their borrowed catalog rows.
    pub(crate) fn query_collect<T, C: FromIterator<T>>(
        &mut self,
        statement: &mut rusqlite::Statement<'_>,
        params: impl rusqlite::Params,
        mut decode: impl FnMut(&Row<'_>) -> Result<T>,
    ) -> Result<C> {
        statement
            .query_and_then(params, |row| {
                self.charge(row)?;
                decode(row)
            })?
            .collect()
    }

    /// Check borrowed SQLite cells before any owned strings or JSON trees exist.
    pub(crate) fn charge(&mut self, row: &Row<'_>) -> rusqlite::Result<()> {
        self.charge_columns(row, 0..row.as_ref().column_count())
    }

    /// Charge the columns that stay live across rows. Streamed documents have
    /// their own per-document bound.
    pub(crate) fn charge_columns(
        &mut self,
        row: &Row<'_>,
        columns: std::ops::Range<usize>,
    ) -> rusqlite::Result<()> {
        let Some(limits) = self.limits else {
            return Ok(());
        };
        let mut bytes = 64_u64;
        for column in columns {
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
                io_error(
                    std::io::ErrorKind::Other,
                    tag(
                        anyhow!("catalog rows exceed admitted inspection byte/row limits"),
                        Condition::ResourceRefused,
                    ),
                )
                .into(),
            ));
        }
        Ok(())
    }
}
impl Database {
    /// Collect one cached query using a fresh inspection budget.
    pub(crate) fn read_cached_rows<T, C: FromIterator<T>>(
        &self,
        sql: &str,
        params: impl rusqlite::Params,
        decode: impl FnMut(&Row<'_>) -> Result<T>,
    ) -> Result<C> {
        self.read(|connection| {
            self.inspection_budget().query_collect(
                &mut *connection.prepare_cached(sql)?,
                params,
                decode,
            )
        })
    }

    /// Bound reads of the project row before inspecting its configuration.
    pub fn project_record_metadata_plan(&self) -> Result<GenerationMetadataPlan> {
        self.check_job()?;
        let encoded = self.read(|connection| {
            connection.catalog_rows_bytes(&[("projects", PROJECT_COLUMNS, 64, "")], [])
        })?;
        let mut plan = GenerationMetadataPlan::from_encoded_with_memory_factor(encoded, 0)?;
        plan.memory_bytes = plan.memory_bytes.max(
            plan.limits
                .max_json_bytes
                .checked_mul(2)
                .and_then(|n| n.checked_add(128 * 1024))
                .context("project record inspection estimate overflow")?,
        );
        Ok(plan)
    }

    /// Size the selected extraction and, for a reuse attempt, the candidates
    /// with one of these requests. Older download and count generations for the run
    /// can still supply ancestry and pruning evidence.
    pub fn extraction_metadata_plan(
        &self,
        run: &str,
        requests: &[&str],
    ) -> Result<GenerationMetadataPlan> {
        self.ingest_metadata_plan(
            run,
            "WITH scoped(id) AS (
                SELECT g.generation_id FROM artifact_generations g WHERE g.project_id=?1 AND g.subject=?2
                AND (g.output_group<>'extract' OR g.request_sha256 IN (SELECT value FROM json_each(?3))
                     OR EXISTS (SELECT 1 FROM generation_heads h WHERE h.project_id=?1
                     AND h.subject=?2 AND h.output_group='extract' AND h.generation_id=g.generation_id))
            ) SELECT
            COALESCE((SELECT SUM(256 + octet_length(path) + octet_length(kind) + octet_length(checksum_type) + octet_length(checksum) + COALESCE(octet_length(shared_path),0) + COALESCE(octet_length(blob_id),0)) FROM artifacts WHERE project_id=?1 AND run_accession=?2),0) +
            COALESCE((SELECT SUM(256 + COALESCE(octet_length(inventory_json),0) + COALESCE(octet_length(artifacts_json),0)) FROM scoped s JOIN artifact_generations g ON g.generation_id=s.id WHERE g.state='COMMITTED'),0) +
            COALESCE((SELECT SUM(128 + octet_length(r.request_json)) FROM scoped s JOIN artifact_generations g ON g.generation_id=s.id JOIN scientific_requests r ON r.project_id=g.project_id AND r.request_sha256=g.request_sha256 WHERE g.state='COMMITTED'),0) +
            COALESCE((SELECT SUM(128 + octet_length(b.binding_json)) FROM scoped s JOIN generation_input_bindings b ON b.generation_id=s.id),0) +
            COALESCE((SELECT SUM(512 + octet_length(v.descriptor_json) + COALESCE(octet_length(v.view_identity_json),0))
                FROM generation_shared_views v JOIN scoped s ON s.id=v.generation_id WHERE v.project_id=?1),0)",
            rusqlite::params![self.project_id(), run, serde_json::to_string(requests)?],
            "extraction catalog allowance overflow",
        )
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
    /// Include run/selector metadata when strict export will reconstruct a cohort.
    pub fn analysis_metadata_plan(&self, include_cohort: bool) -> Result<GenerationMetadataPlan> {
        self.selected_metadata_plan(InspectionRoots::Analysis, include_cohort)
    }

    /// All selected per-run quantification heads, including reachable ancestry.
    /// Measure encoded catalog cells before decoding a transcript export inventory.
    pub fn quant_metadata_plan(&self) -> Result<GenerationMetadataPlan> {
        self.selected_metadata_plan(InspectionRoots::Quant, false)
    }

    /// Bound project analysis heads, count diagnostics and rendered run fields.
    pub fn report_metadata_plan(&self) -> Result<GenerationMetadataPlan> {
        self.selected_metadata_plan(InspectionRoots::Report, false)
    }

    fn selected_metadata_plan(
        &self,
        roots: InspectionRoots,
        include_cohort: bool,
    ) -> Result<GenerationMetadataPlan> {
        let analysis = !matches!(roots, InspectionRoots::Quant);
        let quant = !matches!(roots, InspectionRoots::Analysis);
        let (encoded, report_rows) = self.read(|connection| {
            let sql = "WITH RECURSIVE
                roots(id) AS (SELECT generation_id FROM generation_heads WHERE project_id=?1 AND
                    ((?2 AND subject=?1 AND output_group IN ('de','corr')) OR (?3 AND output_group='quant'))),
                reachable(id) AS (SELECT id FROM roots UNION SELECT e.producer_generation_id FROM generation_dependencies e JOIN reachable p ON e.consumer_generation_id=p.id),
                sizes(id,bytes) AS (SELECT g.generation_id,
                    COALESCE(octet_length(g.inventory_json),0) +
                    COALESCE(octet_length(g.artifacts_json),0) +
                    COALESCE(octet_length(r.request_json),0) +
                    COALESCE((SELECT SUM(512+octet_length(v.descriptor_json)+COALESCE(octet_length(v.view_identity_json),0))
                        FROM generation_shared_views v WHERE v.project_id=g.project_id AND v.generation_id=g.generation_id),0)
                    FROM reachable p JOIN artifact_generations g ON g.generation_id=p.id
                    LEFT JOIN scientific_requests r ON r.project_id=g.project_id AND r.request_sha256=g.request_sha256
                    WHERE g.project_id=?1)
                SELECT COALESCE(SUM(CASE WHEN id IN (SELECT id FROM roots) THEN bytes ELSE 0 END),0) + COALESCE(MAX(bytes),0) FROM sizes";
            let catalog: i64 = connection.query_row(sql,
                rusqlite::params![self.project_id(), analysis, quant], |row| row.get(0))?;
            let cohort = if include_cohort {
                self.cohort_metadata_bytes(connection, CohortMetadataScope::All)?
            } else {
                0
            };
            let encoded = u64::try_from(catalog)?
                .checked_add(cohort)
                .context("cohort metadata estimate overflow")?;
            let report_rows = if matches!(roots, InspectionRoots::Report) {
                self.report_run_bytes(connection)?
            } else {
                0
            };
            Ok((encoded, report_rows))
        })?;
        let plan = if matches!(roots, InspectionRoots::Analysis) {
            GenerationMetadataPlan::from_encoded_with_memory_factor(
                encoded,
                GenerationMetadataPlan::ANALYSIS_CATALOG_MEMORY_FACTOR,
            )?
        } else {
            GenerationMetadataPlan::from_encoded(encoded)?
        };
        if report_rows == 0 {
            return Ok(plan);
        }
        // Each row retains its projected strings and feeds an escaped Markdown
        // buffer. Allow for both, temporary escaping and buffer growth.
        let streamed = report_rows
            .checked_mul(3)
            .context("report run table estimate overflow")?;
        plan.with_publication_documents(0, streamed)
    }

    pub(super) fn cohort_metadata_bytes(
        &self,
        connection: &Connection,
        scope: CohortMetadataScope<'_>,
    ) -> Result<u64> {
        const PROJECT: &str = " WHERE project_id=?1";
        let (runs, selection) = match scope {
            CohortMetadataScope::All => (PROJECT, None),
            CohortMetadataScope::Run(run) => {
                (" WHERE project_id=?1 AND run_accession=?2", Some(run))
            }
            CohortMetadataScope::Selected(runs) => (
                " WHERE project_id=?1 AND run_accession IN (SELECT value FROM json_each(?2))",
                Some(runs),
            ),
        };
        let tables = [
            ("runs", RUN_COLUMNS, 128, runs),
            (
                "run_metadata",
                "run_accession,field_name,field_value",
                128,
                runs,
            ),
            (
                "preprocess_qc",
                "run_accession,report_path,mode,gate_reason,updated_at",
                128,
                runs,
            ),
            ("inputs", "input_id,input_type", 128, PROJECT),
            (
                "metadata_overrides",
                "id,stored_path,merge_strategy",
                128,
                PROJECT,
            ),
            ("projects", PROJECT_COLUMNS, 128, PROJECT),
            (
                "cohort_heads h JOIN cohorts c ON c.cohort_id=h.cohort_id",
                "c.descriptor_json",
                128,
                " WHERE h.project_id=?1",
            ),
        ];
        let params = std::iter::once(self.project_id()).chain(selection);
        connection.catalog_rows_bytes(&tables, rusqlite::params_from_iter(params))
    }

    pub(super) fn ingest_metadata_plan(
        &self,
        run: &str,
        extra_sql: &str,
        params: impl rusqlite::Params,
        overflow: &'static str,
    ) -> Result<GenerationMetadataPlan> {
        self.check_job()?;
        let encoded = self.read(|connection| {
            let extra: i64 = connection.query_row(extra_sql, params, |row| row.get(0))?;
            let base = connection.catalog_rows_bytes(
                &[
                    (
                        "runs",
                        RUN_COLUMNS,
                        128,
                        " WHERE project_id=?1 AND run_accession=?2",
                    ),
                    ("projects", PROJECT_COLUMNS, 128, " WHERE project_id=?1"),
                ],
                [self.project_id(), run],
            )?;
            base.checked_add(extra.try_into()?).context(overflow)
        })?;
        self.check_job()?;
        GenerationMetadataPlan::from_encoded(encoded)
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

    pub fn load_inspection_config(
        &self,
        path: &Path,
        fence: &Fence<'_>,
    ) -> Result<crate::ProjectConfig> {
        let checks = self.ownership_fence(Some(fence));
        if let Some(bytes) = self
            .inspection_limits
            .and_then(|limits| limits.config_file_bytes)
        {
            crate::ProjectConfig::load_checked(path, bytes, &checks)
        } else {
            checks.poll()?;
            let config = crate::ProjectConfig::load(path)?;
            checks.poll()?;
            Ok(config)
        }
    }

    /// Read the admitted user file and pass the pre-override baseline, if bound,
    /// to the caller's scientific policy check.
    pub fn verify_config_file(
        &self,
        path: &Path,
        fence: &Fence<'_>,
        message: &str,
        verify: impl FnOnce(Option<&crate::ProjectConfig>, &crate::ProjectConfig) -> Result<bool>,
    ) -> Result<()> {
        let current = self.load_inspection_config(path, fence)?;
        if !verify(self.config_file_baseline(), &current)? {
            return Err(Condition::InputChanged.with_message(message));
        }
        Ok(())
    }

    pub(crate) fn inspection_text(&self, row: &Row<'_>, index: usize) -> rusqlite::Result<String> {
        self.inspection_str(row, index).map(str::to_owned)
    }

    pub(crate) fn inspection_str<'r>(
        &self,
        row: &'r Row<'_>,
        index: usize,
    ) -> rusqlite::Result<&'r str> {
        catalog_text(row, index, self.catalog_text_limit())
    }

    pub(crate) fn inspection_optional_str<'r>(
        &self,
        row: &'r Row<'_>,
        index: usize,
    ) -> rusqlite::Result<Option<&'r str>> {
        optional_catalog_text(row, index, self.catalog_text_limit())
    }

    fn catalog_text_limit(&self) -> u64 {
        self.inspection_limits
            .map_or(u64::MAX, |limits| limits.max_json_bytes)
    }

    /// Read under this handle's admitted byte cap while polling the fence.
    pub(super) fn read_inspection_document(
        &self,
        path: &Path,
        kind: &str,
        fence: &Fence<'_>,
    ) -> Result<Vec<u8>> {
        let limit = self.inspection_limits.map(|limits| limits.max_json_bytes);
        fence.poll()?;
        let file = File::open(path)?;
        if let Some(limit) = limit
            && file.metadata()?.len() > limit
        {
            return Err(tag(
                anyhow!("{kind} exceeds its admitted inspection byte limit"),
                Condition::ResourceRefused,
            ));
        }
        let mut input = file.take(limit.map_or(u64::MAX, |cap| cap.saturating_add(1)));
        let mut bytes = Vec::new();
        let mut buffer = [0; 64 * 1024];
        loop {
            fence.poll()?;
            let count = input.read(&mut buffer)?;
            if count == 0 {
                break;
            }
            if limit.is_some_and(|cap| bytes.len() as u64 + count as u64 > cap) {
                return Err(tag(
                    anyhow!("{kind} grew past its admitted inspection byte limit"),
                    Condition::ResourceRefused,
                ));
            }
            bytes.extend_from_slice(&buffer[..count]);
        }
        Ok(bytes)
    }
}
