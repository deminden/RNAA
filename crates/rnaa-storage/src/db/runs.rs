//! Run ingestion and normalized metadata.
use super::Database;
use super::from_json_text;
use crate::config::MetadataMergeStrategy;
use crate::db::Connection;
use crate::generations::CatalogReadBudget;
use crate::model::{
    InputRecord, InputType, LibraryLayout, MetadataOverrideRecord, ReportRun, ReportRunQc,
    RunRecord,
};
use crate::state::RunState;
use crate::util::now_rfc3339;
use anyhow::{Context, Result};
use rusqlite::{Row, params};
use std::str::FromStr;
use std::{collections::BTreeMap, path::Path};

const REPORT_RUN_COLUMNS: &str =
    "r.run_accession,r.sample_accession,r.state,q.gate_passed,q.gate_reason,q.pass_rate";
const REPORT_RUN_SOURCE: &str = "runs r LEFT JOIN preprocess_qc q
    ON q.project_id=r.project_id AND q.run_accession=r.run_accession";
const REPORT_RUN_PROJECT: &str = " WHERE r.project_id=?1";

#[derive(Clone, Copy)]
pub(crate) enum RunMetadata {
    All,
    SampleIdentity,
}

macro_rules! run_rows {
    ($suffix:literal) => {
        concat!(
            "SELECT r.project_id, r.study_accession, r.source_study_accession, r.run_accession,
                    r.sample_accession, r.experiment_accession, r.library_layout, r.instrument_platform,
                    r.instrument_model, r.remote_files_json, r.state, r.last_error, r.updated_at",
            $suffix
        )
    };
}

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
        self.write(|conn| {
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
            Ok(())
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

    pub fn upsert_runs(&self, runs: &[RunRecord]) -> Result<()> {
        self.write(|conn| {
            for run in runs {
                Self::upsert_run_tx(conn, run)?;
            }
            Ok(())
        })
    }

    pub fn upsert_run(&self, run: &RunRecord) -> Result<()> {
        self.write(|conn| Self::upsert_run_tx(conn, run))
    }

    pub fn get_run(&self, run_accession: &str) -> Result<Option<RunRecord>> {
        self.read_run(run_accession, true)
    }

    /// Load the catalog row used by ingest commands without sample annotations.
    pub fn get_run_for_ingest(&self, run_accession: &str) -> Result<Option<RunRecord>> {
        self.read_run(run_accession, false)
    }

    pub fn run_state(&self, run_accession: &str) -> Result<Option<RunState>> {
        self.read_optional(
            "SELECT state FROM runs WHERE run_accession=?1",
            [run_accession],
            |row| {
                self.inspection_budget().charge(row)?;
                row.get_ref(0)?.as_str()?.parse()
            },
        )
    }

    fn read_run(&self, run_accession: &str, include_metadata: bool) -> Result<Option<RunRecord>> {
        self.read(|conn| {
            conn.query_optional_cached(
                run_rows!(" FROM runs r WHERE r.run_accession = ?1"),
                [run_accession],
                |row| {
                    let mut budget = self.inspection_budget();
                    let mut run = parse_run(row, &mut budget)?;
                    if include_metadata {
                        // The open run cursor keeps both reads on one SQLite snapshot.
                        let mut metadata = conn.prepare_cached(
                            "SELECT field_name, field_value FROM run_metadata WHERE run_accession = ?1",
                        )?;
                        let mut entries = metadata.query([run_accession])?;
                        while let Some(entry) = entries.next()? {
                            budget.charge(entry)?;
                            run.metadata.insert(entry.get(0)?, entry.get(1)?);
                        }
                    }
                    Ok(run)
                },
            )
        })
    }

    pub(crate) fn selected_runs<'a>(
        &self,
        accessions: impl Iterator<Item = &'a str>,
    ) -> Result<Vec<RunRecord>> {
        self.read_selected_runs(accessions, RunMetadata::All)
    }

    pub(crate) fn read_selected_runs<'a>(
        &self,
        accessions: impl Iterator<Item = &'a str>,
        metadata: RunMetadata,
    ) -> Result<Vec<RunRecord>> {
        let accessions = serde_json::to_string(&accessions.collect::<Vec<_>>())?;
        self.read_run_list(Some(&accessions), metadata)
    }

    pub fn list_runs(&self) -> Result<Vec<RunRecord>> {
        self.read_run_list(None, RunMetadata::All)
    }

    /// Read current status and available QC in one bounded catalog snapshot.
    pub fn report_runs(&self) -> Result<Vec<ReportRun>> {
        let sql = format!(
            "SELECT {REPORT_RUN_COLUMNS} FROM {REPORT_RUN_SOURCE}{REPORT_RUN_PROJECT}
             ORDER BY r.run_accession"
        );
        self.read_cached_rows(&sql, [self.project_id()], |row| {
            let qc = if let Some(passed) = row.get::<_, Option<i64>>(3)? {
                Some(ReportRunQc {
                    gate_passed: passed != 0,
                    gate_reason: self.inspection_optional_str(row, 4)?.map(str::to_owned),
                    pass_rate: row.get(5)?,
                })
            } else {
                None
            };
            Ok(ReportRun {
                run_accession: self.inspection_text(row, 0)?,
                sample_accession: self.inspection_optional_str(row, 1)?.map(str::to_owned),
                state: self.inspection_str(row, 2)?.parse()?,
                qc,
            })
        })
    }

    pub(crate) fn report_run_bytes(&self, connection: &Connection) -> Result<u64> {
        connection.catalog_rows_bytes(
            &[(
                REPORT_RUN_SOURCE,
                REPORT_RUN_COLUMNS,
                128,
                REPORT_RUN_PROJECT,
            )],
            [self.project_id()],
        )
    }

    pub(crate) fn read_run_list(
        &self,
        accessions: Option<&str>,
        fields: RunMetadata,
    ) -> Result<Vec<RunRecord>> {
        self.read(|conn| {
            let mut query = conn.prepare_cached(if accessions.is_some() {
                run_rows!(
                    ", requested.value
                 FROM json_each(?1) AS requested
                 LEFT JOIN runs r ON r.run_accession = requested.value
                 ORDER BY requested.key"
                )
            } else {
                run_rows!(" FROM runs r ORDER BY r.run_accession")
            })?;
            let mut rows = query.query(rusqlite::params_from_iter(accessions))?;
            let mut next = rows.next()?;
            if next.is_none() {
                return Ok(Vec::new());
            }
            // Keep this cursor open while loading metadata under the same snapshot.
            let mut budget = self.inspection_budget();
            let mut metadata =
                load_run_metadata(conn, &mut budget, accessions, self.project_id(), fields)?;
            let mut runs = Vec::new();
            while let Some(row) = next {
                if matches!(row.get_ref(3)?, rusqlite::types::ValueRef::Null) {
                    let id: String = row.get(13)?;
                    anyhow::bail!("active cohort member {id} is missing");
                }
                let mut run = parse_run(row, &mut budget)?;
                if let Some(fields) = metadata.remove(&run.run_accession) {
                    run.metadata = fields;
                }
                runs.push(run);
                next = rows.next()?;
            }
            Ok(runs)
        })
    }

    pub fn list_metadata_columns(&self) -> Result<Vec<String>> {
        self.read(|conn| {
            let mut stmt = conn.prepare(
                "SELECT DISTINCT field_name
                 FROM run_metadata
                 WHERE project_id = ?1
                 ORDER BY field_name",
            )?;
            stmt.query_and_then([self.project_id()], |row| Ok(row.get(0)?))?
                .collect()
        })
    }

    pub fn set_run_state(
        &self,
        run_accession: &str,
        state: RunState,
        last_error: Option<&str>,
    ) -> Result<()> {
        self.write(|conn| {
            conn.execute(
                "UPDATE runs SET state = ?1, last_error = ?2, updated_at = ?3 WHERE run_accession = ?4",
                params![state.as_str(), last_error, now_rfc3339(), run_accession],
            )
            .with_context(|| format!("failed to update state for {run_accession}"))?;
            Ok(())
        })
    }

    fn upsert_run_tx(conn: &Connection, run: &RunRecord) -> Result<()> {
        let mut upsert = conn.prepare_cached(
            "INSERT INTO runs (project_id, study_accession, source_study_accession, run_accession,
                sample_accession, experiment_accession, library_layout, instrument_platform,
                instrument_model, remote_files_json,
                state, last_error, updated_at)
             VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9, ?10, ?11, ?12, ?13)
             ON CONFLICT(run_accession) DO UPDATE SET
               study_accession = excluded.study_accession,
               source_study_accession = excluded.source_study_accession,
               sample_accession = excluded.sample_accession,
               experiment_accession = excluded.experiment_accession,
               library_layout = excluded.library_layout,
               instrument_platform = excluded.instrument_platform,
               instrument_model = excluded.instrument_model,
               remote_files_json = excluded.remote_files_json,
               state = runs.state,
               last_error = runs.last_error,
               updated_at = excluded.updated_at",
        )?;
        upsert
            .execute(params![
                run.project_id,
                run.study_accession,
                run.source_study_accession,
                run.run_accession,
                run.sample_accession,
                run.experiment_accession,
                run.library_layout.as_str(),
                run.instrument_platform,
                run.instrument_model,
                serde_json::to_string(&run.remote_files)?,
                run.state.as_str(),
                run.last_error,
                run.updated_at,
            ])
            .with_context(|| format!("failed to upsert run {}", run.run_accession))?;
        Self::replace_run_metadata_tx(conn, &run.project_id, &run.run_accession, &run.metadata)?;
        Ok(())
    }

    fn replace_run_metadata_tx(
        conn: &Connection,
        project_id: &str,
        run_accession: &str,
        metadata: &std::collections::BTreeMap<String, String>,
    ) -> Result<()> {
        conn.prepare_cached(
            "DELETE FROM run_metadata WHERE project_id = ?1 AND run_accession = ?2",
        )?
        .execute(params![project_id, run_accession])
        .with_context(|| format!("failed to clear normalized metadata for {run_accession}"))?;
        if metadata.is_empty() {
            return Ok(());
        }
        let mut stmt = conn.prepare_cached(
            "INSERT INTO run_metadata (project_id, run_accession, field_name, field_value, updated_at)
             VALUES (?1, ?2, ?3, ?4, ?5)",
        )?;
        let updated_at = now_rfc3339();
        for (field_name, field_value) in metadata {
            stmt.execute(params![
                project_id,
                run_accession,
                field_name,
                field_value,
                updated_at,
            ])
            .with_context(|| {
                format!("failed to write normalized metadata {field_name} for {run_accession}")
            })?;
        }
        Ok(())
    }
}

fn load_run_metadata(
    conn: &Connection,
    budget: &mut CatalogReadBudget,
    accessions: Option<&str>,
    project_id: &str,
    fields: RunMetadata,
) -> Result<BTreeMap<String, BTreeMap<String, String>>> {
    let mut stmt = conn.prepare_cached(match (accessions.is_some(), fields) {
        (true, RunMetadata::All) => {
            "SELECT m.run_accession,m.field_name,m.field_value
            FROM json_each(?1) AS requested JOIN run_metadata m ON m.run_accession=requested.value"
        }
        // Drive one keyed lookup per selected run, keeping the JSON scan
        // outside the metadata lookup even for many declared identities.
        (true, RunMetadata::SampleIdentity) => {
            "SELECT m.run_accession,m.field_name,m.field_value
            FROM json_each(?1) AS requested CROSS JOIN run_metadata m
            ON m.project_id=?2 AND m.run_accession=requested.value AND m.field_name='biological_sample_id'"
        }
        (false, RunMetadata::All) => {
            "SELECT run_accession,field_name,field_value FROM run_metadata"
        }
        (false, RunMetadata::SampleIdentity) => {
            "SELECT run_accession,field_name,field_value
            FROM run_metadata WHERE project_id=?1 AND field_name='biological_sample_id'"
        }
    })?;
    let project = matches!(fields, RunMetadata::SampleIdentity).then_some(project_id);
    let mut rows = stmt.query(rusqlite::params_from_iter(
        accessions.into_iter().chain(project),
    ))?;
    let mut metadata: BTreeMap<String, BTreeMap<String, String>> = BTreeMap::new();
    while let Some(row) = rows.next()? {
        budget.charge(row)?;
        metadata
            .entry(row.get(0)?)
            .or_default()
            .insert(row.get(1)?, row.get(2)?);
    }
    Ok(metadata)
}

fn parse_run(row: &Row<'_>, budget: &mut CatalogReadBudget) -> Result<RunRecord> {
    budget.charge(row)?;
    Ok(RunRecord {
        project_id: row.get(0)?,
        study_accession: row.get(1)?,
        source_study_accession: row.get(2)?,
        run_accession: row.get(3)?,
        sample_accession: row.get(4)?,
        experiment_accession: row.get(5)?,
        library_layout: LibraryLayout::from_str(row.get_ref(6)?.as_str()?)?,
        instrument_platform: row.get(7)?,
        instrument_model: row.get(8)?,
        remote_files: from_json_text(row.get_ref(9)?.as_str()?)?,
        metadata: BTreeMap::new(),
        state: RunState::from_str(row.get_ref(10)?.as_str()?)?,
        last_error: row.get(11)?,
        updated_at: row.get(12)?,
    })
}
