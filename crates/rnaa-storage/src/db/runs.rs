//! Run ingestion and normalized metadata.
use super::Database;
use super::from_json_text;
use crate::config::MetadataMergeStrategy;
use crate::db::Connection;
use crate::generations::{CatalogReadBudget, OutputGroup};
use crate::model::{
    ArtifactKind, InputRecord, InputType, LibraryLayout, MetadataOverrideRecord, ReportRun,
    ReportRunQc, RunRecord,
};
use crate::state::RunState;
use crate::util::now_rfc3339;
use crate::{Fence, ManifestArtifact, ProjectConfig};
use anyhow::{Context, Result};
use rusqlite::{Row, params};
use std::str::FromStr;
use std::{
    collections::BTreeMap,
    path::{Path, PathBuf},
};

const REPORT_RUN_COLUMNS: &str =
    "r.run_accession,r.sample_accession,r.state,q.gate_passed,q.gate_reason,q.pass_rate,
     q.total_reads_before,q.low_quality_reads,q.low_complexity_reads,q.too_many_n_reads,q.too_short_reads";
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

    fn remove_selector(&self, statement: &str, values: impl rusqlite::Params) -> Result<bool> {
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

    pub fn upsert_runs(&self, runs: &[RunRecord]) -> Result<()> {
        self.write(|conn| {
            let mut metadata_sql = BTreeMap::new();
            runs.iter().try_for_each(|run| {
                Self::upsert_run_tx(conn, run, &mut metadata_sql)
                    .with_context(|| format!("failed to upsert run {}", run.run_accession))
            })
        })
    }

    pub fn upsert_run(&self, run: &RunRecord) -> Result<()> {
        self.upsert_runs(std::slice::from_ref(run))
    }

    /// Use another layout for a run than the declared one. `files` record why.
    pub fn change_layout(
        &self,
        run: &RunRecord,
        layout: crate::LibraryLayout,
        files: &[crate::RemoteFile],
    ) -> Result<()> {
        self.write(|conn| {
            let now = now_rfc3339();
            let changed = conn.execute(
                "UPDATE runs SET library_layout=?1, updated_at=?2
                 WHERE project_id=?3 AND run_accession=?4 AND library_layout=?5",
                params![
                    layout.as_str(),
                    now,
                    self.project_id(),
                    run.run_accession,
                    run.library_layout.as_str()
                ],
            )?;
            if changed != 1 {
                return Err(
                    crate::error::Condition::InputChanged.with_message(format_args!(
                        "the layout of {} changed during the attempt",
                        run.run_accession
                    )),
                );
            }
            conn.execute(
                "INSERT OR IGNORE INTO run_metadata
                     (project_id,run_accession,updated_at,field_name,field_value)
                 VALUES (?1,?2,?3,?4,?5)",
                params![
                    self.project_id(),
                    run.run_accession,
                    now,
                    RunRecord::DECLARED_LAYOUT,
                    run.library_layout.as_str()
                ],
            )?;
            Ok(())
        })?;
        self.set_remote_files(&run.run_accession, files)
    }

    /// Replace the source files of a resolved run.
    pub fn set_remote_files(&self, run: &str, files: &[crate::RemoteFile]) -> Result<()> {
        self.write(|conn| {
            let changed = conn.execute(
                "UPDATE runs SET remote_files_json=?1, updated_at=?2
                 WHERE project_id=?3 AND run_accession=?4",
                params![
                    serde_json::to_string(files)?,
                    now_rfc3339(),
                    self.project_id(),
                    run
                ],
            )?;
            anyhow::ensure!(changed == 1, "run {run} is not in the project");
            Ok(())
        })
    }

    /// Load a run's identity, source files, and progress for ingest.
    /// Sample annotations are read through cohort and listing queries.
    pub fn get_run_for_ingest(&self, run_accession: &str) -> Result<Option<RunRecord>> {
        self.read_optional(
            run_rows!(" FROM runs r WHERE r.run_accession = ?1"),
            [run_accession],
            |row| parse_run(row, &mut self.inspection_budget()),
        )
    }

    /// One metadata field of a run, without loading the others.
    pub fn run_metadata_value(&self, run_accession: &str, field: &str) -> Result<Option<String>> {
        self.read_optional(
            "SELECT field_value FROM run_metadata
             WHERE project_id=?1 AND run_accession=?2 AND field_name=?3",
            params![self.project_id(), run_accession, field],
            |row| Ok(row.get(0)?),
        )
    }

    /// Observe the run and its effective ingest settings in one catalog snapshot.
    pub fn ingest_run_and_config(
        &self,
        run_accession: &str,
    ) -> Result<Option<(RunRecord, ProjectConfig, PathBuf)>> {
        self.read_optional(
            run_rows!(
                ", p.config_json, p.root_dir
                FROM runs r JOIN projects p USING(project_id)
                WHERE r.project_id=?1 AND r.run_accession=?2"
            ),
            params![self.project_id(), run_accession],
            |row| {
                let run = parse_run(row, &mut self.inspection_budget())?;
                let config = serde_json::from_str(self.inspection_str(row, 13)?)?;
                let root = PathBuf::from(self.inspection_str(row, 14)?);
                Ok((run, config, root))
            },
        )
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

    /// Read status, QC and verified quantification registrations in one snapshot.
    pub fn report_runs(&self, fence: &Fence<'_>) -> Result<Vec<ReportRun>> {
        let sql = format!(
            "SELECT {REPORT_RUN_COLUMNS}, h.generation_id,g.inventory_json,g.artifacts_json
             FROM {REPORT_RUN_SOURCE}
             LEFT JOIN generation_heads h ON h.project_id=r.project_id
                 AND h.subject=r.run_accession AND h.output_group='quant'
             LEFT JOIN artifact_generations g ON g.generation_id=h.generation_id
                 AND g.state='COMMITTED' AND g.project_id=h.project_id
                 AND g.output_group=h.output_group AND g.subject=h.subject
             {REPORT_RUN_PROJECT}
             ORDER BY r.run_accession"
        );
        self.read_cached_rows(&sql, [self.project_id()], |row| {
            fence.poll()?;
            let run_accession = self.inspection_text(row, 0)?;
            let quantification = self
                .inspection_optional_str(row, 11)?
                .map(|id| {
                    let seal = self.validate_seal(
                        id,
                        OutputGroup::Quant,
                        &run_accession,
                        self.inspection_optional_str(row, 12)?,
                    )?;
                    let info = self
                        .decode_registered_outputs(&seal, self.inspection_str(row, 13)?, fence)?
                        .into_iter()
                        .find(|record| record.kind == ArtifactKind::QuantRunInfo)
                        .map(ManifestArtifact::from);
                    Ok::<_, anyhow::Error>((seal.head.generation_id, info))
                })
                .transpose()?;
            let qc = if let Some(passed) = row.get::<_, Option<i64>>(3)? {
                Some(ReportRunQc {
                    gate_passed: passed != 0,
                    gate_reason: self.inspection_optional_str(row, 4)?.map(str::to_owned),
                    pass_rate: row.get(5)?,
                    reads: row.get::<_, i64>(6)? as u64,
                    low_quality: row.get::<_, i64>(7)? as u64,
                    low_complexity: row.get::<_, i64>(8)? as u64,
                    too_many_n: row.get::<_, i64>(9)? as u64,
                    too_short: row.get::<_, i64>(10)? as u64,
                })
            } else {
                None
            };
            Ok(ReportRun {
                run_accession,
                sample_accession: self.inspection_optional_str(row, 1)?.map(str::to_owned),
                state: self.inspection_str(row, 2)?.parse()?,
                qc,
                quantification,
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
        let projected = matches!(fields, RunMetadata::SampleIdentity);
        let (columns, source, order) = if accessions.is_some() {
            (
                run_rows!(", requested.value, requested.key"),
                "json_each(?1) AS requested LEFT JOIN runs r ON r.run_accession=requested.value",
                "",
            )
        } else {
            (
                run_rows!(", NULL, 0"),
                "runs r",
                " ORDER BY r.run_accession",
            )
        };
        let (identity, join) = if projected {
            (
                "m.field_value",
                " LEFT JOIN run_metadata m ON m.project_id=? AND m.run_accession=r.run_accession
                    AND m.field_name='biological_sample_id'",
            )
        } else {
            ("NULL", "")
        };
        self.read(|conn| {
            let mut query =
                conn.prepare_cached(&format!("{columns}, {identity} FROM {source}{join}{order}"))?;
            let project = projected.then_some(self.project_id());
            let mut rows = query.query(rusqlite::params_from_iter(
                accessions.into_iter().chain(project),
            ))?;
            let mut next = rows.next()?;
            if next.is_none() {
                return Ok(Vec::new());
            }
            // Keep this cursor open while loading metadata under the same snapshot.
            let mut budget = self.inspection_budget();
            let mut metadata = if projected {
                BTreeMap::new()
            } else {
                load_run_metadata(conn, &mut budget, accessions)?
            };
            let mut runs = Vec::new();
            while let Some(row) = next {
                if matches!(row.get_ref(3)?, rusqlite::types::ValueRef::Null) {
                    let id: String = row.get(13)?;
                    anyhow::bail!("active cohort member {id} is missing");
                }
                let mut run = parse_run(row, &mut budget)?;
                if let Some(identity) = self.inspection_optional_str(row, 15)? {
                    run.metadata
                        .insert("biological_sample_id".into(), identity.into());
                } else if let Some(fields) = metadata.remove(&run.run_accession) {
                    run.metadata = fields;
                }
                runs.push((row.get::<_, i64>(14)?, run));
                next = rows.next()?;
            }
            // Preserve cohort order without a SQLite sorter copying metadata
            // and source JSON before the row budget is checked.
            if accessions.is_some() {
                runs.sort_unstable_by_key(|(ordinal, _)| *ordinal);
            }
            Ok(runs.into_iter().map(|(_, run)| run).collect())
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

    fn upsert_run_tx(
        conn: &Connection,
        run: &RunRecord,
        metadata_sql: &mut BTreeMap<usize, String>,
    ) -> Result<()> {
        conn.execute_cached(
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
            params![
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
            ],
        )?;
        conn.execute_cached(
            "DELETE FROM run_metadata WHERE project_id = ?1 AND run_accession = ?2",
            params![run.project_id, run.run_accession],
        )?;
        if run.metadata.is_empty() {
            return Ok(());
        }
        let updated_at = now_rfc3339();
        let mut fields = run.metadata.iter();
        while fields.len() != 0 {
            // Stay below SQLite's parameter limit and bind the original text directly.
            let count = fields.len().min(128);
            let sql = metadata_sql.entry(count).or_insert_with(|| {
                let values = ", (?1,?2,?3,?,?)".repeat(count);
                format!(
                    "INSERT INTO run_metadata (project_id,run_accession,updated_at,field_name,field_value)
                     VALUES {}",
                    &values[2..]
                )
            });
            let values = [run.project_id.as_str(), &run.run_accession, &updated_at]
                .into_iter()
                .chain(
                    fields
                        .by_ref()
                        .take(count)
                        .flat_map(|(name, value)| [name.as_str(), value.as_str()]),
                );
            conn.execute_cached(sql, rusqlite::params_from_iter(values))?;
        }
        Ok(())
    }
}

fn load_run_metadata(
    conn: &Connection,
    budget: &mut CatalogReadBudget,
    accessions: Option<&str>,
) -> Result<BTreeMap<String, BTreeMap<String, String>>> {
    let mut stmt = conn.prepare_cached(if accessions.is_some() {
        "SELECT m.run_accession,m.field_name,m.field_value
            FROM json_each(?1) AS requested JOIN run_metadata m ON m.run_accession=requested.value"
    } else {
        "SELECT run_accession,field_name,field_value FROM run_metadata"
    })?;
    let mut rows = stmt.query(rusqlite::params_from_iter(accessions))?;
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
