//! Database lifecycle, transactions and project-wide records; domain queries are delegated.
mod analysis;
pub use analysis::AnalysisInvalidation;
mod artifacts;
#[cfg(test)]
mod initialization_tests;
mod pool;
pub(crate) use pool::PooledConnection;
pub use pool::{close_idle as close_idle_connections, enable as enable_connection_reuse};
mod qc;
mod readonly;
#[cfg(test)]
mod run_progress_tests;
mod runs;
pub mod snapshots;
pub(crate) use runs::RunMetadata;
#[cfg(test)]
mod tests;
use crate::config::ProjectConfig;
use crate::model::{EventRecord, ProjectRecord};
use crate::util::now_rfc3339;
use anyhow::{Context, Result, anyhow, bail};
mod connection;
pub(crate) use connection::Connection;
use rusqlite::{OpenFlags, Row, params};
use serde::de::DeserializeOwned;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::time::Duration;

pub struct StatusCounts {
    pub runs: i64,
    pub inputs: i64,
    pub overrides: i64,
    pub preprocess_qc: i64,
}

const APPLICATION_ID: i64 = 0x524e4150; // RNAP, the project catalog
const SCHEMA_VERSION: i64 = 2;

#[derive(Debug, Clone)]
pub struct Database {
    path: PathBuf,
    project_id: String,
    pub(crate) read_only: bool,
    pub(crate) inspection_owner: Option<Arc<Database>>,
    pub(crate) job: Option<crate::jobs::JobIdentity>,
    pub(crate) job_checks: Option<Arc<Mutex<crate::jobs::JobCheckSession>>>,
    transaction: Option<AtomicSession>,
    pub(crate) generation_maintenance: bool,
    pub(crate) inspection_limits: Option<crate::generations::GenerationInspectionLimits>,
    config_file_baseline: Option<Arc<ProjectConfig>>,
    pub(crate) follows_cohort: bool,
}

type AtomicSession = Arc<Mutex<Option<PooledConnection>>>;

struct AtomicScope(AtomicSession);
impl Drop for AtomicScope {
    fn drop(&mut self) {
        let mut session = self
            .0
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        if let Some(connection) = session.take() {
            let _ = connection.execute_batch("ROLLBACK");
        }
    }
}

impl Database {
    pub fn create(root: &Path, config: &ProjectConfig) -> Result<Self> {
        let db_path = crate::catalog_home::catalog_path(root);
        let _maintenance_guard = crate::generations::pins::read_lock(&db_path)?;
        let conn = Self::connect_path(&db_path)?;
        let project = ProjectRecord {
            project_id: uuid::Uuid::new_v4().to_string(),
            root_dir: root.display().to_string(),
            created_at: now_rfc3339(),
            config_json: serde_json::to_string_pretty(config)?,
        };

        Self::initialize(&conn, &project)?;

        Ok(Self::catalog_handle(db_path, project.project_id, false))
    }

    pub fn open(root: &Path) -> Result<Self> {
        let db_path = crate::catalog_home::catalog_path(root);
        if !db_path.exists() {
            bail!(
                "no RNAA project at {}; create one with `rnaa --root <directory> init`, or pass the right --root",
                root.display()
            );
        }
        let _maintenance_guard = crate::generations::pins::read_lock(&db_path)?;
        let observed = Connection::open_with_flags(&db_path, OpenFlags::SQLITE_OPEN_READ_ONLY)?;
        observed.busy_timeout(Duration::from_secs(30))?;
        Self::require_current_schema(&observed)?;
        let project_id: String = observed
            .query_row("SELECT project_id FROM projects LIMIT 1", [], |row| {
                row.get(0)
            })
            .context("failed to load project_id from database")?;
        Ok(Self::catalog_handle(db_path, project_id, false))
    }

    fn catalog_handle(path: PathBuf, project_id: String, read_only: bool) -> Self {
        Self {
            path,
            project_id,
            job: None,
            job_checks: None,
            transaction: None,
            generation_maintenance: false,
            inspection_limits: None,
            read_only,
            inspection_owner: None,
            config_file_baseline: None,
            follows_cohort: false,
        }
    }

    /// Reference work has an independent resource and heartbeat. Never detach an
    /// atomic publication context or bypass a cancelled parent's ownership.
    pub(crate) fn for_reference_job(&self) -> Result<Self> {
        if self.transaction.is_some() {
            anyhow::bail!("cannot start reference work inside a publication transaction");
        }
        self.check_job()?;
        let mut independent = self.clone();
        independent.job = None;
        independent.job_checks = None;
        Ok(independent)
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    pub fn canonical_project_root(&self) -> Result<PathBuf> {
        Ok(self.root()?.canonicalize()?)
    }

    /// The directory of the project, which may not have the catalog in it.
    pub fn root(&self) -> Result<PathBuf> {
        match crate::catalog_home::root_of(&self.path) {
            Some(root) => Ok(root),
            None => Ok(self.path.parent().context("project has no root")?.into()),
        }
    }

    /// The name of this project for others, who find its catalog there.
    pub(crate) fn recorded_path(&self) -> Result<PathBuf> {
        match crate::catalog_home::root_of(&self.path) {
            Some(root) => Ok(root.join(crate::catalog_home::CATALOG)),
            None => Ok(self.path.canonicalize()?),
        }
    }

    /// Work on the runs that were resolved last, also while inputs are being added
    /// for the next resolution. Counts of a run do not depend on the others.
    pub fn following_cohort(&self) -> Self {
        Self {
            follows_cohort: true,
            ..self.clone()
        }
    }

    pub fn is_following_cohort(&self) -> bool {
        self.follows_cohort
    }

    /// Bind the user configuration read at command entry, before applying
    /// invocation overrides. Job and transaction handles inherit the baseline.
    pub fn with_config_file_baseline(mut self, config: &ProjectConfig) -> Self {
        self.config_file_baseline = Some(Arc::new(config.clone()));
        self
    }

    pub fn config_file_baseline(&self) -> Option<&ProjectConfig> {
        self.config_file_baseline.as_deref()
    }

    pub fn project_id(&self) -> &str {
        &self.project_id
    }

    pub fn status_counts(&self) -> Result<StatusCounts> {
        self.read_row(
            "SELECT (SELECT count(*) FROM runs), (SELECT count(*) FROM inputs),
                    (SELECT count(*) FROM metadata_overrides),
                    (SELECT count(*) FROM preprocess_qc WHERE project_id=?1)",
            [self.project_id()],
            |row| {
                Ok(StatusCounts {
                    runs: row.get(0)?,
                    inputs: row.get(1)?,
                    overrides: row.get(2)?,
                    preprocess_qc: row.get(3)?,
                })
            },
        )
    }
    pub(crate) fn require_current_schema(conn: &Connection) -> Result<()> {
        let identity: (i64, i64) = conn.query_row(
            "SELECT application_id, user_version FROM pragma_application_id(), pragma_user_version()",
            [],
            |row| Ok((row.get(0)?, row.get(1)?)),
        )?;
        if identity != (APPLICATION_ID, SCHEMA_VERSION) {
            return Err(crate::error::Condition::InvalidInput.with_message(
                "unsupported RNAA project schema; use the producing version to export results",
            ));
        }
        Ok(())
    }

    pub fn project(&self) -> Result<ProjectRecord> {
        self.read(|conn| {
            let mut budget = self.inspection_budget();
            conn.query_row(
                "SELECT project_id, root_dir, created_at, config_json FROM projects LIMIT 1",
                [],
                |row| {
                    budget.charge(row)?;
                    Ok(ProjectRecord {
                        project_id: row.get(0)?,
                        root_dir: row.get(1)?,
                        created_at: row.get(2)?,
                        config_json: self.inspection_text(row, 3)?,
                    })
                },
            )
            .context("failed to load project record")
        })
    }

    pub fn catalog_config(&self) -> Result<ProjectConfig> {
        self.catalog_config_with_root().map(|(config, _)| config)
    }

    /// Read the effective settings and the recorded root from one catalog row.
    pub fn catalog_config_with_root(&self) -> Result<(ProjectConfig, PathBuf)> {
        self.read_optional(
            "SELECT config_json, root_dir FROM projects LIMIT 1",
            [],
            |row| {
                self.inspection_budget().charge(row)?;
                Ok((
                    serde_json::from_str(self.inspection_str(row, 0)?)?,
                    PathBuf::from(self.inspection_str(row, 1)?),
                ))
            },
        )?
        .context("failed to load project record")
    }

    pub fn set_project_config(&self, config: &ProjectConfig) -> Result<()> {
        self.write(|conn| {
            let config_json = serde_json::to_string_pretty(config)?;
            conn.execute(
                "UPDATE projects SET config_json = ?1 WHERE project_id = ?2",
                params![config_json, self.project_id],
            )
            .context("failed to update project config")?;
            Ok(())
        })
    }

    pub fn append_event(
        &self,
        stage: &str,
        run_accession: Option<&str>,
        message: &str,
        context: serde_json::Value,
    ) -> Result<()> {
        self.write(|conn| {
            conn.execute(
                "INSERT INTO events (project_id, ts, run_accession, stage, message, context_json) VALUES (?1, ?2, ?3, ?4, ?5, ?6)",
                params![
                    self.project_id,
                    now_rfc3339(),
                    run_accession,
                    stage,
                    message,
                    serde_json::to_string(&context)?
                ],
            )
            .with_context(|| format!("failed to append event for stage {stage}"))?;
            Ok(())
        })
    }

    pub fn list_events(&self, limit: usize) -> Result<Vec<EventRecord>> {
        self.read(|conn| {
            conn.query_collect(
                "SELECT id, project_id, ts, run_accession, stage, message, context_json
                 FROM events
                 ORDER BY id DESC
                 LIMIT ?1",
                params![limit as i64],
                |row| Ok(parse_event(row)?),
            )
        })
    }

    /// The context of the latest event of a run with this message.
    pub fn last_event_context(
        &self,
        run: &str,
        stage: &str,
        message: &str,
    ) -> Result<Option<serde_json::Value>> {
        let context: Option<String> = self.read_optional(
            "SELECT context_json FROM events
             WHERE run_accession = ?1 AND stage = ?2 AND message = ?3
             ORDER BY id DESC LIMIT 1",
            params![run, stage, message],
            |row| Ok(row.get(0)?),
        )?;
        Ok(context
            .map(|context| serde_json::from_str(&context))
            .transpose()?)
    }

    /// The accessions that gave no run when the project was last resolved.
    pub fn unresolved_inputs(&self) -> Result<Vec<crate::model::UnresolvedInput>> {
        let context: Option<String> = self.read_optional(
            "SELECT context_json FROM events
             WHERE run_accession IS NULL AND stage = 'resolve' AND message = ?1
             ORDER BY id DESC LIMIT 1",
            [crate::model::ResolvedProject::EVENT],
            |row| Ok(row.get(0)?),
        )?;
        let Some(context) = context else {
            return Ok(Vec::new());
        };
        let mut context: serde_json::Value = serde_json::from_str(&context)?;
        match context.get_mut("unresolved") {
            Some(list) => Ok(serde_json::from_value(list.take())?),
            None => Ok(Vec::new()),
        }
    }

    /// The context of the latest event with this message for each run that has one.
    pub fn last_event_contexts(
        &self,
        stage: &str,
        message: &str,
    ) -> Result<std::collections::BTreeMap<String, serde_json::Value>> {
        let rows: Vec<(String, serde_json::Value)> = self.read(|conn| {
            conn.query_collect(
                "SELECT run_accession, context_json FROM events
                 WHERE stage = ?1 AND message = ?2 AND run_accession IS NOT NULL
                 ORDER BY id",
                params![stage, message],
                |row| {
                    let context: String = row.get(1)?;
                    Ok((row.get(0)?, serde_json::from_str(&context)?))
                },
            )
        })?;
        Ok(rows.into_iter().collect())
    }

    /// What a run's recorded failure needs, from the event that recorded it.
    pub fn run_failure(&self, run: &str, error: &str) -> Result<crate::error::Failure> {
        use crate::error::{Condition, Failure};
        let context: Option<String> = self.read(|conn| {
            use rusqlite::OptionalExtension as _;
            Ok(conn
                .query_row(
                    "SELECT context_json FROM events
                     WHERE run_accession = ?1 AND json_extract(context_json, '$.error') = ?2
                     ORDER BY id DESC LIMIT 1",
                    params![run, error],
                    |row| row.get(0),
                )
                .optional()?)
        })?;
        #[derive(Default, serde::Deserialize)]
        struct Event {
            failure: Option<Failure>,
            error_condition: Option<Condition>,
        }
        let event = context
            .and_then(|context| serde_json::from_str::<Event>(&context).ok())
            .unwrap_or_default();
        Ok(event
            .failure
            .unwrap_or_else(|| Failure::from_condition(event.error_condition)))
    }

    pub fn last_errors(&self, limit: usize) -> Result<Vec<(String, String, String)>> {
        self.read(|conn| {
            conn.query_collect(
                "SELECT run_accession, state, last_error FROM runs WHERE last_error IS NOT NULL ORDER BY updated_at DESC LIMIT ?1",
                params![limit as i64],
                |row| Ok((row.get(0)?, row.get(1)?, row.get(2)?)),
            )
        })
    }

    pub(crate) fn connect(&self) -> Result<Connection> {
        if self.read_only {
            self.connect_read_only()
        } else {
            Self::connect_path(&self.path)
        }
    }

    pub(crate) fn has_atomic_session(&self) -> bool {
        self.transaction.is_some()
    }

    pub(crate) fn read_row<T>(
        &self,
        sql: &str,
        params: impl rusqlite::Params,
        decode: impl FnOnce(&rusqlite::Row<'_>) -> rusqlite::Result<T>,
    ) -> Result<T> {
        self.read(|connection| Ok(connection.query_row(sql, params, decode)?))
    }

    pub(crate) fn read_optional<T>(
        &self,
        sql: &str,
        params: impl rusqlite::Params,
        decode: impl FnOnce(&Row<'_>) -> Result<T>,
    ) -> Result<Option<T>> {
        self.read(|connection| connection.query_optional_cached(sql, params, decode))
    }

    pub(crate) fn read<T>(&self, operation: impl FnOnce(&Connection) -> Result<T>) -> Result<T> {
        if let Some(transaction) = &self.transaction {
            let session = transaction
                .lock()
                .map_err(|_| anyhow!("atomic database session poisoned"))?;
            return operation(
                session
                    .as_deref()
                    .context("atomic database session is closed")?,
            );
        }
        if self.read_only {
            let connection = self.read_only_connection()?;
            return operation(&connection);
        }
        let connection = pool::PooledConnection::take(&self.path)?;
        operation(&connection)
    }

    /// Group existing database operations in one transaction. Context handles
    /// retained after this callback are closed, and panics roll the transaction back.
    /// Compose a catalog operation with an existing publication transaction.
    pub(crate) fn atomic_or_current<T>(
        &self,
        operation: impl FnOnce(&Self) -> Result<T>,
    ) -> Result<T> {
        if self.transaction.is_some() {
            operation(self)
        } else {
            self.atomic(operation)
        }
    }

    pub fn atomic<T>(&self, operation: impl FnOnce(&Self) -> Result<T>) -> Result<T> {
        self.ensure_writable()?;
        if self.transaction.is_some() {
            bail!("cannot nest an atomic database session");
        }
        let _generation_guard = self.pin_generation_store(&crate::Fence::never())?;
        self.clone()
            .transaction_on(PooledConnection::take(&self.path)?, operation)
    }

    fn transaction_on<T>(
        mut self,
        connection: PooledConnection,
        operation: impl FnOnce(&Self) -> Result<T>,
    ) -> Result<T> {
        connection.execute_batch(if self.read_only {
            "BEGIN DEFERRED"
        } else {
            "BEGIN IMMEDIATE"
        })?;
        let shared = Arc::new(Mutex::new(Some(connection)));
        let _scope = AtomicScope(shared.clone());
        self.transaction = Some(shared.clone());
        let result = operation(&self)?;
        if !self.read_only {
            let mut session = shared
                .lock()
                .map_err(|_| anyhow!("atomic database session poisoned"))?;
            session
                .as_ref()
                .context("atomic database session is closed")?
                .execute_batch("COMMIT")?;
            drop(session.take());
        }
        Ok(result)
    }

    // Validate ownership and mutate under the same write transaction. A stale
    // worker cannot pass a check and then overwrite a newer attempt's records.
    pub(crate) fn write<T>(&self, operation: impl FnOnce(&Connection) -> Result<T>) -> Result<T> {
        self.ensure_writable()?;
        let owned_write = |connection: &Connection| {
            if let Some(job) = &self.job {
                job.check(connection)?;
            }
            operation(connection)
        };
        if self.transaction.is_some() {
            return self.read(owned_write);
        }
        let _generation_guard = self.pin_generation_store(&crate::Fence::never())?;
        let connection = PooledConnection::take(&self.path)?;
        let transaction = connection.begin(rusqlite::TransactionBehavior::Immediate)?;
        let result = owned_write(&transaction)?;
        transaction.commit()?;
        Ok(result)
    }

    pub(crate) fn connect_path(path: &Path) -> Result<Connection> {
        let conn =
            Connection::open(path).with_context(|| format!("failed to open {}", path.display()))?;
        conn.busy_timeout(Duration::from_secs(30))?;
        conn.execute_batch(
            "PRAGMA journal_mode = WAL;
             PRAGMA foreign_keys = ON;
             PRAGMA synchronous = FULL;
             PRAGMA temp_store = MEMORY;",
        )?;
        Ok(conn)
    }

    fn initialize(conn: &Connection, project: &ProjectRecord) -> Result<()> {
        let transaction = conn.begin(rusqlite::TransactionBehavior::Immediate)?;
        transaction.execute_batch(&format!(
            "PRAGMA application_id = {APPLICATION_ID}; PRAGMA user_version = {SCHEMA_VERSION};"
        ))?;
        transaction.execute_batch(include_str!("db/schema.sql"))?;
        transaction.execute(
            "INSERT INTO projects (project_id, root_dir, created_at, config_json) VALUES (?1, ?2, ?3, ?4)",
            params![
                project.project_id,
                project.root_dir,
                project.created_at,
                project.config_json
            ],
        )
        .context("failed to insert project record")?;
        transaction.commit()?;
        Ok(())
    }
}

fn parse_event(row: &Row<'_>) -> rusqlite::Result<EventRecord> {
    let context_text: String = row.get(6)?;
    let context = serde_json::from_str(&context_text).unwrap_or(serde_json::Value::Null);
    Ok(EventRecord {
        id: row.get(0)?,
        project_id: row.get(1)?,
        ts: row.get(2)?,
        run_accession: row.get(3)?,
        stage: row.get(4)?,
        message: row.get(5)?,
        context,
    })
}

fn parse_catalog_enum<T>(index: usize, text: &str) -> rusqlite::Result<T>
where
    T: std::str::FromStr,
    T::Err: std::fmt::Display,
{
    text.parse().map_err(|error: T::Err| {
        rusqlite::Error::FromSqlConversionFailure(
            index,
            rusqlite::types::Type::Text,
            std::io::Error::new(std::io::ErrorKind::InvalidData, error.to_string()).into(),
        )
    })
}

pub(crate) fn catalog_text<'r>(
    row: &'r Row<'_>,
    index: usize,
    limit: u64,
) -> rusqlite::Result<&'r str> {
    use crate::error::{Condition, io_error};
    use rusqlite::{Error, types::Type};

    let text = row
        .get_ref(index)?
        .as_str()
        .map_err(|error| Error::FromSqlConversionFailure(index, Type::Text, Box::new(error)))?;
    if text.len() as u64 > limit {
        return Err(Error::FromSqlConversionFailure(
            index,
            Type::Text,
            io_error(
                std::io::ErrorKind::Other,
                Condition::ResourceRefused.with_message(format_args!(
                    "catalog text exceeds its admitted limit of {limit} bytes"
                )),
            )
            .into(),
        ));
    }
    Ok(text)
}

pub(crate) fn optional_catalog_text<'r>(
    row: &'r Row<'_>,
    index: usize,
    limit: u64,
) -> rusqlite::Result<Option<&'r str>> {
    if matches!(row.get_ref(index)?, rusqlite::types::ValueRef::Null) {
        Ok(None)
    } else {
        catalog_text(row, index, limit).map(Some)
    }
}

fn from_json_text<T: DeserializeOwned>(text: &str) -> Result<T> {
    serde_json::from_str(text).map_err(|err| anyhow!("failed to parse JSON '{text}': {err}"))
}
