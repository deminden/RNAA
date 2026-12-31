//! Durable local worker ownership. Database fencing and file writer exclusion are
//! complementary: expiry cannot permit a second writer while a paused process is
//! still inside a scientific engine that does not expose cancellation callbacks.
mod check_session;
pub(crate) use check_session::JobCheckSession;
mod database;
pub mod lifecycle;
mod locking;
mod stage;
pub use stage::JobStage;

use locking::{resource_key, writer_lock};

use crate::db::Connection;
use crate::{
    Database, RunState,
    util::{now_ms, now_rfc3339},
};
use anyhow::{Context, Result, bail};
use rnaa_runtime::sha256::{Digest, Sha256};
use rusqlite::{OptionalExtension, params};
use serde::Serialize;
use std::fs::File;
use std::sync::mpsc::{self, RecvTimeoutError, Sender};
use std::thread::{self, JoinHandle};
use std::time::Duration;

const LEASE: Duration = Duration::from_secs(45);
const HEARTBEAT: Duration = Duration::from_secs(5);

#[derive(Debug, Clone)]
pub(crate) struct JobIdentity {
    pub attempt_id: String,
    owner: String,
    token: i64,
    /// Shared by every database handle of this lease.
    pub(crate) throttle: std::sync::Arc<rnaa_runtime::ProbeThrottle>,
}

impl JobIdentity {
    pub(crate) fn check(&self, connection: &Connection) -> Result<()> {
        self.check_probe(connection, false)
    }

    fn check_probe(&self, connection: &Connection, periodic: bool) -> Result<()> {
        self.check_at(connection, now_ms()?, periodic)
    }

    fn check_at(&self, connection: &Connection, now: i64, periodic: bool) -> Result<()> {
        use rnaa_runtime::metrics::{Counter, inc};
        inc(Counter::CancellationProbesReachingDb);
        if periodic {
            inc(Counter::PeriodicOwnershipQueries);
        }
        // The parameters already have these types. Expressions keep STAT4 from
        // recompiling the indexed lookup when the cache clears its bindings.
        let mut statement = connection.prepare_cached(
            "SELECT EXISTS(SELECT 1 FROM job_attempts a JOIN job_resources r
             ON r.project_id = a.project_id AND r.resource = a.resource
             WHERE a.attempt_id = CAST(?1 AS TEXT) AND a.owner = CAST(?2 AS TEXT)
             AND a.fencing_token = CAST(?3 AS INTEGER)
             AND r.fencing_token = a.fencing_token AND a.state = 'RUNNING'
             AND a.cancel_requested = 0 AND a.lease_expires_ms > CAST(?4 AS INTEGER))",
        )?;
        let valid: bool = statement.query_row(
            params![self.attempt_id, self.owner, self.token, now],
            |row| row.get(0),
        )?;
        if !valid {
            return Err(crate::error::tag(
                anyhow::anyhow!(
                    "job {} lost ownership, expired, or was cancelled",
                    self.attempt_id
                ),
                crate::error::Condition::Cancelled,
            ));
        }
        Ok(())
    }

    fn renew(&self, connection: &Connection, clock: impl FnOnce() -> Result<i64>) -> Result<()> {
        let now = clock()?;
        self.check_at(connection, now, false)?;
        connection.execute(
            "UPDATE job_attempts SET heartbeat_ms = ?1, lease_expires_ms = ?2 WHERE attempt_id = ?3",
            params![now, now + duration_ms(LEASE)?, self.attempt_id],
        )?;
        Ok(())
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct JobAttempt {
    pub attempt_id: String,
    pub resource: String,
    pub stage: JobStage,
    pub run_accession: Option<String>,
    pub request_sha256: Option<String>,
    pub owner: String,
    pub fencing_token: i64,
    pub state: String,
    pub cancel_requested: bool,
    pub started_at: String,
    pub heartbeat_ms: i64,
    pub lease_expires_ms: i64,
    pub finished_at: Option<String>,
    pub last_error: Option<String>,
}

#[derive(Debug, Clone, Copy)]
pub enum JobOutcome {
    Succeeded,
    Failed,
    Interrupted,
}

impl JobOutcome {
    pub fn from_success(success: bool) -> Self {
        if success {
            Self::Succeeded
        } else {
            Self::Failed
        }
    }

    fn as_str(self) -> &'static str {
        match self {
            Self::Succeeded => "SUCCEEDED",
            Self::Failed => "FAILED",
            Self::Interrupted => "INTERRUPTED",
        }
    }
}

#[derive(Debug, thiserror::Error)]
#[error("could not finalize failed job: {0:#}")]
struct JobFinalizationError(anyhow::Error);

pub struct JobLease {
    _generation_pin: std::sync::Arc<crate::generations::GenerationStorePin>,
    db: Database,
    identity: JobIdentity,
    // Never remove lock files: unlinking would allow two independent lock inodes.
    _writer_lock: File,
    stop: Option<Sender<()>>,
    heartbeat: Option<JoinHandle<()>>,
    finished: bool,
}

/// Held while a command downloads or counts. The settings in the catalog belong to
/// it, because its jobs compare them. `None` means that another command has it.
pub fn ingest_session(db: &Database) -> Result<Option<File>> {
    writer_lock(db, "ingest-session")
}

impl JobLease {
    /// None means another worker owns the resource, or the queued run is no longer
    /// in a ready state. Readiness, the claim and the RUNNING state are atomic.
    pub fn try_acquire(
        db: &Database,
        stage: JobStage,
        run: Option<&str>,
        ready: &[RunState],
    ) -> Result<Option<Self>> {
        Self::acquire_resource(db, stage, run, ready, &resource_key(run))
    }

    pub fn try_acquire_reference(db: &Database, reference: &str) -> Result<Option<Self>> {
        if std::path::Path::new(reference).components().count() != 1
            || !matches!(
                std::path::Path::new(reference).components().next(),
                Some(std::path::Component::Normal(_))
            )
        {
            bail!("reference subject must be a single path component");
        }
        let independent = db.for_reference_job()?;
        Self::acquire_resource(
            &independent,
            JobStage::Refs,
            None,
            &[],
            &format!("reference:{reference}"),
        )
    }

    fn acquire_resource(
        db: &Database,
        stage: JobStage,
        run: Option<&str>,
        ready: &[RunState],
        resource: &str,
    ) -> Result<Option<Self>> {
        if db.job.is_some() {
            bail!("cannot nest a worker lease");
        }
        let running = stage.running_state();
        let scoped = stage.project_scoped();
        let generation_pin =
            crate::generations::GenerationStorePin::acquire(db.path(), &crate::Fence::never())?;
        if scoped != run.is_none() {
            bail!("analysis jobs require a project subject; ingest jobs require a run");
        }
        if run.is_some() && ready.is_empty() {
            bail!("run jobs require explicit ready states");
        }
        if stage == JobStage::Refs && !resource.starts_with("reference:") {
            bail!("reference jobs require a reference resource");
        }
        let Some(lock) = writer_lock(db, resource)? else {
            return Ok(None);
        };
        let identity = db.write(|connection| {
            if expire_resource(connection, db, resource, now_ms)? == ResourceExpiry::Live {
                return Ok(None);
            }
            if let Some(run) = run {
                let state: Option<String> = connection.query_row(
                    "SELECT state FROM runs WHERE project_id = ?1 AND run_accession = ?2",
                    params![db.project_id(), run], |row| row.get(0),
                ).optional()?;
                if !ready.iter().any(|ready| Some(ready.as_str()) == state.as_deref()) {
                    return Ok(None);
                }
            }
            connection.execute(
                "INSERT INTO job_resources(project_id, resource, fencing_token) VALUES (?1, ?2, 1)
                 ON CONFLICT(project_id, resource) DO UPDATE SET fencing_token = fencing_token + 1",
                params![db.project_id(), resource],
            )?;
            let token = connection.query_row(
                "SELECT fencing_token FROM job_resources WHERE project_id = ?1 AND resource = ?2",
                params![db.project_id(), resource], |row| row.get(0),
            )?;
            // A new token fences any older identity for this resource.
            rnaa_runtime::throttle::invalidate_all();
            let identity = JobIdentity {
                attempt_id: uuid::Uuid::new_v4().to_string(),
                owner: format!("{}:{}", std::process::id(), uuid::Uuid::new_v4()),
                token,
                throttle: std::sync::Arc::new(rnaa_runtime::ProbeThrottle::from_env()),
            };
            let now = now_ms()?;
            connection.execute(
                "INSERT INTO job_attempts(attempt_id, project_id, resource, stage, run_accession,
                 owner, fencing_token, state, started_at, heartbeat_ms, lease_expires_ms)
                 VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, 'RUNNING', ?8, ?9, ?10)",
                params![identity.attempt_id, db.project_id(), resource, stage.as_str(), run,
                    identity.owner, identity.token, now_rfc3339(), now, now + duration_ms(LEASE)?],
            )?;
            if let (Some(run), Some(running)) = (run, running) {
                connection.execute(
                    "UPDATE runs SET state = ?1, last_error = NULL, updated_at = ?2 WHERE run_accession = ?3",
                    params![running.as_str(), now_rfc3339(), run],
                )?;
            }
            job_event(connection, db, stage, run, "job claimed", &identity.attempt_id)?;
            Ok(Some(identity))
        })?;
        let Some(identity) = identity else {
            return Ok(None);
        };
        let (sender, receiver) = mpsc::channel();
        let renewal_db = db.clone();
        let renewal_identity = identity.clone();
        let heartbeat = thread::spawn(move || {
            while matches!(
                receiver.recv_timeout(HEARTBEAT),
                Err(RecvTimeoutError::Timeout)
            ) {
                let renewed =
                    renewal_db.write(|connection| renewal_identity.renew(connection, now_ms));
                if let Err(error) = renewed {
                    let terminal =
                        renewal_db
                            .read(|connection| {
                                Ok(connection.query_row(
                        "SELECT state <> 'RUNNING' FROM job_attempts WHERE attempt_id = ?1",
                        params![renewal_identity.attempt_id], |row| row.get::<_, bool>(0))?)
                            })
                            .unwrap_or(false);
                    if !terminal {
                        tracing::warn!(attempt = %renewal_identity.attempt_id, "job heartbeat stopped: {error:#}");
                    }
                    break;
                }
            }
        });
        Ok(Some(Self {
            _generation_pin: generation_pin,
            db: db.clone(),
            identity,
            _writer_lock: lock,
            stop: Some(sender),
            heartbeat: Some(heartbeat),
            finished: false,
        }))
    }

    /// Mutations through this handle check the fencing token inside their write
    /// transaction. Copies retained after completion lose their write authority.
    pub fn database(&self) -> Database {
        let mut db = self.db.clone();
        db.job = Some(self.identity.clone());
        db
    }

    pub fn attempt_id(&self) -> &str {
        &self.identity.attempt_id
    }

    pub fn finish(&mut self, outcome: JobOutcome, message: Option<&str>) -> Result<()> {
        self.stop_heartbeat();
        let already_committed = self.db.read_row("SELECT EXISTS(SELECT 1 FROM job_attempts a JOIN job_resources r
            ON r.project_id = a.project_id AND r.resource = a.resource WHERE a.attempt_id = ?1
            AND a.owner = ?2 AND a.fencing_token = ?3 AND r.fencing_token = a.fencing_token AND a.state = ?4)",
            params![self.identity.attempt_id, self.identity.owner, self.identity.token, outcome.as_str()],
            |row| row.get::<_, bool>(0))?;
        if !already_committed {
            self.terminate(outcome, message)?;
        }
        self.finished = true;
        Ok(())
    }

    /// Close the attempt while retaining the stage error if finalization also fails.
    pub fn finish_result<T>(
        &mut self,
        result: Result<T>,
        outcome: impl FnOnce(&T) -> JobOutcome,
    ) -> Result<T> {
        match result {
            Ok(value) => {
                self.finish(outcome(&value), None)?;
                Ok(value)
            }
            Err(error) => {
                if let Err(finish) = self.finish(JobOutcome::Failed, Some(&format!("{error:#}"))) {
                    return Err(error.context(JobFinalizationError(finish)));
                }
                Err(error)
            }
        }
    }

    /// End ownership and release the physical writer lock before starting a
    /// different operation on this resource. Completed fenced handles stay inert.
    pub fn finish_and_release(
        mut self,
        outcome: JobOutcome,
        message: Option<&str>,
    ) -> Result<Database> {
        self.finish(outcome, message)?;
        Ok(self.db.clone())
    }

    fn stop_heartbeat(&mut self) {
        if let Some(sender) = self.stop.take() {
            let _ = sender.send(());
        }
        if let Some(thread) = self.heartbeat.take() {
            let _ = thread.join();
        }
    }

    fn terminate(&self, outcome: JobOutcome, message: Option<&str>) -> Result<()> {
        self.db
            .write(|connection| self.identity.finish(&self.db, connection, outcome, message))
    }
}

impl JobIdentity {
    fn finish(
        &self,
        db: &Database,
        connection: &Connection,
        outcome: JobOutcome,
        message: Option<&str>,
    ) -> Result<()> {
        if matches!(outcome, JobOutcome::Succeeded) {
            self.check(connection)?;
        }
        let job = connection
            .query_row(
                "SELECT a.stage, a.run_accession, a.cancel_requested, a.last_error FROM job_attempts a
                 JOIN job_resources r ON r.project_id = a.project_id AND r.resource = a.resource
                 WHERE a.attempt_id = ?1 AND a.owner = ?2 AND a.fencing_token = ?3
                 AND r.fencing_token = a.fencing_token AND a.state = 'RUNNING'",
                params![self.attempt_id, self.owner, self.token],
                |row| {
                    Ok((
                        row.get::<_, JobStage>(0)?,
                        row.get::<_, Option<String>>(1)?,
                        row.get::<_, bool>(2)?,
                        row.get::<_, Option<String>>(3)?,
                    ))
                },
            )
            .optional()?
            .context("attempt no longer owns the job")?;
        let outcome = match (outcome, &job.1) {
            // The run is not to blame, and the next command goes on with it.
            (JobOutcome::Failed, Some(run))
                if crate::memory_turn::stepped_aside(&db.root()?, run) =>
            {
                JobOutcome::Interrupted
            }
            (outcome, _) => outcome,
        };
        let status = if job.2 { "CANCELLED" } else { outcome.as_str() };
        let detail = if job.2 {
            job.3.or_else(|| Some("cancellation requested".into()))
        } else if let Some(message) = message {
            Some(message.to_string())
        } else if status == "FAILED" {
            let error: Option<String> = if let Some(run) = &job.1 {
                connection
                    .query_row(
                        "SELECT last_error FROM runs WHERE run_accession = ?1",
                        params![run],
                        |row| row.get(0),
                    )
                    .optional()?
                    .flatten()
            } else {
                connection.query_row("SELECT last_error FROM project_stages WHERE project_id = ?1 AND stage = ?2", params![db.project_id(), job.0.as_str()], |row| row.get(0)).optional()?.flatten()
            };
            Some(error.unwrap_or_else(|| "stage reported failure".into()))
        } else {
            None
        };
        connection.execute(
                "UPDATE job_attempts SET state = ?1, finished_at = ?2, last_error = ?3 WHERE attempt_id = ?4",
                params![status, now_rfc3339(), detail, self.attempt_id],
            )?;
        rnaa_runtime::throttle::invalidate_all();
        if status != "SUCCEEDED" {
            reset_running(
                connection,
                job.0,
                job.1.as_deref(),
                detail.as_deref().unwrap_or(status),
            )?;
        }
        job_event(
            connection,
            db,
            job.0,
            job.1.as_deref(),
            status,
            &self.attempt_id,
        )
    }
}

impl Drop for JobLease {
    fn drop(&mut self) {
        self.stop_heartbeat();
        if !self.finished
            && let Err(error) = self.terminate(
                JobOutcome::Interrupted,
                Some("worker exited before completing the attempt"),
            )
        {
            tracing::warn!(attempt = %self.identity.attempt_id, "could not close interrupted job: {error:#}");
        }
    }
}

#[derive(PartialEq, Eq)]
enum ResourceExpiry {
    Idle,
    Live,
    Recovered,
}

/// The caller holds the writer lock, so an expired attempt can be fenced and recovered.
fn expire_resource(
    connection: &Connection,
    db: &Database,
    resource: &str,
    clock: impl FnOnce() -> Result<i64>,
) -> Result<ResourceExpiry> {
    let job = connection.query_row(
        "SELECT attempt_id, stage, run_accession, lease_expires_ms, cancel_requested FROM job_attempts
         WHERE project_id = ?1 AND resource = ?2 AND state = 'RUNNING'",
        params![db.project_id(), resource],
        |row| Ok((row.get::<_, String>(0)?, row.get(1)?, row.get::<_, Option<String>>(2)?, row.get::<_, i64>(3)?, row.get::<_, bool>(4)?)),
    ).optional()?;
    let Some((attempt, stage, run, expiry, cancelled)) = job else {
        return Ok(ResourceExpiry::Idle);
    };
    if expiry > clock()? {
        return Ok(ResourceExpiry::Live);
    }
    connection.execute(
        "UPDATE job_attempts SET state = ?1, finished_at = ?2, last_error = 'worker lease expired' WHERE attempt_id = ?3",
        params![if cancelled { "CANCELLED" } else { "INTERRUPTED" }, now_rfc3339(), attempt],
    )?;
    rnaa_runtime::throttle::invalidate_all();
    reset_running(connection, stage, run.as_deref(), "worker lease expired")?;
    job_event(
        connection,
        db,
        stage,
        run.as_deref(),
        "expired worker recovered",
        &attempt,
    )?;
    Ok(ResourceExpiry::Recovered)
}

fn reset_running(
    connection: &Connection,
    stage: JobStage,
    run: Option<&str>,
    message: &str,
) -> Result<()> {
    let Some(run) = run else {
        connection.execute(
            "UPDATE project_stages SET state = 'FAILED', last_error = ?1, updated_at = ?2 WHERE state = 'RUNNING' AND stage = ?3",
            params![message, now_rfc3339(), stage.as_str()],
        )?;
        return Ok(());
    };
    let Some((running, retry)) = stage.run_states() else {
        return Ok(());
    };
    connection.execute(
        "UPDATE runs SET state = ?1, last_error = ?2, updated_at = ?3 WHERE state = ?4
         AND run_accession = ?5",
        params![
            retry.as_str(),
            message,
            now_rfc3339(),
            running.as_str(),
            run
        ],
    )?;
    Ok(())
}

fn job_event(
    connection: &Connection,
    db: &Database,
    stage: JobStage,
    run: Option<&str>,
    message: &str,
    attempt: &str,
) -> Result<()> {
    connection.execute(
        "INSERT INTO events(project_id, ts, stage, run_accession, message, context_json) VALUES (?1, ?2, ?3, ?4, ?5, ?6)",
        params![db.project_id(), now_rfc3339(), stage.as_str(), run, message, serde_json::json!({"attempt_id":attempt}).to_string()],
    )?;
    Ok(())
}

fn duration_ms(duration: Duration) -> Result<i64> {
    Ok(i64::try_from(duration.as_millis())?)
}

#[cfg(test)]
mod tests;
