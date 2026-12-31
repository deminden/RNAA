use super::*;
use rnaa_runtime::FenceProbe;
use std::{any::Any, collections::HashMap, sync::Arc};

macro_rules! attempt_rows {
    ($suffix:literal $(,)?) => {
        concat!(
            "SELECT attempt_id, resource, stage, run_accession, request_sha256, owner, fencing_token,
                    state, cancel_requested, started_at, heartbeat_ms, lease_expires_ms, finished_at, last_error
             FROM job_attempts ",
            $suffix
        )
    };
}

impl FenceProbe for Database {
    fn probe(&self, force: bool) -> Result<()> {
        if self.job.is_some() || self.inspection_owner.is_some() {
            self.check_job_with(force)?;
        }
        Ok(())
    }

    fn has_current_success(&self) -> bool {
        self.single_probe_source()
            .and_then(|source| source.job.as_ref())
            .is_some_and(|job| job.throttle.has_current_success())
    }

    fn as_any(&self) -> Option<&dyn Any> {
        Some(self)
    }

    fn same_source(&self, other: &dyn FenceProbe) -> bool {
        let Some((left, right)) = self.single_probe_source().zip(
            other
                .as_any()
                .and_then(|other| other.downcast_ref::<Self>())
                .and_then(Self::single_probe_source),
        ) else {
            return false;
        };
        let same_job = left
            .job
            .as_ref()
            .zip(right.job.as_ref())
            .is_some_and(|(left, right)| Arc::ptr_eq(&left.throttle, &right.throttle));
        same_job
            && match (&left.job_checks, &right.job_checks) {
                (Some(left), Some(right)) => Arc::ptr_eq(left, right),
                (None, None) => true,
                _ => false,
            }
    }
}

impl Database {
    fn single_probe_source(&self) -> Option<&Self> {
        // A transaction may observe uncommitted state that the caller cannot see.
        if self.has_atomic_session() {
            return None;
        }
        match (&self.job, &self.inspection_owner) {
            (Some(_), None) => Some(self),
            (None, Some(owner)) => owner.single_probe_source(),
            _ => None,
        }
    }

    /// Create one time-throttled ownership fence for the job and its workers.
    pub fn job_fence(&self) -> crate::Fence<'_> {
        if self.single_probe_source().is_some() {
            crate::Fence::for_probe(self)
        } else {
            self.ownership_fence(None)
        }
    }

    /// Keep catalog ownership checks alongside a caller's cancellation fence.
    pub(crate) fn ownership_fence<'a>(
        &'a self,
        caller: Option<&'a crate::Fence<'a>>,
    ) -> crate::Fence<'a> {
        crate::Fence::delegated(caller, self)
    }

    /// An auxiliary publication callback must retain the exact writer attempt,
    /// including when its database handle is an atomic transaction clone.
    pub fn check_job_attempt(&self, attempt: &str) -> Result<()> {
        if self
            .job
            .as_ref()
            .is_none_or(|job| job.attempt_id != attempt)
        {
            bail!("publication does not belong to this writer attempt");
        }
        self.check_job()
    }

    /// Finish the attempt as the last mutation in an atomic publication session.
    pub fn complete_owned_job(&self, outcome: JobOutcome, message: Option<&str>) -> Result<()> {
        let identity = self
            .job
            .as_ref()
            .context("publication requires an owned job")?;
        self.write(|connection| identity.finish(self, connection, outcome, message))
    }

    /// Reconciliation shares the worker lock; it cannot promote, demote or prune
    /// artifacts while a worker is still writing the same run.
    pub fn with_idle_run<T>(
        &self,
        run: &str,
        operation: impl FnOnce(&Self) -> Result<T>,
    ) -> Result<Option<T>> {
        self.with_idle_resource(&resource_key(Some(run)), operation)
    }

    pub fn with_idle_analysis<T>(
        &self,
        operation: impl FnOnce(&Self) -> Result<T>,
    ) -> Result<Option<T>> {
        self.with_idle_resource(&resource_key(None), operation)
    }

    fn with_idle_resource<T>(
        &self,
        resource: &str,
        operation: impl FnOnce(&Self) -> Result<T>,
    ) -> Result<Option<T>> {
        let _generation_pin =
            crate::generations::GenerationStorePin::acquire(self.path(), &crate::Fence::never())?;
        let Some(_lock) = writer_lock(self, resource)? else {
            return Ok(None);
        };
        if self.write(|connection| expire_resource(connection, self, resource, now_ms))?
            == ResourceExpiry::Live
        {
            return Ok(None);
        }
        operation(self).map(Some)
    }

    /// Cooperative cancellation probe for long-running work.
    ///
    /// Outside a transaction, a probe that succeeded within the last
    /// `RNAA_CANCEL_PROBE_MS` (default 50 ms) is reused, so callers may probe
    /// in inner loops. Failures are never reused. Catalog write transactions
    /// still validate ownership themselves, so publication is not weakened.
    pub fn check_job(&self) -> Result<()> {
        self.check_job_with(false)
    }

    /// Probe the catalog now, ignoring the throttle. Use where an immediate
    /// answer matters more than cost, for example in tests of cancellation.
    pub fn check_job_now(&self) -> Result<()> {
        self.check_job_with(true)
    }

    fn check_job_with(&self, now: bool) -> Result<()> {
        rnaa_runtime::metrics::inc(rnaa_runtime::metrics::Counter::CancellationProbes);
        if let Some(owner) = &self.inspection_owner {
            owner.check_job_with(now)?;
        }
        if let Some(identity) = &self.job {
            if self.has_atomic_session() {
                // A transaction must see its own uncommitted state.
                return self.read(|connection| identity.check(connection));
            }
            let probe = || -> Result<()> {
                let periodic = crate::Fence::probe_is_periodic().unwrap_or(!now);
                if let Some(session) = &self.job_checks {
                    session
                        .lock()
                        .map_err(|_| anyhow::anyhow!("job query session poisoned"))?
                        .check(self.path(), identity, periodic)
                } else {
                    self.read(|connection| identity.check_probe(connection, periodic))
                }
            };
            if now {
                identity.throttle.check_now(probe)?;
            } else {
                identity.throttle.check(probe)?;
            }
        }
        Ok(())
    }

    /// Reject an orchestration call made with another stage's writer authority.
    pub fn check_job_scope(&self, stage: JobStage, run: Option<&str>) -> Result<()> {
        let identity = self
            .job
            .as_ref()
            .context("operation requires an owned job")?;
        self.read(|connection| {
            identity.check(connection)?;
            let matches: bool = connection.query_row(
                "SELECT stage=?2 AND run_accession IS ?3 FROM job_attempts WHERE attempt_id=?1",
                params![identity.attempt_id, stage.as_str(), run],
                |row| row.get(0),
            )?;
            if !matches {
                bail!("operation does not match its owning job stage and run");
            }
            Ok(())
        })
    }

    pub fn set_job_request(&self, digest: &str) -> Result<()> {
        let Some(identity) = &self.job else {
            return Ok(());
        };
        if digest.len() != 64 || !digest.bytes().all(|byte| byte.is_ascii_hexdigit()) {
            bail!("job request identity must be a SHA-256 digest");
        }
        self.write(|connection| {
            let changed = connection.execute(
                "UPDATE job_attempts SET request_sha256 = ?1 WHERE attempt_id = ?2
                 AND (request_sha256 IS NULL OR request_sha256 = ?1)",
                params![digest, identity.attempt_id],
            )?;
            if changed != 1 {
                return Err(crate::error::tag(
                    anyhow::anyhow!("an attempt cannot change its scientific request identity"),
                    crate::error::Condition::InputChanged,
                ));
            }
            Ok(())
        })
    }

    pub fn cancel_job(&self, attempt: &str) -> Result<bool> {
        self.cancel_job_because(attempt, "by `rnaa jobs cancel`")
    }

    /// Ask a job to stop. Its record says who or what asked.
    pub fn cancel_job_because(&self, attempt: &str, reason: &str) -> Result<bool> {
        let cancelled = self.write(|connection| Ok(connection.execute(
            "UPDATE job_attempts SET cancel_requested = 1, last_error = ?3 WHERE project_id = ?1 AND attempt_id = ?2 AND state = 'RUNNING'",
            params![self.project_id(), attempt, format!("cancellation requested {reason}")],
        )? == 1))?;
        rnaa_runtime::throttle::invalidate_all();
        Ok(cancelled)
    }

    pub fn list_job_attempts(&self, limit: usize) -> Result<Vec<JobAttempt>> {
        self.read_cached_rows(
            attempt_rows!("WHERE project_id = ?1 ORDER BY rowid DESC LIMIT ?2"),
            params![self.project_id(), i64::try_from(limit).unwrap_or(i64::MAX)],
            |row| Ok(attempt_row(row)?),
        )
    }

    /// Inspect only the newest owner of one run, independent of unrelated or
    /// arbitrarily long attempt history. This observation grants no ownership.
    pub fn latest_run_job(&self, run: &str) -> Result<Option<JobAttempt>> {
        self.latest_resource_job(Some(run))
    }

    /// For each run the stage of its last attempt, and the number of attempts at that stage.
    pub fn attempts_by_run(&self) -> Result<HashMap<String, (String, i64)>> {
        self.read_cached_rows(
            "SELECT a.run_accession, a.stage, COUNT(*) FROM job_attempts a
             JOIN (SELECT run_accession AS run, stage, MAX(fencing_token) FROM job_attempts
                   WHERE project_id = ?1 AND run_accession IS NOT NULL GROUP BY run_accession) last
               ON last.run = a.run_accession AND last.stage = a.stage
             WHERE a.project_id = ?1 GROUP BY a.run_accession",
            params![self.project_id()],
            |row| Ok((row.get(0)?, (row.get(1)?, row.get(2)?))),
        )
    }

    /// Observe exact attempts together, including terminal and superseded owners.
    pub fn job_attempts<'a>(
        &self,
        attempts: impl IntoIterator<Item = &'a str>,
    ) -> Result<HashMap<String, JobAttempt>> {
        let attempts: Vec<_> = attempts.into_iter().collect();
        if attempts.is_empty() {
            return Ok(HashMap::new());
        }
        let requested = serde_json::to_string(&attempts)?;
        self.read_cached_rows(
            attempt_rows!(
                "WHERE project_id = ?1 AND attempt_id IN (SELECT value FROM json_each(?2))"
            ),
            params![self.project_id(), requested],
            |row| {
                let job = attempt_row(row)?;
                Ok((job.attempt_id.clone(), job))
            },
        )
    }

    /// Observe running jobs at the newest fence for their resource. The returned
    /// snapshot grants no authority to change a run.
    pub fn latest_running_jobs(&self, stages: &[JobStage]) -> Result<Vec<JobAttempt>> {
        if stages.is_empty() {
            return Ok(Vec::new());
        }
        let stages = serde_json::to_string(
            &stages
                .iter()
                .map(|stage| stage.as_str())
                .collect::<Vec<_>>(),
        )?;
        self.read_cached_rows(
            attempt_rows!(
                "AS active
             WHERE project_id = ?1 AND state = 'RUNNING'
             AND stage IN (SELECT value FROM json_each(?2))
             AND fencing_token = (SELECT latest.fencing_token FROM job_attempts AS latest
                 WHERE latest.project_id = active.project_id AND latest.resource = active.resource
                 ORDER BY latest.fencing_token DESC LIMIT 1)",
            ),
            params![self.project_id(), stages],
            |row| Ok(attempt_row(row)?),
        )
    }

    /// Inspect the latest analysis owner without decoding retained attempt history.
    pub fn latest_analysis_job(&self) -> Result<Option<JobAttempt>> {
        self.latest_resource_job(None)
    }

    fn latest_resource_job(&self, run: Option<&str>) -> Result<Option<JobAttempt>> {
        self.read(|connection| {
            connection.query_row(
                attempt_rows!("WHERE project_id = ?1 AND resource = ?2 ORDER BY fencing_token DESC LIMIT 1"),
                params![self.project_id(), resource_key(run)],
                attempt_row,
            ).optional().map_err(Into::into)
        })
    }

    /// Recovery and claims use the same writer lock and immediate transaction.
    /// Live processes are left alone, even if a long pause expired their lease.
    pub fn recover_jobs(&self) -> Result<usize> {
        self.recover_jobs_with(now_ms)
    }

    /// Recover jobs using the supplied Unix-epoch millisecond clock. The same
    /// writer exclusion and expiry checks apply as in `recover_jobs`.
    pub fn recover_jobs_with(&self, clock: impl Fn() -> Result<i64>) -> Result<usize> {
        let cutoff = clock()?;
        let resources = self.read(|connection| {
            let mut statement = connection.prepare_cached(
                "SELECT resource FROM job_attempts
                 WHERE project_id = ?1 AND state = 'RUNNING' AND lease_expires_ms <= ?2
                 ORDER BY resource",
            )?;
            Ok(statement
                .query_map(params![self.project_id(), cutoff], |row| {
                    row.get::<_, String>(0)
                })?
                .collect::<rusqlite::Result<Vec<_>>>()?)
        })?;
        let mut recovered = 0;
        for resource in resources {
            let Some(_lock) = writer_lock(self, &resource)? else {
                continue;
            };
            // Re-read the current attempt after taking the writer lock.
            let expiry = self
                .write(|connection| expire_resource(connection, self, &resource, || Ok(cutoff)))?;
            recovered += usize::from(expiry == ResourceExpiry::Recovered);
        }
        Ok(recovered + self.recover_orphans()?)
    }

    /// Runs that are marked as in work, but no attempt at them is known any more. This is
    /// what a catalog looks like that was repaired from an older copy. Without this, a
    /// command would wait for a download that nobody does.
    fn recover_orphans(&self) -> Result<usize> {
        const NOBODY: &str = "state = ?1 AND NOT EXISTS (SELECT 1 FROM job_attempts j
            WHERE j.run_accession = runs.run_accession AND j.state = 'RUNNING')";
        let mut recovered = 0;
        for (running, retry) in JobStage::ALL.iter().filter_map(|stage| stage.run_states()) {
            let find = format!("SELECT EXISTS (SELECT 1 FROM runs WHERE {NOBODY})");
            let found = self.read(|connection| {
                let mut statement = connection.prepare_cached(&find)?;
                Ok(statement.query_row([running.as_str()], |row| row.get::<_, bool>(0))?)
            })?;
            if !found {
                continue;
            }
            // A claim marks the attempt and the run in one transaction.
            recovered += self.write(|connection| {
                Ok(connection.execute(
                    &format!("UPDATE runs SET state = ?2, last_error = ?3, updated_at = ?4 WHERE {NOBODY}"),
                    params![
                        running.as_str(),
                        retry.as_str(),
                        format!("was {}, but no command worked on it; it begins again", running.as_str()),
                        now_rfc3339()
                    ],
                )?)
            })?;
        }
        Ok(recovered)
    }
}

fn attempt_row(row: &rusqlite::Row<'_>) -> rusqlite::Result<JobAttempt> {
    Ok(JobAttempt {
        attempt_id: row.get(0)?,
        resource: row.get(1)?,
        stage: row.get(2)?,
        run_accession: row.get(3)?,
        request_sha256: row.get(4)?,
        owner: row.get(5)?,
        fencing_token: row.get(6)?,
        state: row.get(7)?,
        cancel_requested: row.get(8)?,
        started_at: row.get(9)?,
        heartbeat_ms: row.get(10)?,
        lease_expires_ms: row.get(11)?,
        finished_at: row.get(12)?,
        last_error: row.get(13)?,
    })
}
