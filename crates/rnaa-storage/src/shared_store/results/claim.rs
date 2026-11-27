use super::*;
use crate::filesystem::{LockMode, wait_for_file_lock};
use crate::resources::ExecutionResources;

/// Held across lookup, computation and project publication. Kernel ownership
/// releases on crash; no timestamp can steal a live producer's request.
#[must_use]
pub struct SharedResultClaim {
    pub(super) store: SharedStore,
    pub(super) group: OutputGroup,
    pub(super) key: SharedResultKey,
    _lock: File,
}

impl SharedStore {
    /// Wait using only a bounded identity after dropping decoded request models.
    /// Release idle resources only after the producer lock refuses a claim.
    pub fn claim_result_key(
        &self,
        group: OutputGroup,
        key: &SharedResultKey,
        db: &Database,
        timeout: Duration,
        fence: &Fence<'_>,
        release_idle: Option<&dyn Fn() -> Result<()>>,
    ) -> Result<SharedResultClaim> {
        let checks = db.ownership_fence(Some(fence));
        let fence = &checks;
        fence.poll()?;
        let digest = key.digest();
        let file = self.open_lock(Path::new(&format!(
            ".locks/result-{}-{digest}.lock",
            group.as_str()
        )))?;
        let mut logged = false;
        let lock = wait_for_file_lock(
            file,
            LockMode::Exclusive,
            (timeout, Duration::from_millis(25)),
            fence,
            || {
                if let Some(release_idle) = release_idle {
                    release_idle()?;
                }
                if !logged {
                    tracing::info!(request=%digest, "waiting for shared scientific result producer");
                    logged = true;
                }
                Ok(())
            },
        )?;
        fence.check_now()?;
        Ok(SharedResultClaim {
            store: self.clone(),
            group,
            key: key.clone(),
            _lock: lock
                .context("shared scientific result producer is busy; retry after it finishes")?,
        })
    }
}

impl SharedResultClaim {
    pub fn store(&self) -> &SharedStore {
        &self.store
    }

    /// Stage validators may suspend a source during later admission. Invalid
    /// candidates remain diagnostic history. Pressure relief runs after denial.
    /// Charge resident consumer memory during active inspection.
    pub fn find(
        &self,
        db: &Database,
        resources: &ExecutionResources,
        resident_bytes: u64,
        fence: &Fence<'_>,
        validate: impl Fn(SharedResult) -> Result<Option<SharedResult>>,
        relieve_pressure: Option<&PressureRelief<'_>>,
    ) -> Result<Option<SharedResult>> {
        let checks = db.ownership_fence(Some(fence));
        let fence = &checks;
        let own_path = fs::canonicalize(db.path())?.to_string_lossy().into_owned();
        let mut before = i64::MAX;
        loop {
            fence.poll()?;
            // Keyset iteration bounds discovery memory independently of history size.
            let entry = self
                .store
                .connection()?
                .query_row(
                    "SELECT entry_id,project_db,project_id,generation_id FROM shared_results
                 WHERE output_group=?1 AND stage=?2 AND request_sha256=?3 AND entry_id<?4
                 AND project_db<>?5 ORDER BY entry_id DESC LIMIT 1",
                    params![
                        self.group.as_str(),
                        self.key.stage,
                        self.key.digest,
                        before,
                        own_path
                    ],
                    |row| {
                        for i in 1..4 {
                            if row
                                .get_ref(i)?
                                .as_str()
                                .map_err(|e| {
                                    rusqlite::Error::FromSqlConversionFailure(
                                        i,
                                        rusqlite::types::Type::Text,
                                        Box::new(e),
                                    )
                                })?
                                .len()
                                > 16 * 1024
                            {
                                return Err(rusqlite::Error::InvalidQuery);
                            }
                        }
                        Ok((
                            row.get::<_, i64>(0)?,
                            row.get::<_, String>(1)?,
                            row.get::<_, String>(2)?,
                            row.get::<_, String>(3)?,
                        ))
                    },
                )
                .optional()?;
            let Some((id, path, project, generation)) = entry else {
                return Ok(None);
            };
            before = id;
            let candidate = source::inspect(
                self,
                db,
                resources,
                (Path::new(&path), &project, &generation),
                resident_bytes,
                fence,
                relieve_pressure,
            )
            .and_then(|candidate| match candidate {
                Some(result) => {
                    let expected = result.mapping_identity.clone();
                    let mapped = validate(result)?;
                    if mapped
                        .as_ref()
                        .is_some_and(|source| source.mapping_identity != expected)
                    {
                        bail!("shared validator substituted a different source or consumer");
                    }
                    Ok(mapped)
                }
                None => Ok(None),
            });
            match candidate {
                Ok(Some(result)) => {
                    fence.poll()?;
                    return Ok(Some(result));
                }
                Ok(None) => {}
                Err(error) => {
                    // Cancellation or lost consumer ownership must not turn into a miss.
                    if crate::error::condition(&error) == Some(crate::error::Condition::Cancelled) {
                        return Err(error);
                    }
                    fence.poll()?;
                    tracing::warn!(%generation,error=%format_args!("{error:#}"),"shared result candidate unavailable or invalid; preserving it and trying another");
                }
            }
        }
    }
    /// Persist discovery before the project commit. An unfinished/aborted source
    /// can never pass find(), while a committed source survives a crash before
    /// any post-commit shared-store finalization.
    pub fn prepare(&self, db: &Database, head: &crate::generations::GenerationHead) -> Result<()> {
        db.check_job()?;
        self.check_head(head)?;
        let owner = db
            .job
            .as_ref()
            .context("shared preparation requires an owned producer")?;
        if owner.attempt_id != head.attempt_id {
            bail!("shared result belongs to another attempt");
        }
        let matches:bool=db.read_row(
            "SELECT EXISTS(SELECT 1 FROM artifact_generations WHERE generation_id=?1 AND project_id=?2 AND output_group=?3 AND stage=?4 AND subject=?5 AND attempt_id=?6 AND payload_path=?7 AND request_sha256=?8 AND state='SEALED')",
            params![head.generation_id,db.project_id(),head.output_group.as_str(),head.stage,head.subject,head.attempt_id,head.payload_path.to_string_lossy(),head.request_sha256],|r|r.get(0))?;
        if !matches {
            bail!("shared result preparation requires the producer's exact sealed generation");
        }
        self.store.index_result_head(db, head)
    }

    fn check_head(&self, head: &crate::generations::GenerationHead) -> Result<()> {
        if head.output_group != self.group
            || head.stage != self.key.stage
            || head.request_sha256 != self.key.digest
        {
            bail!("shared result publication differs from its claimed request");
        }
        Ok(())
    }

    pub fn register(&self, db: &Database, head: &crate::generations::GenerationHead) -> Result<()> {
        self.check_head(head)?;
        self.store.register_result(db, head)
    }
}
