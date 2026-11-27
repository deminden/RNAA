use super::*;
use crate::error::Condition;
use crate::filesystem::{recover_move, recover_remove};
use crate::util::{now_ms, trash_deadline_ms};

#[derive(Debug, Serialize)]
pub struct GcEntry {
    pub sha256: String,
    pub bytes: u64,
    pub state: String,
    pub action: String,
    pub owners: u64,
    pub legacy_hold: bool,
    pub diagnostics: Vec<String>,
}
#[derive(Debug, Serialize)]
pub struct GcReport {
    pub applied: bool,
    pub entries: Vec<GcEntry>,
    pub errors: Vec<String>,
}

impl SharedStore {
    fn state(&self, sha256: &str) -> Result<(u64, String, bool, Option<i64>)> {
        Ok(self.connection()?.query_row(
            "SELECT bytes,state,legacy_hold,purge_after_ms FROM blobs WHERE sha256=?1",
            [sha256],
            |row| Ok((read_u64(row, 0)?, row.get(1)?, row.get(2)?, row.get(3)?)),
        )?)
    }
    /// The blob lock remains held throughout each filesystem transition. Durable
    /// intent precedes rename/unlink; retries complete the same operation.
    pub(super) fn recover_blob_state(
        &self,
        sha256: &str,
        fence: &Fence<'_>,
    ) -> Result<Option<(u64, String)>> {
        let Some((bytes, state)) = self.existing_blob(sha256)? else {
            return Ok(None);
        };
        if matches!(state.as_str(), "LIVE" | "TRASHED" | "DELETED") {
            return Ok(Some((bytes, state)));
        }
        let live = self.blob_path(sha256)?;
        let trash = self.trash_path(sha256)?;
        let completed = match state.as_str() {
            "TRASHING" | "RESTORING" => {
                let trashing = state == "TRASHING";
                if trashing {
                    self.require_unowned(sha256)?;
                }
                let (from, to, completed) = if trashing {
                    (&live, &trash, "TRASHED")
                } else {
                    (&trash, &live, "LIVE")
                };
                recover_move(
                    from,
                    to,
                    |path| {
                        if trashing {
                            self.require_unlinked_blob(path)?;
                        }
                        self.verify_file_checked(path, sha256, bytes, fence)
                    },
                    |from, to| {
                        fence.check_now()?;
                        self.move_file(from, to)
                    },
                    "ambiguous shared store move; retain for diagnosis",
                )
                .with_context(|| format!("recovering shared blob {sha256}"))?;
                fence.check_now()?;
                self.transition_blob(sha256, &state, completed)?;
                completed
            }
            "DELETING" => {
                self.require_unowned(sha256)?;
                if live.try_exists()? {
                    bail!("refusing shared purge with an unexpected live copy");
                }
                recover_remove(
                    &trash,
                    |path| {
                        self.verify_file_checked(path, sha256, bytes, fence)?;
                        self.require_unlinked_blob(path)?;
                        fence.check_now()
                    },
                    |path| fs::remove_file(path),
                )?;
                fence.check_now()?;
                self.transition_blob(sha256, "DELETING", "DELETED")?;
                "DELETED"
            }
            _ => bail!("invalid shared blob state"),
        };
        Ok(Some((bytes, completed.into())))
    }
    pub fn restore(&self, sha256: &str) -> Result<()> {
        let _lock = self.lock(sha256, false)?.ok_or_else(|| {
            Condition::ResourceRefused.with_message("shared blob is busy; retry restore")
        })?;
        let fence = &Fence::never();
        let (bytes, state) = self.recovered_blob(sha256, fence)?;
        match state.as_str() {
            "LIVE" => self.verify_file_checked(&self.blob_path(sha256)?, sha256, bytes, fence),
            "TRASHED" => self.restore_retained(sha256, bytes, fence),
            _ => bail!("only a retained trash blob can be restored"),
        }
    }
    pub(super) fn restore_retained(
        &self,
        sha256: &str,
        bytes: u64,
        fence: &Fence<'_>,
    ) -> Result<()> {
        self.verify_file_checked(&self.trash_path(sha256)?, sha256, bytes, fence)?;
        fence.check_now()?;
        self.transition_blob(sha256, "TRASHED", "RESTORING")?;
        self.recovered_blob(sha256, fence).map(|_| ())
    }
    /// Dry runs do not reconcile owners/pins or complete pending filesystem work.
    /// Unindexed files and legacy holds are never collection candidates.
    pub fn gc(&self, options: GcOptions) -> Result<GcReport> {
        trash_deadline_ms(now_ms()?, options.trash_days)?;
        let mut report = GcReport {
            applied: options.apply,
            entries: Vec::new(),
            errors: Vec::new(),
        };
        for status in self.status()? {
            let mut entry = GcEntry {
                sha256: status.sha256.clone(),
                bytes: status.bytes,
                state: status.state.clone(),
                action: String::new(),
                owners: status.owners,
                legacy_hold: status.legacy_hold,
                diagnostics: Vec::new(),
            };
            if let Err(error) = self.collect_one(&mut entry, options) {
                entry.action = "held_error".into();
                entry.diagnostics.push(format!("{error:#}"));
                report.errors.push(format!("{}: {error:#}", entry.sha256));
            }
            report.entries.push(entry);
        }
        Ok(report)
    }
    fn collect_one(&self, entry: &mut GcEntry, options: GcOptions) -> Result<()> {
        let sha256 = &entry.sha256;
        let fence = &Fence::never();
        let Some(_lock) = self.lock(sha256, false)? else {
            entry.action = "held_busy".into();
            return Ok(());
        };
        if self.copy_pending(sha256)? {
            entry.action = "held_copy".into();
            entry
                .diagnostics
                .push("unfinished or unindexed shared copy must be preserved".into());
            return Ok(());
        }
        let (bytes, mut state, protected, purge_after) = self.state(sha256)?;
        entry.legacy_hold = protected;
        if protected {
            entry.action = "held_legacy".into();
            return Ok(());
        }
        if options.apply && matches!(state.as_str(), "TRASHING" | "RESTORING" | "DELETING") {
            state = self.recovered_blob(sha256, fence)?.1;
        }
        entry.state = state.clone();
        let (owners, errors) = self.reconcile_owners(sha256, options.apply)?;
        entry.owners = owners;
        entry.diagnostics = errors;
        if options.apply {
            // Exclusive acquisition proves all durable reader rows are stale.
            self.connection()?
                .execute("DELETE FROM pins WHERE sha256=?1", [sha256])?;
        }
        if owners > 0 {
            entry.action = "held_owned".into();
            return Ok(());
        }
        let path = if state == "TRASHED" {
            self.trash_path(sha256)?
        } else {
            self.blob_path(sha256)?
        };
        let present = path.try_exists()?;
        if present && self.has_additional_hardlinks(&path)? {
            entry.action = "held_external_links".into();
            return Ok(());
        }
        if state == "LIVE" {
            if !present {
                entry.action = "retire_empty".into();
                if options.apply {
                    self.transition_blob(sha256, "LIVE", "DELETED")?;
                    state = "DELETED".into();
                }
            } else {
                self.verify_file_checked(&path, sha256, bytes, fence)?;
                entry.action = "trash".into();
                if options.apply {
                    // All owner reconciliation is complete before this short mark.
                    let connection = self.connection()?;
                    let transaction = connection.begin(TransactionBehavior::Immediate)?;
                    let protected:bool=transaction.query_row("SELECT EXISTS(SELECT 1 FROM owners WHERE sha256=?1) OR EXISTS(SELECT 1 FROM pins WHERE sha256=?1)",[sha256],|row|row.get(0))?;
                    if protected {
                        bail!("shared ownership changed before collection");
                    }
                    let now = now_ms()?;
                    let expiry = trash_deadline_ms(now, options.trash_days)?;
                    if transaction.execute("UPDATE blobs SET state='TRASHING',trashed_at_ms=?1,purge_after_ms=?2 WHERE sha256=?3 AND state='LIVE'",params![now,expiry,sha256])? != 1 {
                        return Err(Condition::InputChanged.with_message("shared blob state changed before collection"));
                    }
                    transaction.commit()?;
                    state = self.recovered_blob(sha256, fence)?.1;
                }
            }
        } else if state == "TRASHED" {
            self.verify_file_checked(&path, sha256, bytes, fence)?;
            let expired = purge_after.context("trash blob has no retention deadline")? <= now_ms()?;
            if options.purge_expired && expired {
                entry.action = "purge".into();
                if options.apply {
                    self.transition_blob(sha256, "TRASHED", "DELETING")?;
                    state = self.recovered_blob(sha256, fence)?.1;
                }
            } else {
                entry.action = "held_trash_window".into();
            }
        } else if state == "DELETED" {
            entry.action = "already_deleted".into();
        } else {
            entry.action = "resume_pending".into();
        }
        entry.state = state;
        Ok(())
    }
    fn require_unlinked_blob(&self, path: &Path) -> Result<()> {
        if self.has_additional_hardlinks(path)? {
            bail!("shared blob has additional hardlinks; preserve unknown or legacy views");
        }
        Ok(())
    }
    fn require_unowned(&self, sha: &str) -> Result<()> {
        if self.state(sha)?.2 {
            bail!("a hold on previously unindexed bytes protects this shared blob");
        }
        if self.copy_pending(sha)? {
            bail!("unfinished or unindexed shared copy protects this blob");
        }
        let (owners, errors) = self.reconcile_owners(sha, false)?;
        if owners > 0 || !errors.is_empty() {
            bail!("shared ownership changed before pending collection; keep the blob protected");
        }
        Ok(())
    }
    fn recovered_blob(&self, sha: &str, fence: &Fence<'_>) -> Result<(u64, String)> {
        self.recover_blob_state(sha, fence)?
            .context("shared blob disappeared during recovery")
    }
    fn transition_blob(&self, sha: &str, previous: &str, next: &str) -> Result<()> {
        if self.connection()?.execute(
            "UPDATE blobs SET state=?1 WHERE sha256=?2 AND state=?3",
            params![next, sha, previous],
        )? != 1
        {
            return Err(Condition::InputChanged.with_message("shared blob state changed"));
        }
        Ok(())
    }
    fn has_additional_hardlinks(&self, path: &Path) -> Result<bool> {
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            Ok(path.symlink_metadata()?.nlink() > 1)
        }
        #[cfg(not(unix))]
        {
            let _ = path;
            Ok(false)
        }
    }
}
