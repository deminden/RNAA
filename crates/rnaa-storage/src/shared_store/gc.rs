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

#[derive(Debug)]
pub(super) struct BlobRow {
    pub(super) bytes: u64,
    pub(super) state: String,
    legacy_hold: bool,
    purge_after_ms: Option<i64>,
}

impl BlobRow {
    pub(super) fn read(connection: &Connection, sha256: &str) -> Result<Option<Self>> {
        connection.query_optional_cached(
            "SELECT bytes,state,legacy_hold,purge_after_ms FROM blobs WHERE sha256=?1",
            [sha256],
            |row| {
                Ok(Self {
                    bytes: read_u64(row, 0)?,
                    state: row.get(1)?,
                    legacy_hold: row.get(2)?,
                    purge_after_ms: row.get(3)?,
                })
            },
        )
    }
}

impl SharedStore {
    /// The blob lock remains held throughout each filesystem transition. Durable
    /// intent precedes rename/unlink; retries complete the same operation.
    pub(super) fn recover_blob_state(
        &self,
        connection: &Connection,
        sha256: &str,
        fence: &Fence<'_>,
    ) -> Result<Option<BlobRow>> {
        let Some(mut blob) = BlobRow::read(connection, sha256)? else {
            return Ok(None);
        };
        let state = blob.state.as_str();
        if matches!(state, "LIVE" | "TRASHED" | "DELETED") {
            return Ok(Some(blob));
        }
        if matches!(state, "TRASHING" | "DELETING") {
            self.require_unowned(connection, sha256, &blob)?;
        }
        let bytes = blob.bytes;
        let live = self.blob_path(sha256)?;
        let trash = self.trash_path(sha256)?;
        let completed = match state {
            "TRASHING" | "RESTORING" => {
                let trashing = state == "TRASHING";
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
                completed
            }
            "DELETING" => {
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
                "DELETED"
            }
            _ => bail!("invalid shared blob state"),
        };
        fence.check_now()?;
        Self::transition_blob(connection, sha256, state, completed)?;
        blob.state = completed.into();
        Ok(Some(blob))
    }
    pub fn restore(&self, sha256: &str) -> Result<()> {
        let _lock = self.lock(sha256, false)?.ok_or_else(|| {
            Condition::ResourceRefused.with_message("shared blob is busy; retry restore")
        })?;
        let fence = &Fence::never();
        let connection = self.connection()?;
        let blob = self.recovered_blob(&connection, sha256, fence)?;
        match blob.state.as_str() {
            "LIVE" => self.verify_file_checked(&self.blob_path(sha256)?, sha256, blob.bytes, fence),
            "TRASHED" => self.restore_retained(&connection, sha256, blob.bytes, fence),
            _ => bail!("only a retained trash blob can be restored"),
        }
    }
    pub(super) fn restore_retained(
        &self,
        connection: &Connection,
        sha256: &str,
        bytes: u64,
        fence: &Fence<'_>,
    ) -> Result<()> {
        self.verify_file_checked(&self.trash_path(sha256)?, sha256, bytes, fence)?;
        fence.check_now()?;
        Self::transition_blob(connection, sha256, "TRASHED", "RESTORING")?;
        self.recovered_blob(connection, sha256, fence).map(|_| ())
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
                sha256: status.sha256,
                bytes: status.bytes,
                state: status.state,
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
        let connection = self.connection()?;
        if self.copy_pending(&connection, sha256)? {
            entry.action = "held_copy".into();
            entry
                .diagnostics
                .push("unfinished or unindexed shared copy must be preserved".into());
            return Ok(());
        }
        let mut blob = BlobRow::read(&connection, sha256)?.context("shared blob disappeared")?;
        entry.legacy_hold = blob.legacy_hold;
        if blob.legacy_hold {
            entry.action = "held_legacy".into();
            return Ok(());
        }
        if options.apply && matches!(blob.state.as_str(), "TRASHING" | "RESTORING" | "DELETING") {
            blob = self.recovered_blob(&connection, sha256, fence)?;
        }
        entry.state = blob.state.clone();
        let (owners, errors) =
            self.reconcile_owners(&connection, sha256, blob.bytes, options.apply)?;
        entry.owners = owners;
        entry.diagnostics = errors;
        if options.apply {
            // Exclusive acquisition proves all durable reader rows are stale.
            connection.execute("DELETE FROM pins WHERE sha256=?1", [sha256])?;
        }
        if owners > 0 {
            entry.action = "held_owned".into();
            return Ok(());
        }
        let path = if blob.state == "TRASHED" {
            self.trash_path(sha256)?
        } else {
            self.blob_path(sha256)?
        };
        let present = path.try_exists()?;
        if present && self.has_additional_hardlinks(&path)? {
            entry.action = "held_external_links".into();
            return Ok(());
        }
        if blob.state == "TRASHED" || (blob.state == "LIVE" && present) {
            self.verify_file_checked(&path, sha256, blob.bytes, fence)?;
        }
        let (action, next) = match blob.state.as_str() {
            "LIVE" if present => ("trash", Some("TRASHING")),
            "LIVE" => ("retire_empty", Some("DELETED")),
            "TRASHED" => {
                let expired = blob
                    .purge_after_ms
                    .context("trash blob has no retention deadline")?
                    <= now_ms()?;
                if options.purge_expired && expired {
                    ("purge", Some("DELETING"))
                } else {
                    ("held_trash_window", None)
                }
            }
            "DELETED" => ("already_deleted", None),
            _ => ("resume_pending", None),
        };
        entry.action = action.into();
        if let Some(next) = next.filter(|_| options.apply) {
            if next == "TRASHING" {
                let now = now_ms()?;
                let expiry = trash_deadline_ms(now, options.trash_days)?;
                // Check ownership and record the intent in the same statement.
                if connection.execute_cached(
                    "UPDATE blobs SET state='TRASHING',trashed_at_ms=?1,purge_after_ms=?2
                     WHERE sha256=?3 AND state='LIVE'
                     AND NOT EXISTS(SELECT 1 FROM owners WHERE sha256=?3)
                     AND NOT EXISTS(SELECT 1 FROM pins WHERE sha256=?3)",
                    params![now, expiry, sha256],
                )? != 1
                {
                    return Err(Condition::InputChanged
                        .with_message("shared blob state or ownership changed before collection"));
                }
            } else {
                Self::transition_blob(&connection, sha256, &blob.state, next)?;
            }
            entry.state = if next == "DELETED" {
                next.to_owned()
            } else {
                self.recovered_blob(&connection, sha256, fence)?.state
            };
        }
        Ok(())
    }
    fn require_unlinked_blob(&self, path: &Path) -> Result<()> {
        if self.has_additional_hardlinks(path)? {
            bail!("shared blob has additional hardlinks; preserve unknown or legacy views");
        }
        Ok(())
    }
    fn require_unowned(&self, connection: &Connection, sha: &str, blob: &BlobRow) -> Result<()> {
        if blob.legacy_hold {
            bail!("a hold on previously unindexed bytes protects this shared blob");
        }
        if self.copy_pending(connection, sha)? {
            bail!("unfinished or unindexed shared copy protects this blob");
        }
        let (owners, errors) = self.reconcile_owners(connection, sha, blob.bytes, false)?;
        if owners > 0 || !errors.is_empty() {
            bail!("shared ownership changed before pending collection; keep the blob protected");
        }
        Ok(())
    }
    fn recovered_blob(
        &self,
        connection: &Connection,
        sha: &str,
        fence: &Fence<'_>,
    ) -> Result<BlobRow> {
        self.recover_blob_state(connection, sha, fence)?
            .context("shared blob disappeared during recovery")
    }
    fn transition_blob(
        connection: &Connection,
        sha: &str,
        previous: &str,
        next: &str,
    ) -> Result<()> {
        if connection.execute_cached(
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
