//! A verified incoming owner may revive content, never delete an unknown copy.
//! The caller holds the blob lock and admitted exclusive project maintenance.
use super::*;
use crate::generations::retained_views::{catalog, metadata_limit};

impl SharedStore {
    pub(super) fn revive_retained_blob(
        &self,
        db: &Database,
        source: &Path,
        sha256: &str,
        bytes: u64,
        check: &dyn Fn() -> Result<()>,
    ) -> Result<()> {
        let generation = ownership::source_generation(db, source)?
            .context("retained publication lost its managed generation")?;
        let owner = ownership::Owner::incoming(
            db,
            source,
            sha256,
            Some(generation),
            ownership::Authority::Artifact,
        )?;
        self.revive_for_owner(source, bytes, &owner, check)
    }
    pub(super) fn revive_for_owner(
        &self,
        source: &Path,
        bytes: u64,
        owner: &ownership::Owner,
        check: &dyn Fn() -> Result<()>,
    ) -> Result<()> {
        let sha256 = owner.sha256.as_str();
        // Source authority was frozen before admission. Recheck after acquiring
        // the blob lock; do not grant ownership to newly observed source bytes.
        self.verify_file_checked(source, sha256, bytes, check)?;
        let existing: Option<(u64, String)> = self
            .connection()?
            .query_row(
                "SELECT bytes,state FROM blobs WHERE sha256=?1",
                [sha256],
                |row| Ok((read_u64(row, 0)?, row.get(1)?)),
            )
            .optional()?;
        if let Some((size, state)) = &existing
            && (*size != bytes
                || !matches!(
                    state.as_str(),
                    "LIVE" | "TRASHING" | "TRASHED" | "RESTORING" | "DELETING" | "DELETED"
                ))
        {
            bail!("shared catalog differs from the retained publication");
        }
        let live = self.blob_path(sha256)?;
        let trash = self.trash_path(sha256)?;
        let has_live = live.try_exists()?;
        let has_trash = trash.try_exists()?;
        if has_trash && (has_live || existing.is_none()) {
            bail!("ambiguous or unindexed shared trash; preserve all copies for diagnosis");
        }
        for path in [&live, &trash].into_iter().filter(|p| p.exists()) {
            self.verify_file_checked(path, sha256, bytes, check)?;
            #[cfg(unix)]
            {
                use std::os::unix::fs::MetadataExt;
                if path.symlink_metadata()?.nlink() != 1
                    && !self.recoverable_copy_pair(path, sha256, bytes, check)?
                {
                    bail!("shared blob has external hardlinks; preserve unknown views");
                }
            }
        }
        check()?;
        // No project SQL executes inside a global catalog write transaction.
        // Durable incoming ownership precedes resurrection of any shared bytes.
        let mut connection = self.connection()?;
        let tx = connection.transaction_with_behavior(TransactionBehavior::Immediate)?;
        tx.execute("INSERT INTO blobs(sha256,bytes,state,legacy_hold,created_at) VALUES (?1,?2,'LIVE',?3,?4) ON CONFLICT DO NOTHING",
            params![sha256,i64::try_from(bytes)?,existing.is_none() && has_live,now_rfc3339()])?;
        ownership::reserve_owner(&tx, owner)?;
        tx.execute(
            "UPDATE blobs SET state='LIVE',trashed_at_ms=NULL,purge_after_ms=NULL WHERE sha256=?1",
            [sha256],
        )?;
        tx.commit()?;
        check()?;
        if has_trash {
            self.move_file(&trash, &live)?;
            self.verify_file_checked(&live, sha256, bytes, check)?;
        }
        // If neither copy exists, prepare_locked copies the unchanged source
        // under the already reserved fallback allowance and PREPARED owner.
        Ok(())
    }
}

impl BlobPublication {
    pub(crate) fn finish_retained(&self) -> Result<()> {
        let ProjectExclusion::Maintenance(guard) = &self._project_pin else {
            bail!("retained publication requires exclusive maintenance authority");
        };
        guard.validate(&self.db)?;
        let generation = self
            .owner
            .generation_id
            .as_ref()
            .context("retained publication lost its generation")?;
        let association = self
            .db
            .read(|conn| {
                catalog::load_bounded(
                    conn,
                    self.db.path(),
                    self.db.project_id(),
                    generation,
                    &self.owner.artifact_path,
                    metadata_limit(&self.db)?,
                )
            })?
            .context("retained publication association disappeared")?;
        if association.state != "COMMITTED"
            || association.descriptor.file.checksum != self.record.checksum
            || association.descriptor.file.bytes != self.record.bytes
            || association.descriptor.shared_root != self.store.root()
        {
            bail!("retained publication is not committed in its original project");
        }
        self.mark_committed(Some(generation.clone()))
    }
}
