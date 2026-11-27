//! A verified incoming owner may revive content, never delete an unknown copy.
//! The caller holds the blob lock and admitted exclusive project maintenance.
use super::*;
use crate::generations::retained_views::{catalog, metadata_limit};

impl SharedStore {
    pub(super) fn revive_for_owner(
        &self,
        source: &Path,
        bytes: u64,
        owner: &ownership::Owner,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let sha256 = owner.sha256.as_str();
        // Source authority was frozen before admission. Recheck after acquiring
        // the blob lock; do not grant ownership to newly observed source bytes.
        self.verify_file_checked(source, sha256, bytes, fence)?;
        let existing = self.existing_blob(sha256)?;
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
            return Err(crate::error::Condition::InputChanged.with_message(
                "ambiguous or unindexed shared trash; preserve all copies for diagnosis",
            ));
        }
        for path in [&live, &trash].into_iter().filter(|p| p.exists()) {
            self.verify_file_checked(path, sha256, bytes, fence)?;
            #[cfg(unix)]
            {
                use std::os::unix::fs::MetadataExt;
                if path.symlink_metadata()?.nlink() != 1
                    && !self.recoverable_copy_pair(path, sha256, bytes, fence)?
                {
                    bail!("shared blob has external hardlinks; preserve unknown views");
                }
            }
        }
        fence.check_now()?;
        // No project SQL executes inside a global catalog write transaction.
        // Durable incoming ownership precedes resurrection of any shared bytes.
        self.reserve_blob_owner(owner, bytes, existing.is_none().then_some(has_live), true)?;
        fence.check_now()?;
        if has_trash {
            self.move_file(&trash, &live)?;
            self.verify_file_checked(&live, sha256, bytes, fence)?;
        }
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
                    Some(generation),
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
