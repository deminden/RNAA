//! Verified read-only project views over pinned global content.
use super::*;
use crate::{ManifestArtifact, resources::ResourceReservation};
mod io;
#[cfg(test)]
mod tests;

pub const VIEW_MEMORY_BYTES: u64 = 256 * 1024;
pub const VIEW_STAGING_BYTES: u64 = 64 * 1024;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum ViewPolicy {
    PreferClone,
    Copy,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ViewMethod {
    Reflink,
    Copy,
}

impl BlobPublication {
    /// Replace this unpublished output with a verified independent-inode view.
    /// The caller retains its complete publication claim through project commit.
    /// Retained committed generations require the separate maintenance migration.
    pub fn materialize_view(
        &self,
        admission: &ResourceReservation,
        policy: ViewPolicy,
    ) -> Result<ViewMethod> {
        self.db.check_job()?;
        let job = self
            .db
            .job
            .as_ref()
            .context("shared views require a live owned job")?;
        let snapshot = admission.snapshot();
        let root = Path::new(&self.owner.project_db)
            .parent()
            .context("view project has no root")?;
        let target =
            crate::generations::canonical_missing_path(Path::new(&self.owner.artifact_path))?;
        if !target.starts_with(root)
            || snapshot.owner.project_root != root
            || snapshot.requested.cpu_threads < 1
            || snapshot.requested.memory_bytes < VIEW_MEMORY_BYTES
            || job.attempt_id != snapshot.owner.attempt_id
        {
            bail!("shared view requires its project, owning attempt and complete work allowance");
        }
        let disk = snapshot
            .requested
            .disks
            .iter()
            .try_fold(0u64, |sum, disk| -> Result<u64> {
                if target.starts_with(crate::generations::canonical_missing_path(&disk.path)?) {
                    sum.checked_add(disk.bytes)
                        .context("view disk allowance overflow")
                } else {
                    Ok(sum)
                }
            })?;
        if disk
            < self
                .record
                .bytes
                .checked_add(VIEW_STAGING_BYTES)
                .context("view byte promise overflow")?
        {
            bail!("shared view requires its full copy fallback and staging disk allowance");
        }
        let id = self
            .owner
            .generation_id
            .as_ref()
            .context("shared views require an owned managed generation")?;
        let (state,payload,attempt):(String,String,String) = self.db.read(|conn| Ok(conn.query_row(
            "SELECT state,payload_path,attempt_id FROM artifact_generations WHERE project_id=?1 AND generation_id=?2",
            params![self.db.project_id(),id], |row| Ok((self.db.inspection_text(row,0)?,self.db.inspection_text(row,1)?,self.db.inspection_text(row,2)?)))?))?;
        if attempt != job.attempt_id
            || !matches!(state.as_str(), "BUILDING" | "SEALED")
            || !target.starts_with(&payload)
        {
            bail!("committed generation views require explicit maintenance migration");
        }
        if !matches!(&self._project_pin, ProjectExclusion::Reader { .. }) {
            bail!("unpublished view publication requires a reader pin");
        }
        self.replace_view(Path::new(&payload), policy, &|| self.db.check_job())
    }

    pub(crate) fn materialize_retained_view(
        &self,
        policy: ViewPolicy,
        check: &dyn Fn() -> Result<()>,
    ) -> Result<ViewMethod> {
        let ProjectExclusion::Maintenance(guard) = &self._project_pin else {
            bail!("retained views require exclusive maintenance authority");
        };
        self.store.validate_retained_preparation(
            &self.db,
            guard,
            Path::new(&self.owner.artifact_path),
            &self.record.checksum,
            self.record.bytes,
        )?;
        let id = self
            .owner
            .generation_id
            .as_ref()
            .context("retained view generation missing")?;
        let (state,payload):(String,String)=self.db.read(|conn| Ok(conn.query_row(
            "SELECT state,payload_path FROM artifact_generations WHERE generation_id=?1 AND project_id=?2",
            params![id,self.db.project_id()], |row| Ok((self.db.inspection_text(row,0)?,self.db.inspection_text(row,1)?)))?))?;
        if state != "COMMITTED" || !Path::new(&self.owner.artifact_path).starts_with(&payload) {
            bail!("retained views require the original committed payload");
        }
        self.replace_view(Path::new(&payload), policy, check)
    }

    fn replace_view(
        &self,
        payload: &Path,
        policy: ViewPolicy,
        check: &dyn Fn() -> Result<()>,
    ) -> Result<ViewMethod> {
        let source = ManifestArtifact {
            kind: "SHARED_BLOB".into(),
            path: self.record.storage_path.clone(),
            checksum_type: "sha256".into(),
            checksum: self.record.checksum.clone(),
            bytes: self.record.bytes,
        };
        let target = ManifestArtifact {
            path: self.owner.artifact_path.clone(),
            ..source.clone()
        };
        if !target.matches_file_checked(check)? {
            bail!("producer output changed before view publication");
        }
        self.protect_blob(check)?;
        let method = io::materialize(
            &source,
            &target,
            payload.parent().context("generation has no container")?,
            policy,
            check,
        )?;
        self.store.verify_file_checked(
            Path::new(&source.path),
            &source.checksum,
            source.bytes,
            check,
        )?;
        check()?;
        Ok(method)
    }

    /// Harden only verified independent shared content while holding its lock.
    /// Revival must establish this policy before deciding a local view is intact.
    pub(super) fn protect_blob(&self, check: &dyn Fn() -> Result<()>) -> Result<()> {
        let source = &self.record;
        let blob = fs::symlink_metadata(&source.storage_path)?;
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            if blob.nlink() != 1 {
                bail!("shared blob has external hardlinks; verified legacy migration is required");
            }
        }
        self.store.verify_file_checked(
            Path::new(&source.storage_path),
            &source.checksum,
            source.bytes,
            check,
        )?;
        let mut permissions = blob.permissions();
        permissions.set_readonly(true);
        fs::set_permissions(&source.storage_path, permissions)?;
        File::open(&source.storage_path)?.sync_all()?;
        check()?;
        Ok(())
    }
}

impl SharedStore {
    pub(super) fn validate_retained_preparation(
        &self,
        db: &Database,
        guard: &crate::generations::pins::MaintenanceGuard,
        source: &Path,
        sha256: &str,
        bytes: u64,
    ) -> Result<()> {
        guard.validate(db)?;
        let metadata_memory = db
            .inspection_limits
            .context("retained views require scoped metadata reads")?
            .max_json_bytes
            .checked_mul(32)
            .and_then(|n| n.checked_add(64 * 1024 * 1024 + VIEW_MEMORY_BYTES))
            .context("retained metadata memory estimate overflow")?;
        let snapshot = guard.work().snapshot();
        let disk = |target: &Path| -> Result<u64> {
            snapshot.requested.disks.iter().try_fold(0u64, |n, disk| {
                if target.starts_with(crate::generations::canonical_missing_path(&disk.path)?) {
                    n.checked_add(disk.bytes)
                        .context("retained-view disk allowance overflow")
                } else {
                    Ok(n)
                }
            })
        };
        let local = bytes
            .checked_add(VIEW_STAGING_BYTES)
            .context("view staging size overflow")?;
        let shared = bytes
            .checked_add(16 * 1024 * 1024 + 16 * 1024)
            .context("view catalog size overflow")?;
        if snapshot.requested.cpu_threads < 1
            || snapshot.requested.memory_bytes < metadata_memory
            || disk(source)? < local
            || disk(self.root())? < shared
        {
            bail!("retained views require complete local/shared fallback and metadata allowances");
        }
        crate::generations::retained_views::check_intent(db, source, self.root(), sha256, bytes)
    }
}
