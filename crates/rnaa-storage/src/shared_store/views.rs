//! Verified read-only project views over pinned global content.
use super::*;
use crate::{
    ManifestArtifact,
    error::{Condition, tag},
    manifest::digest_cache::FileIdentity,
    resources::{DiskRequest, ResourceReservation, validate_disk_destinations},
};
use std::collections::BTreeMap;
mod io;
#[cfg(test)]
mod tests;

pub const VIEW_MEMORY_BYTES: u64 = 256 * 1024;
pub const VIEW_STAGING_BYTES: u64 = 64 * 1024;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct ViewBudget {
    pub local_bytes: u64,
    pub shared_bytes: u64,
    pub memory_bytes: u64,
}

impl ViewBudget {
    /// Budget every local fallback, one copy per digest and one owner per path.
    pub fn estimate<'a>(
        files: impl IntoIterator<Item = &'a ManifestArtifact>,
        encoded_bytes: u64,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let mut unique = BTreeMap::new();
        let mut local_bytes = 0_u64;
        let mut shared_bytes = 16 * 1024 * 1024_u64;
        for file in files {
            fence.check()?;
            local_bytes = local_bytes
                .checked_add(file.bytes)
                .and_then(|n| n.checked_add(VIEW_STAGING_BYTES))
                .context("local view fallback disk overflow")?;
            let new_blob_bytes = match unique.insert(&file.checksum, file.bytes) {
                None => file.bytes,
                Some(bytes) if bytes == file.bytes => 0,
                Some(_) => bail!("identical view content has inconsistent byte sizes"),
            };
            shared_bytes = shared_bytes
                .checked_add(new_blob_bytes)
                .and_then(|n| n.checked_add(16 * 1024))
                .context("shared view disk overflow")?;
        }
        let memory_bytes = encoded_bytes
            .checked_mul(64)
            .and_then(|n| n.checked_add(VIEW_MEMORY_BYTES))
            .context("view metadata memory overflow")?;
        Ok(Self {
            local_bytes,
            shared_bytes,
            memory_bytes,
        })
    }

    pub fn disk_requests(&self, project: &Path, shared: &Path) -> [DiskRequest; 2] {
        [
            DiskRequest::new(project, self.local_bytes),
            DiskRequest::new(shared, self.shared_bytes),
        ]
    }

    pub fn validate(
        &self,
        db: &Database,
        store: &SharedStore,
        work: &ResourceReservation,
    ) -> Result<()> {
        let snapshot = work.snapshot();
        let root = fs::canonicalize(db.path().parent().context("view project root missing")?)?;
        if snapshot.owner.project_root != root {
            bail!("view allowance belongs to another project");
        }
        if snapshot.requested.cpu_threads < 1 || snapshot.requested.memory_bytes < self.memory_bytes
        {
            return Err(Condition::ResourceRefused
                .with_message("shared views require complete CPU and metadata allowances"));
        }
        validate_disk_destinations(
            &snapshot.requested.disks,
            &self.disk_requests(&root, store.root()),
        )
        .map_err(|error| tag(error, Condition::ResourceRefused))
    }
}

/// Hold the prepared owners until their project transaction and store handoff finish.
pub struct PreparedViews(Vec<BlobPublication>);
impl PreparedViews {
    pub fn new(blobs: Vec<BlobPublication>) -> Self {
        Self(blobs)
    }

    pub fn finish(&self) -> Result<()> {
        self.0.iter().try_for_each(BlobPublication::finish)
    }
}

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

fn view_disk_bytes(disks: &[DiskRequest], target: &Path) -> Result<u64> {
    disks.iter().try_fold(0, |bytes: u64, disk| {
        if target.starts_with(crate::generations::canonical_missing_path(&disk.path)?) {
            bytes
                .checked_add(disk.bytes)
                .context("view disk allowance overflow")
        } else {
            Ok(bytes)
        }
    })
}

impl BlobPublication {
    /// Attach the authenticated owner, materializing a view when capacity is supplied.
    pub fn publish_record(
        &self,
        record: &mut crate::ArtifactRecord,
        admission: Option<&ResourceReservation>,
        fence: &Fence<'_>,
    ) -> Result<Option<ViewMethod>> {
        if record.path != self.owner.artifact_path
            || record.checksum_type != "sha256"
            || record.checksum != self.record.checksum
            || record.bytes != self.record.bytes
        {
            bail!("shared view differs from its publication artifact");
        }
        let method = admission
            .map(|work| self.materialize_view(work, ViewPolicy::PreferClone, fence))
            .transpose()?;
        record.blob_id = Some(self.record.blob_id.clone());
        record.shared_path = Some(self.record.storage_path.clone());
        Ok(method)
    }

    /// Publish an independent view while the owning job retains the work allowance.
    pub fn materialize_view(
        &self,
        admission: &ResourceReservation,
        policy: ViewPolicy,
        fence: &Fence<'_>,
    ) -> Result<ViewMethod> {
        let owned = self.db.ownership_fence(Some(fence));
        let fence = &owned;
        fence.poll()?;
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
        let disk = view_disk_bytes(&snapshot.requested.disks, &target)?;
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
        let (state,payload,attempt):(String,String,String) = self.db.read_row(
            "SELECT state,payload_path,attempt_id FROM artifact_generations WHERE project_id=?1 AND generation_id=?2",
            params![self.db.project_id(),id], |row| Ok((self.db.inspection_text(row,0)?,self.db.inspection_text(row,1)?,self.db.inspection_text(row,2)?)))?;
        if attempt != job.attempt_id
            || !matches!(state.as_str(), "BUILDING" | "SEALED")
            || !target.starts_with(&payload)
        {
            bail!("committed generation views require explicit maintenance migration");
        }
        if !matches!(&self._project_pin, ProjectExclusion::Reader { .. }) {
            bail!("unpublished view publication requires a reader pin");
        }
        let container = Path::new(&payload)
            .parent()
            .context("generation has no container")?;
        self.replace_view(container, policy, fence)
    }

    pub(crate) fn materialize_retained_view(
        &self,
        policy: ViewPolicy,
        fence: &Fence<'_>,
    ) -> Result<ViewMethod> {
        let ProjectExclusion::Maintenance(guard) = &self._project_pin else {
            bail!("retained views require exclusive maintenance authority");
        };
        let descriptor = self.store.validate_retained_preparation(
            &self.db,
            guard,
            Path::new(&self.owner.artifact_path),
            &self.record.checksum,
            self.record.bytes,
        )?;
        if self.owner.generation_id.as_ref() != Some(&descriptor.generation_id) {
            bail!("retained views require the original committed payload");
        }
        let container = Path::new(&descriptor.seal_file.path)
            .parent()
            .context("generation has no container")?;
        self.replace_view(container, policy, fence)
    }

    fn replace_view(
        &self,
        container: &Path,
        policy: ViewPolicy,
        fence: &Fence<'_>,
    ) -> Result<ViewMethod> {
        let source = ManifestArtifact::from_sha256(
            "SHARED_BLOB",
            Path::new(&self.record.storage_path),
            self.record.checksum.clone(),
            self.record.bytes,
        );
        let target = source.at_path(Path::new(&self.owner.artifact_path));
        self.protect_blob(fence, false)?;
        // A fresh blob cloned from the protected project file already shares
        // its extents. Keep both observed inodes instead of cloning it back.
        let keep_source = policy == ViewPolicy::PreferClone && self.reflink_is_current(&target)?;
        let (method, retained_copy) = if keep_source {
            (ViewMethod::Reflink, None)
        } else if self.building_download
            && policy == ViewPolicy::PreferClone
            && let Some(observed) = io::retain_download_copy(&source, &target, fence)?
        {
            (ViewMethod::Copy, Some(observed))
        } else {
            (
                io::materialize(&source, &target, container, policy, fence)?,
                None,
            )
        };
        self.store.verify_file_checked(
            Path::new(&source.path),
            &source.checksum,
            source.bytes,
            fence,
        )?;
        fence.poll()?;
        if keep_source && !self.reflink_is_current(&target)? {
            return Err(Condition::InputChanged
                .with_message("download or its shared clone changed during publication"));
        }
        if let Some(observed) = retained_copy {
            io::verify_retained_download(Path::new(&target.path), &observed)?;
        }
        Ok(method)
    }

    fn reflink_is_current(&self, target: &ManifestArtifact) -> Result<bool> {
        let Some(reflink) = &self.reflink else {
            return Ok(false);
        };
        let local = Path::new(&target.path).symlink_metadata()?;
        let blob = Path::new(&self.record.storage_path).symlink_metadata()?;
        Ok(FileIdentity::of(&local) == Some(reflink.source)
            && FileIdentity::of(&blob) == Some(reflink.blob)
            && local.permissions().readonly()
            && blob.permissions().readonly())
    }

    /// Harden only verified independent shared content while holding its lock.
    /// Revival must establish this policy before deciding a local view is intact.
    pub(super) fn protect_blob(&self, fence: &Fence<'_>, verify_readonly: bool) -> Result<()> {
        let source = &self.record;
        let blob = fs::symlink_metadata(&source.storage_path)?;
        if !blob.is_file() || blob.len() != source.bytes {
            return Err(Condition::InputChanged
                .with_message("shared blob type or size changed before permission hardening"));
        }
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            if blob.nlink() != 1 {
                return Err(crate::error::Condition::InputChanged
                    .with_message("shared blob has external hardlinks; preserve unknown views"));
            }
        }
        if blob.permissions().readonly() && !verify_readonly {
            return fence.poll();
        }
        let path = Path::new(&source.storage_path);
        let (file, verified) =
            self.store
                .open_verified_blob(path, &source.checksum, source.bytes, fence)?;
        fence.check_now()?;
        if !rnaa_runtime::file_identity::same_observation(&blob, &verified) {
            bail!("shared blob changed before permission hardening");
        }
        files::protect_verified_blob(path, &file, &verified)?;
        fence.poll()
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
    ) -> Result<crate::generations::retained_views::catalog::Descriptor> {
        guard.validate(db)?;
        let json_bytes = db
            .inspection_limits
            .context("retained views require scoped metadata reads")?
            .max_json_bytes;
        let metadata_memory = crate::generations::GenerationMetadataPlan::memory_for_json(
            json_bytes,
            crate::generations::retained_views::METADATA_MEMORY_FACTOR,
        )?
        .checked_add(VIEW_MEMORY_BYTES)
        .context("retained metadata memory estimate overflow")?;
        let snapshot = guard.work().snapshot();
        let local = bytes
            .checked_add(VIEW_STAGING_BYTES)
            .context("view staging size overflow")?;
        let shared = bytes
            .checked_add(16 * 1024 * 1024 + 16 * 1024)
            .context("view catalog size overflow")?;
        if snapshot.requested.cpu_threads < 1
            || snapshot.requested.memory_bytes < metadata_memory
            || view_disk_bytes(&snapshot.requested.disks, source)? < local
            || view_disk_bytes(&snapshot.requested.disks, self.root())? < shared
        {
            bail!("retained views require complete local/shared fallback and metadata allowances");
        }
        crate::generations::retained_views::check_intent(db, source, self.root(), sha256, bytes)
    }
}
