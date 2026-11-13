//! Admit complete clone/copy fallbacks and retain every blob owner through commit.
use anyhow::{Context, Result, bail};
use rnaa_core::{
    ArtifactRecord, Database, ManifestArtifact,
    resources::ResourceReservation,
    shared_store::{
        BlobPublication, SharedStore, VIEW_MEMORY_BYTES, VIEW_STAGING_BYTES, ViewPolicy,
    },
    util::serialize_json_checked,
};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, path::PathBuf};

#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub(super) struct Plan {
    pub local_bytes: u64,
    pub shared_bytes: u64,
    pub memory_bytes: u64,
    fingerprint: String,
}
impl Plan {
    pub fn capture(paths: &[PathBuf], db: &Database) -> Result<Self> {
        let files = witnesses(paths, db)?;
        let encoded = serialize_json_checked(&files, Some(16 * 1024 * 1024), &|| db.check_job())?;
        let mut unique = BTreeMap::new();
        let mut local_bytes = 0u64;
        for file in &files {
            local_bytes = local_bytes
                .checked_add(file.bytes)
                .and_then(|n| n.checked_add(VIEW_STAGING_BYTES))
                .context("analysis view fallback disk overflow")?;
            if let Some(bytes) = unique.insert(&file.checksum, file.bytes)
                && bytes != file.bytes
            {
                bail!("identical analysis content has inconsistent byte sizes");
            }
        }
        let owner_bytes = (files.len() as u64)
            .checked_mul(16 * 1024)
            .and_then(|n| n.checked_add(16 * 1024 * 1024))
            .context("analysis shared ownership disk overflow")?;
        let shared_bytes = unique.values().try_fold(owner_bytes, |n, bytes| {
            n.checked_add(*bytes)
                .context("analysis shared payload and catalog disk overflow")
        })?;
        Ok(Self {
            local_bytes,
            shared_bytes,
            memory_bytes: (encoded.len() as u64)
                .checked_mul(64)
                .and_then(|n| n.checked_add(VIEW_MEMORY_BYTES))
                .context("analysis view metadata memory overflow")?,
            fingerprint: hex::encode(Sha256::digest(&encoded)),
        })
    }
}
fn witnesses(paths: &[PathBuf], db: &Database) -> Result<Vec<ManifestArtifact>> {
    if paths.len() > 4096 {
        bail!("analysis views exceed the admitted output count");
    }
    let mut files = BTreeMap::new();
    for path in paths {
        db.check_job()?;
        let file = ManifestArtifact::snapshot_checked("ANALYSIS_VIEW", path, || db.check_job())?;
        if files.insert(path, file).is_some() {
            bail!("duplicate analysis view path");
        }
    }
    Ok(files.into_values().collect())
}

pub(super) struct Prepared {
    blobs: Vec<BlobPublication>,
}
impl Prepared {
    pub fn prepare(
        plan: &Plan,
        paths: &[PathBuf],
        db: &Database,
        store: &SharedStore,
        admission: &ResourceReservation,
        records: &mut [ArtifactRecord],
    ) -> Result<Self> {
        if &Plan::capture(paths, db)? != plan {
            bail!("analysis view payloads changed after publication admission");
        }
        let snapshot = admission.snapshot();
        let root = std::fs::canonicalize(
            db.path()
                .parent()
                .context("analysis view project root missing")?,
        )?;
        let disk_bytes = |target: &std::path::Path| -> Result<u64> {
            snapshot.requested.disks.iter().try_fold(0u64, |n, disk| {
                if target.starts_with(std::fs::canonicalize(&disk.path)?) {
                    n.checked_add(disk.bytes)
                        .context("analysis view disk allowance overflow")
                } else {
                    Ok(n)
                }
            })
        };
        if snapshot.owner.project_root != root
            || snapshot.requested.cpu_threads < 1
            || snapshot.requested.memory_bytes < plan.memory_bytes
            || disk_bytes(&root)? < plan.local_bytes
            || disk_bytes(store.root())? < plan.shared_bytes
        {
            bail!("analysis views require complete local/shared copy and metadata allowances");
        }
        let mut files = witnesses(paths, db)?;
        // Every publisher takes distinct blobs in the same global order. Equal
        // payloads share one exclusion, with a separate durable owner per path.
        files.sort_by(|a, b| (&a.checksum, &a.path).cmp(&(&b.checksum, &b.path)));
        for file in &files {
            let record = records
                .iter()
                .find(|r| r.path == file.path)
                .context("analysis view has no publication artifact")?;
            if record.checksum_type != "sha256"
                || record.checksum != file.checksum
                || record.bytes != file.bytes
            {
                bail!("analysis view differs from its prepared artifact");
            }
        }
        let mut blobs: Vec<BlobPublication> = Vec::new();
        let mut methods = BTreeMap::new();
        for file in &files {
            let blob = if let Some(previous) = blobs
                .last()
                .filter(|p| p.record().checksum == file.checksum)
            {
                previous.prepare_alias(std::path::Path::new(&file.path))?
            } else {
                store.prepare(
                    db,
                    std::path::Path::new(&file.path),
                    &file.checksum,
                    file.bytes,
                )?
            };
            let method = blob.materialize_view(admission, ViewPolicy::PreferClone)?;
            let record = records
                .iter_mut()
                .find(|r| r.path == file.path)
                .context("analysis view artifact disappeared")?;
            record.blob_id = Some(blob.record().blob_id.clone());
            record.shared_path = Some(blob.record().storage_path.clone());
            methods.insert(&file.path, method);
            blobs.push(blob);
        }
        db.append_event(
            admission.snapshot().owner.stage.as_str(),
            None,
            "analysis shared views prepared",
            serde_json::json!({"methods":methods,"files":files.len(),"model":"analysis-views-v1"}),
        )?;
        Ok(Self { blobs })
    }
    pub fn register(&self, db: &Database) -> Result<()> {
        for blob in &self.blobs {
            db.record_shared_blob(blob.record())?;
        }
        Ok(())
    }
    pub fn finish(&self) -> Result<()> {
        for blob in &self.blobs {
            blob.finish()?;
        }
        Ok(())
    }
}
