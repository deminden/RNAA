//! Acquire every distinct blob before replacing any payload file.
use super::*;
use rnaa_core::shared_store::{BlobPublication, VIEW_MEMORY_BYTES, VIEW_STAGING_BYTES, ViewPolicy};

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
struct Source {
    file: ManifestArtifact,
    identity: locations::Identity,
}
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub(crate) struct Views {
    files: Vec<Source>,
    group: OutputGroup,
    pub local_bytes: u64,
    pub shared_bytes: u64,
    pub memory_bytes: u64,
}
impl Views {
    #[cfg(test)]
    pub fn capture(
        outputs: &[(ArtifactKind, PathBuf)],
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        Self::capture_for(OutputGroup::Refs, outputs, check)
    }
    pub fn is_empty(&self) -> bool {
        self.files.is_empty()
    }
    pub fn capture_for(
        group: OutputGroup,
        outputs: &[(ArtifactKind, PathBuf)],
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        let contract = Contract::new(group)?;
        contract.validate_outputs(outputs)?;
        let mut files = Vec::new();
        let mut unique = BTreeMap::new();
        let mut local_bytes = 0_u64;
        for (kind, path) in outputs.iter().filter(|(kind, _)| contract.shares(*kind)) {
            let identity = locations::Identity::capture(path, false)?;
            let file = ManifestArtifact::snapshot_checked(kind.as_str(), path, check)?;
            if locations::Identity::capture(path, false)? != identity {
                bail!("payload replaced during view planning");
            }
            if file.bytes == 0 && group == OutputGroup::Preprocess {
                continue;
            }
            local_bytes = local_bytes
                .checked_add(file.bytes)
                .and_then(|n| n.checked_add(VIEW_STAGING_BYTES))
                .context("payload view local disk overflow")?;
            if unique
                .insert(file.checksum.clone(), file.bytes)
                .is_some_and(|old| old != file.bytes)
            {
                bail!("identical payload content has inconsistent sizes");
            }
            files.push(Source { file, identity });
        }
        files.sort_by(|a, b| {
            (&a.file.checksum, &a.file.path).cmp(&(&b.file.checksum, &b.file.path))
        });
        let encoded = serde_json::to_vec(&files)?.len() as u64;
        let shared_bytes = unique.values().try_fold(
            16 * 1024 * 1024 + files.len() as u64 * 16 * 1024_u64,
            |n, bytes| {
                n.checked_add(*bytes)
                    .context("payload view shared disk overflow")
            },
        )?;
        Ok(Self {
            files,
            group,
            local_bytes,
            shared_bytes,
            memory_bytes: encoded
                .checked_mul(64)
                .and_then(|n| n.checked_add(VIEW_MEMORY_BYTES))
                .context("payload view metadata overflow")?,
        })
    }
    fn validate_files(&self, check: &impl Fn() -> Result<()>) -> Result<()> {
        for source in &self.files {
            check()?;
            if locations::Identity::capture(Path::new(&source.file.path), false)? != source.identity
                || !source.file.matches_file_checked(check)?
            {
                bail!("payload view input changed after planning");
            }
        }
        Ok(())
    }
    /// Busy drops all exclusions. No local file has been replaced at that point.
    pub fn prepare(
        &self,
        db: &Database,
        store: &SharedStore,
        work: &ResourceReservation,
        records: &mut [ArtifactRecord],
        check: &impl Fn() -> Result<()>,
        before_lock: &impl Fn() -> Result<()>,
    ) -> Result<Option<PreparedViews>> {
        let snapshot = work.snapshot();
        if snapshot.owner.project_root
            != fs::canonicalize(db.path().parent().context("payload project root missing")?)?
            || snapshot.requested.cpu_threads < 1
            || snapshot.requested.memory_bytes < self.memory_bytes
        {
            bail!("payload views require complete owned CPU/metadata allowance");
        }
        rnaa_core::resources::validate_disk_destinations(
            &snapshot.requested.disks,
            &[
                DiskRequest {
                    path: snapshot.owner.project_root.clone(),
                    bytes: self.local_bytes,
                },
                DiskRequest {
                    path: store.root().into(),
                    bytes: self.shared_bytes,
                },
            ],
        )?;
        self.validate_files(check)?;
        let files = self
            .files
            .iter()
            .map(|source| source.file.clone())
            .collect::<Vec<_>>();
        before_lock()?;
        let Some(blobs) = store.try_prepare_batch_checked(db, &files, check)? else {
            return Ok(None);
        };
        self.validate_files(check)?;
        let mut methods = BTreeMap::new();
        for (source, blob) in self.files.iter().zip(&blobs) {
            let file = &source.file;
            let record = records
                .iter_mut()
                .find(|r| r.path == file.path)
                .context("payload view registration missing")?;
            if record.kind.as_str() != file.kind
                || record.bytes != file.bytes
                || record.checksum_type != file.checksum_type
                || record.checksum != file.checksum
            {
                bail!("payload view registration differs from produced bytes");
            }
            if locations::Identity::capture(Path::new(&file.path), false)? != source.identity {
                bail!("payload view source replaced before publication");
            }
            let method = blob.materialize_view(work, ViewPolicy::PreferClone)?;
            check()?;
            record.blob_id = Some(blob.record().blob_id.clone());
            record.shared_path = Some(blob.record().storage_path.clone());
            methods.insert(&file.path, method);
        }
        let contract = Contract::new(self.group)?;
        db.append_event(
            contract.stage(),
            snapshot.owner.run_accession.as_deref(),
            contract.view_message(),
            json!({"model":contract.view_model(),"files":self.files.len(),"methods":methods}),
        )?;
        Ok(Some(PreparedViews { blobs }))
    }
}
pub(crate) struct PreparedViews {
    blobs: Vec<BlobPublication>,
}
impl PreparedViews {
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
