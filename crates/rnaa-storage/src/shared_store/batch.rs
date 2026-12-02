//! Nonblocking complete blob exclusion before any incoming owner or payload byte.
use super::*;
use crate::ManifestArtifact;
use crate::generations::GenerationStorePin;
use std::{
    borrow::Borrow,
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

impl SharedStore {
    /// Acquire the complete batch under one project pin before creating owners.
    pub fn prepare_batch_checked(
        &self,
        db: &Database,
        inputs: &[ManifestArtifact],
        fence: &Fence<'_>,
    ) -> Result<Vec<BlobPublication>> {
        let fence = db.ownership_fence(Some(fence));
        self.prepare_batch(db, inputs, &fence, true)?
            .context("blocking shared publication failed to acquire its batch")
    }

    /// Try every exclusion before creating an incoming owner or copying bytes.
    /// Distinct blobs are locked in digest order. Owners follow the input order.
    pub fn try_prepare_batch(
        &self,
        db: &Database,
        inputs: &[impl Borrow<ManifestArtifact>],
        fence: &Fence<'_>,
    ) -> Result<Option<Vec<BlobPublication>>> {
        let fence = db.ownership_fence(Some(fence));
        self.prepare_batch(db, inputs, &fence, false)
    }

    fn prepare_batch(
        &self,
        db: &Database,
        inputs: &[impl Borrow<ManifestArtifact>],
        fence: &Fence<'_>,
        wait: bool,
    ) -> Result<Option<Vec<BlobPublication>>> {
        fence.poll()?;
        if inputs.is_empty() || inputs.len() > 4096 {
            bail!("shared publication requires 1..=4096 explicit payloads");
        }
        let mut unique = BTreeMap::new();
        let mut paths = BTreeSet::new();
        for input in inputs.iter().map(Borrow::borrow) {
            files::validate_hash(&input.checksum)?;
            if input.checksum_type != "sha256"
                || input.path.len() > 16 * 1024
                || !paths.insert(&input.path)
            {
                bail!("invalid or duplicate shared publication input");
            }
            if unique
                .insert(input.checksum.as_str(), input.bytes)
                .is_some_and(|bytes| bytes != input.bytes)
            {
                bail!("shared batch has inconsistent identical content sizes");
            }
        }
        let project = if wait {
            Some(GenerationStorePin::acquire(db.path(), fence)?)
        } else {
            GenerationStorePin::try_acquire(db.path())?
        };
        let Some(project) = project else {
            return Ok(None);
        };
        let mut locks = BTreeMap::new();
        for sha in unique.keys() {
            fence.poll()?;
            let lock = if wait {
                Some(self.wait_for_blob(sha, fence, "publication")?)
            } else {
                self.lock(sha, false)?
            };
            let Some(lock) = lock else {
                return Ok(None);
            };
            locks.insert(*sha, Arc::new(lock));
        }
        let mut result = Vec::with_capacity(inputs.len());
        for input in inputs.iter().map(Borrow::borrow) {
            fence.poll()?;
            result.push(
                self.prepare_locked(
                    db,
                    Path::new(&input.path),
                    &input.checksum,
                    input.bytes,
                    PublicationExclusion {
                        blob: locks
                            .get(input.checksum.as_str())
                            .context("shared batch lock missing")?
                            .clone(),
                        project: ProjectExclusion::Reader {
                            _pin: project.clone(),
                        },
                    },
                    fence,
                )?,
            );
        }
        Ok(Some(result))
    }
}
