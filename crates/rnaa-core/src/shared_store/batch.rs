//! Nonblocking complete blob exclusion before any incoming owner or payload byte.
use super::*;
use crate::ManifestArtifact;
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

impl SharedStore {
    /// `None` means project/blob exclusion is busy; no incoming owner or payload
    /// was created. Release full work and decoded metadata before waiting.
    pub fn try_prepare_checked(
        &self,
        db: &Database,
        source: &Path,
        sha256: &str,
        bytes: u64,
        external_check: &dyn Fn() -> Result<()>,
    ) -> Result<Option<BlobPublication>> {
        let file = ManifestArtifact {
            kind: "SHARED_PAYLOAD".into(),
            path: source
                .to_str()
                .context("shared publication source path is not UTF-8")?
                .to_owned(),
            checksum_type: "sha256".into(),
            checksum: sha256.into(),
            bytes,
        };
        self.try_prepare_batch_checked(db, &[file], external_check)?
            .map(|mut batch| {
                batch
                    .pop()
                    .context("shared publication missing from singleton batch")
            })
            .transpose()
    }

    /// Returns publications in input order. Distinct blobs are locked in digest
    /// order, with one shared exclusion and separate durable owners for aliases.
    /// A busy last blob cannot cause earlier owners/copies to be published. Once
    /// complete exclusion is acquired, errors preserve durable owned copy intents.
    pub fn try_prepare_batch_checked(
        &self,
        db: &Database,
        inputs: &[ManifestArtifact],
        external_check: &dyn Fn() -> Result<()>,
    ) -> Result<Option<Vec<BlobPublication>>> {
        let check = || {
            db.check_job()?;
            external_check()
        };
        check()?;
        if inputs.is_empty() || inputs.len() > 4096 {
            bail!("shared publication requires 1..=4096 explicit payloads");
        }
        let mut unique = BTreeMap::new();
        let mut paths = BTreeSet::new();
        for input in inputs {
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
        let Some(project) =
            crate::generations::GenerationStorePin::try_acquire_read_only(db.path())?
        else {
            return Ok(None);
        };
        let mut locks = BTreeMap::new();
        for sha in unique.keys() {
            check()?;
            let Some(lock) = self.lock(sha, false)? else {
                return Ok(None);
            };
            locks.insert(*sha, Arc::new(lock));
        }
        let mut result = Vec::with_capacity(inputs.len());
        for input in inputs {
            check()?;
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
                    &check,
                )?,
            );
        }
        Ok(Some(result))
    }
}
