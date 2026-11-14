//! A separate private brand authorizes only an exact recorded derived namespace.
use super::*;
use crate::generations::representations::sharing::{self, Authority};

impl SharedStore {
    pub(crate) fn try_prepare_representation(
        &self,
        db: &Database,
        authority: Authority,
        check: &dyn Fn() -> Result<()>,
    ) -> Result<Option<BlobPublication>> {
        authority.validate(db, self)?;
        let authority = std::sync::Arc::new(authority);
        let source = authority.source().clone();
        check()?;
        let Some(lock) = self.lock(&source.checksum, false)? else {
            return Ok(None);
        };
        authority.validate(db, self)?;
        let owner = ownership::Owner::incoming(
            db,
            Path::new(&source.path),
            &source.checksum,
            Some(authority.generation().into()),
            ownership::Authority::Representation(authority.digest().into()),
        )?;
        // The incoming authenticated owner cancels collection without consulting
        // unavailable foreign projects. Its durable intent already roots ancestry.
        let checked = || {
            check()?;
            authority.validate_locations(db, self)
        };
        self.revive_for_owner(Path::new(&source.path), source.bytes, &owner, &checked)?;
        let publication = self.prepare_locked(
            db,
            Path::new(&source.path),
            &source.checksum,
            source.bytes,
            PublicationExclusion {
                blob: std::sync::Arc::new(lock),
                project: ProjectExclusion::Representation(authority.clone()),
            },
            &checked,
        )?;
        publication.protect_blob(&checked)?;
        Ok(Some(publication))
    }
    pub(crate) fn representation_blob_available(&self, sha: &str) -> Result<bool> {
        Ok(self.lock(sha, false)?.is_some())
    }
    pub(crate) fn representation_data_directory(&self, sha: &str) -> Result<PathBuf> {
        let target = self.blob_path(sha)?;
        crate::generations::canonical_missing_path(
            target
                .parent()
                .context("derived shared blob parent missing")?,
        )
    }
    pub(super) fn prove_representation_owner(
        &self,
        conn: &Connection,
        owner: &ownership::Owner,
        bytes: u64,
        digest: &str,
    ) -> Result<ownership::Proof> {
        let claim = sharing::OwnershipClaim {
            database: Path::new(&owner.project_db),
            project: &owner.project_id,
            artifact: &owner.artifact_path,
            generation: owner.generation_id.as_deref(),
            descriptor_sha256: digest,
            blob_sha256: &owner.sha256,
            bytes,
            shared_root: self.root(),
            committed: owner.state == "COMMITTED",
        };
        Ok(match sharing::prove_ownership(conn, &claim)? {
            sharing::OwnershipProof::Present => {
                ownership::Proof::Present(owner.generation_id.clone())
            }
            sharing::OwnershipProof::Pending => ownership::Proof::Pending,
            sharing::OwnershipProof::Purged => ownership::Proof::Absent,
        })
    }
}
impl BlobPublication {
    pub(crate) fn finish_representation(&self) -> Result<()> {
        let ProjectExclusion::Representation(authority) = &self._project_pin else {
            bail!("derived publication requires its own scoped finalizer");
        };
        authority.validate_committed(&self.db, &self.store)?;
        self.mark_committed(Some(authority.generation().into()))
    }
}
