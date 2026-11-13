//! Release decoded foreign proof before waiting for the next combined allowance.
use super::*;
use crate::{generations::GenerationHead, resources::ReservationOwner};
use std::sync::Arc;

/// A bounded source identity and maintenance pin, without decoded proof or a
/// resource claim. Resume only after atomically admitting metadata_request() and
/// the next phase's complete CPU/memory/disk request. Keep that phase's claim
/// through revalidation and all decoded source use.
pub struct SuspendedSharedResult {
    source: Database,
    head: GenerationHead,
    evidence: String,
    memory_bytes: u64,
    max_json_bytes: u64,
    pool_root: PathBuf,
    owner_sha256: String,
    mapping_identity: String,
    _pin: Arc<GenerationStorePin>,
}
fn owner_digest(owner: &ReservationOwner, check: &impl Fn() -> Result<()>) -> Result<String> {
    // Phase names can change between inspection/copy/publication; the owning
    // project, exact attempt and run cannot. Hash borrowed fields without clones.
    Ok(crate::util::json_pretty_encoding_checked(
        &(&owner.project_root, &owner.attempt_id, &owner.run_accession),
        check,
    )?
    .sha256)
}
impl SharedResult {
    pub fn suspend(self) -> Result<SuspendedSharedResult> {
        self.source.check_job()?;
        if crate::util::json_size_checked(self.head(), &|| self.source.check_job())? > 64 * 1024 {
            bail!("shared result identity exceeds its suspended-token bound");
        }
        let head = self.head().clone();
        let pin = self.proof.shared_pin();
        let owner_sha256 = owner_digest(&self._metadata.snapshot().owner, &|| {
            self.source.check_job()
        })?;
        let memory_bytes = self.retained_memory_bytes();
        let pool_root = self._metadata.pool_root().to_path_buf();
        let SharedResult {
            source,
            proof,
            evidence,
            max_json_bytes,
            mapping_identity,
            _metadata,
        } = self;
        // Keep maintenance exclusion without retaining source arrays/maps. Their
        // decoded storage must drop BEFORE releasing the memory allowance.
        drop(proof);
        drop(_metadata);
        Ok(SuspendedSharedResult {
            source,
            head,
            evidence,
            memory_bytes,
            max_json_bytes,
            pool_root,
            owner_sha256,
            mapping_identity,
            _pin: pin,
        })
    }
}
impl SuspendedSharedResult {
    pub fn metadata_request(&self) -> ResourceRequest {
        ResourceRequest {
            memory_bytes: self.memory_bytes,
            ..Default::default()
        }
    }
    pub fn head(&self) -> &GenerationHead {
        &self.head
    }

    /// metadata must be the metadata guard of the atomically admitted next-phase
    /// bundle, from this source's pool and exact consumer attempt. The caller's
    /// work guard covers CPU and other allocations through all returned use.
    pub fn resume(self, metadata: ResourceReservation) -> Result<SharedResult> {
        self.source.check_job()?;
        if metadata.pool_root() != self.pool_root
            || metadata.snapshot().requested.memory_bytes < self.memory_bytes
            || owner_digest(&metadata.snapshot().owner, &|| self.source.check_job())?
                != self.owner_sha256
        {
            bail!("shared result resume requires its admitted pool, owner and metadata allowance");
        }
        let current = self.source.shared_result_metadata_plan()?;
        if current.memory_bytes > self.memory_bytes {
            bail!("shared source metadata grew while awaiting capacity; retry discovery");
        }
        let request = self
            .source
            .scientific_request(&self.head.request_sha256)?
            .context("shared source scientific request disappeared while awaiting capacity")?;
        if request.stage != self.head.stage {
            bail!("shared source scientific stage changed while awaiting capacity");
        }
        drop(request);
        let proof = self
            .source
            .prepare_generation_reuse(&self.head)?
            .context("shared result changed while awaiting capacity")?;
        if proof.evidence_sha256()? != self.evidence {
            bail!("shared result provenance changed while awaiting capacity");
        }
        self.source.check_job()?;
        Ok(SharedResult {
            source: self.source,
            proof,
            evidence: self.evidence,
            max_json_bytes: self.max_json_bytes,
            mapping_identity: self.mapping_identity,
            _metadata: metadata,
        })
    }
}
