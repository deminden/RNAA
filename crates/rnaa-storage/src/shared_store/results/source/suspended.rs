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
fn owner_digest(owner: &ReservationOwner, fence: &Fence<'_>) -> Result<String> {
    // Phase names can change between inspection/copy/publication; the owning
    // project, exact attempt and run cannot. Hash borrowed fields without clones.
    Ok(crate::util::json_pretty_encoding_checked(
        &(&owner.project_root, &owner.attempt_id, &owner.run_accession),
        fence,
    )?
    .sha256)
}
impl SharedResult {
    pub fn suspend(self, fence: &Fence<'_>) -> Result<SuspendedSharedResult> {
        let checks = self.source.ownership_fence(Some(fence));
        if crate::util::json_size_checked(self.head(), &checks)? > 64 * 1024 {
            bail!("shared result identity exceeds its suspended-token bound");
        }
        let head = self.head().clone();
        let pin = self.proof.shared_pin();
        let owner_sha256 = owner_digest(&self._metadata.snapshot().owner, &checks)?;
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
    /// Admit the retained source and its next phase as one request.
    pub fn resume_with_work(
        self,
        resources: &ExecutionResources,
        source_phase: &str,
        work: (&str, ResourceRequest),
        fence: &Fence<'_>,
        relieve_pressure: Option<&PressureRelief<'_>>,
    ) -> Result<(SharedResult, ResourceReservation)> {
        let mut claims = resources
            .reserve_bundle_with_wait(
                vec![(source_phase, self.metadata_request()), work],
                fence,
                &|wait| relieve_pressure.map_or(Ok(()), |relieve| relieve(wait)),
            )?
            .into_iter();
        let source = self.resume(
            claims
                .next()
                .context("shared result source claim missing")?,
            fence,
        )?;
        let work = claims.next().context("shared result work claim missing")?;
        Ok((source, work))
    }

    pub(in crate::shared_store::results) fn metadata_request(&self) -> ResourceRequest {
        ResourceRequest::compute(0, self.memory_bytes)
    }
    pub fn head(&self) -> &GenerationHead {
        &self.head
    }

    /// metadata must be the metadata guard of the atomically admitted next-phase
    /// bundle, from this source's pool and exact consumer attempt. The caller's
    /// work guard covers CPU and other allocations through all returned use.
    pub(in crate::shared_store::results) fn resume(
        self,
        metadata: ResourceReservation,
        fence: &Fence<'_>,
    ) -> Result<SharedResult> {
        let checks = self.source.ownership_fence(Some(fence));
        checks.poll()?;
        if metadata.pool_root() != self.pool_root
            || metadata.snapshot().requested.memory_bytes < self.memory_bytes
            || owner_digest(&metadata.snapshot().owner, &checks)? != self.owner_sha256
        {
            bail!("shared result resume requires its admitted pool, owner and metadata allowance");
        }
        let current = self.source.shared_result_metadata_plan(
            self.head.output_group,
            &self.head.generation_id,
            &self.head.request_sha256,
        )?;
        if current.memory_bytes > self.memory_bytes {
            return Err(crate::error::Condition::InputChanged.with_message(
                "shared source metadata grew while awaiting capacity; retry discovery",
            ));
        }
        let proof = current_proof(&self.source, &self.head, &self.evidence, &checks)
            .context("cannot resume shared result after awaiting capacity")?;
        checks.poll()?;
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
