use super::*;
use crate::generations::{GenerationStorePin, VerifiedGenerationReuse};
use crate::resources::{ExecutionResources, ResourceRequest, ResourceReservation};
use crate::{ArtifactKind, ManifestArtifact, StageManifest};
use serde_json::json;
mod suspended;
pub use suspended::SuspendedSharedResult;

/// A verified complete source with maintenance exclusion and admitted decoded
/// metadata. Keep it alive through the consumer's final provenance validation.
pub struct SharedResult {
    source: Database,
    proof: VerifiedGenerationReuse,
    evidence: String,
    max_json_bytes: u64,
    pub(super) mapping_identity: String,
    // Decoded objects/pins drop before the shared memory reservation.
    _metadata: ResourceReservation,
}

pub(super) fn inspect(
    claim: &SharedResultClaim,
    consumer: &Database,
    resources: &ExecutionResources,
    path: &Path,
    project: &str,
    generation: &str,
    on_wait: &impl Fn() -> Result<()>,
) -> Result<Option<SharedResult>> {
    let source = Database::open_result_source(path, project, Some(consumer))?;
    let _pin = GenerationStorePin::acquire_read_only(source.path(), &|| consumer.check_job())?;
    let plan = source.shared_result_metadata_plan()?;
    let mut memory = resources.reserve(
        "shared_result.inspect",
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: plan.memory_bytes,
            ..Default::default()
        },
        &|| {
            consumer.check_job()?;
            on_wait()
        },
    )?;
    let current = source.shared_result_metadata_plan()?;
    if current.memory_bytes > plan.memory_bytes {
        bail!("shared source metadata grew during admission");
    }
    let source = source.with_inspection_limits(plan.limits)?;
    let Some(head) = source.committed_generation_head(generation)? else {
        return Ok(None);
    };
    if head.output_group != claim.group
        || head.stage != claim.key.stage
        || head.request_sha256 != claim.key.digest
    {
        return Ok(None);
    }
    let Some(request) = source.scientific_request(&claim.key.digest)? else {
        return Ok(None);
    };
    // scientific_request authenticates the complete canonical request against
    // this SHA-256 key, including algorithms, engines, input multiplicity and
    // dependencies. Retaining another decoded design through waits is unnecessary.
    if request.stage != claim.key.stage {
        return Ok(None);
    }
    drop(request);
    let Some(proof) = source.prepare_generation_reuse(&head)? else {
        return Ok(None);
    };
    let evidence = proof.evidence_sha256()?;
    let owner = &memory.snapshot().owner;
    let mapping_identity = crate::util::json_pretty_encoding_checked(
        &(
            source.path(),
            source.project_id(),
            proof.head(),
            &evidence,
            memory.pool_root(),
            &owner.project_root,
            &owner.attempt_id,
            &owner.run_accession,
            source.inspection_owner.as_ref().map(|consumer| {
                (
                    consumer.path(),
                    consumer.project_id(),
                    consumer.job.as_ref().map(|job| job.attempt_id.as_str()),
                )
            }),
        ),
        &|| consumer.check_job(),
    )?
    .sha256;
    // Source verification is active CPU work, but the retained read-only proof
    // must not pin a CPU while a later phase waits for its complete allowance.
    if memory
        .try_resize(ResourceRequest {
            memory_bytes: plan.memory_bytes,
            ..Default::default()
        })?
        .is_some()
    {
        bail!("shared source inspection could not release CPU capacity safely");
    }
    Ok(Some(SharedResult {
        source,
        proof,
        evidence,
        max_json_bytes: plan.limits.max_json_bytes,
        mapping_identity,
        _metadata: memory,
    }))
}

impl SharedResult {
    pub fn retained_memory_bytes(&self) -> u64 {
        self._metadata.snapshot().requested.memory_bytes
    }

    pub fn head(&self) -> &crate::generations::GenerationHead {
        self.proof.head()
    }

    pub fn origin(&self) -> Value {
        json!({"schema_version":1,"project_id":self.source.project_id(),
            "project_database":self.source.path(),"generation":self.proof.head(),
            "evidence_sha256":self.evidence})
    }

    /// Registered output inventory from the verified sealed generation. Several
    /// analysis outputs can have the same role; select them by exact sealed path.
    pub fn artifacts(&self) -> &[crate::ArtifactRecord] {
        self.proof.artifacts()
    }

    /// An exact registered output, never an arbitrary file in the source project.
    pub fn artifact_path(&self, path: &Path) -> Result<&ManifestArtifact> {
        if !self
            .proof
            .artifacts()
            .iter()
            .any(|record| Path::new(&record.path) == path)
        {
            bail!("shared result path is not a registered output");
        }
        self.sealed_file(path)
    }

    /// Exact private payload evidence, such as a filtered matrix, can be sealed
    /// without a public artifact role. Loose source files are never eligible.
    pub fn sealed_file(&self, path: &Path) -> Result<&ManifestArtifact> {
        let witness = self
            .proof
            .file_witness(path)
            .context("shared result file is not sealed")?;
        if !Path::new(&witness.path).starts_with(&self.head().payload_path) {
            bail!("shared result file is outside its sealed payload");
        }
        Ok(witness)
    }

    pub fn artifact(&self, kind: ArtifactKind) -> Result<&ManifestArtifact> {
        let mut records = self.proof.artifacts().iter().filter(|r| r.kind == kind);
        let record = records
            .next()
            .context("shared result lacks a required output role")?;
        if records.next().is_some() {
            bail!("shared result has ambiguous output roles");
        }
        self.artifact_path(Path::new(&record.path))
    }

    pub fn manifest(&self) -> Result<StageManifest> {
        self.read_json(Path::new(&self.artifact(ArtifactKind::Manifest)?.path))
    }

    /// Decode an admitted registered metadata output and authenticate consumed bytes.
    pub fn read_json<T: serde::de::DeserializeOwned>(&self, path: &Path) -> Result<T> {
        let file = self.artifact_path(path)?;
        if file.bytes > self.max_json_bytes {
            bail!("shared result JSON exceeds admitted metadata bounds");
        }
        let mut reader = std::io::BufReader::with_capacity(
            64 * 1024,
            file.reader_checked(|| self.source.check_job())?,
        );
        let manifest = serde_json::from_reader(&mut reader)?;
        reader.into_inner().finish()?;
        Ok(manifest)
    }

    /// Copy precisely the witnessed bytes onto an independent inode. A reader
    /// verifies the bytes it consumed, including temporary source mutations.
    pub fn copy(&self, kind: ArtifactKind, target: &Path) -> Result<()> {
        self.copy_path(Path::new(&self.artifact(kind)?.path), target)
    }

    /// Copy one exact registered output, including roles with several contrasts.
    /// Producer paths are read-only even when the destination aliases that project.
    pub fn copy_path(&self, path: &Path, target: &Path) -> Result<()> {
        self.copy_witness(self.artifact_path(path)?, target)
    }

    /// Copy known private payload evidence under the same source/destination
    /// protections. Its path must occur in the complete verified sealed inventory.
    pub fn copy_sealed_file(&self, path: &Path, target: &Path) -> Result<()> {
        self.copy_witness(self.sealed_file(path)?, target)
    }

    fn copy_witness(&self, source: &ManifestArtifact, target: &Path) -> Result<()> {
        self.source.check_job()?;
        let root = fs::canonicalize(
            self.source
                .path()
                .parent()
                .context("shared source has no project root")?,
        )?;
        let destination = crate::generations::canonical_missing_path(target)?;
        let payload = fs::canonicalize(&self.head().payload_path)?;
        if destination.starts_with(root) || destination.starts_with(payload) {
            bail!("shared result copy cannot write into the source project");
        }
        crate::util::publish_file_checked(
            target,
            |staged| {
                let mut input = source.reader_checked(|| self.source.check_job())?;
                let mut output = File::create(staged)?;
                std::io::copy(&mut input, &mut output)?;
                input.finish()
            },
            &|| self.source.check_job(),
        )
    }

    pub fn verify_current(&self) -> Result<()> {
        let request = self
            .source
            .scientific_request(&self.head().request_sha256)?
            .context("shared source scientific request disappeared before publication")?;
        if request.stage != self.head().stage {
            bail!("shared source scientific stage changed before publication");
        }
        drop(request);
        let Some(proof) = self.source.prepare_generation_reuse(self.proof.head())? else {
            bail!("shared result changed before consumer publication");
        };
        if proof.evidence_sha256()? != self.evidence {
            bail!("shared result provenance changed before publication");
        }
        Ok(())
    }
}
