use super::*;
use crate::generations::{GenerationStorePin, VerifiedGenerationReuse};
use crate::resources::{ExecutionResources, ResourceRequest, ResourceReservation};
use crate::{ArtifactKind, Fence, ManifestArtifact, StageManifest};
use rnaa_runtime::CopyingReader;
use serde::Serialize;
use serde_json::{Map, Value};
mod suspended;
pub use suspended::SuspendedSharedResult;

/// A verified complete source with maintenance exclusion and admitted decoded
/// metadata. Keep it alive through the consumer's final provenance validation.
pub struct SharedResult {
    source: Database,
    proof: VerifiedGenerationReuse,
    evidence: String,
    pub(super) mapping_identity: String,
    // Decoded objects/pins drop before the shared memory reservation.
    _metadata: ResourceReservation,
}

#[derive(Serialize)]
#[serde(untagged)]
enum ProducerProvenance<'a> {
    Receipt {
        producer_manifest: ManifestArtifact,
    },
    Quant {
        producer_manifest_sha256: &'a str,
        producer_execution: Map<String, Value>,
    },
}

#[derive(Serialize)]
struct ProducerTimes {
    started_at: String,
    finished_at: String,
}

#[derive(Serialize)]
struct ReusedManifest<'a> {
    execution: &'static str,
    shared_result: SharedOrigin<'a>,
}

#[derive(Serialize)]
struct SharedOrigin<'a> {
    schema_version: u32,
    project_id: &'a str,
    project_database: &'a Path,
    generation: &'a crate::generations::GenerationHead,
    evidence_sha256: &'a str,
    producer_times: ProducerTimes,
    #[serde(flatten)]
    producer: ProducerProvenance<'a>,
}

pub(super) fn inspect(
    claim: &SharedResultClaim,
    consumer: &Database,
    resources: &ExecutionResources,
    (path, project, generation): (&Path, &str, &str),
    resident_bytes: u64,
    fence: &Fence<'_>,
    relieve_pressure: Option<&PressureRelief<'_>>,
) -> Result<Option<SharedResult>> {
    let checks = consumer.ownership_fence(Some(fence));
    let fence = &checks;
    let source = Database::open_result_source(path, project, Some(consumer))?;
    let _pin = GenerationStorePin::acquire(source.path(), fence)?;
    let plan = source.shared_result_metadata_plan(claim.group, generation, claim.key.digest())?;
    let inspection_bytes = plan
        .memory_bytes
        .checked_add(resident_bytes)
        .context("shared result inspection memory overflow")?;
    let mut memory = resources
        .reserve_bundle_with_wait(
            vec![(
                "shared_result.inspect",
                ResourceRequest::compute(1, inspection_bytes),
            )],
            fence,
            &|wait| {
                if let Some(relieve_pressure) = relieve_pressure {
                    relieve_pressure(wait)?;
                }
                Ok(())
            },
        )?
        .pop()
        .context("missing shared result inspection reservation")?;
    let current =
        source.shared_result_metadata_plan(claim.group, generation, claim.key.digest())?;
    if current.memory_bytes > plan.memory_bytes {
        return Err(crate::error::Condition::InputChanged
            .with_message("shared source metadata grew during admission"));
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
    let Some(proof) = prepare_source_proof(&source, &head, fence)? else {
        return Ok(None);
    };
    let evidence = proof.evidence_sha256(fence)?;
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
        fence,
    )?
    .sha256;
    // Source verification is active CPU work, but the retained read-only proof
    // must not pin a CPU while a later phase waits for its complete allowance.
    if memory
        .try_resize(ResourceRequest::compute(0, plan.memory_bytes))?
        .is_some()
    {
        bail!("shared source inspection could not release CPU capacity safely");
    }
    Ok(Some(SharedResult {
        source,
        proof,
        evidence,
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

    fn record_manifest_reuse(
        &self,
        manifest: &mut StageManifest,
        consumer: &str,
        producer: ProducerProvenance<'_>,
    ) -> Result<()> {
        manifest.extend_parameters(&ReusedManifest {
            execution: "shared_result_reuse",
            shared_result: SharedOrigin {
                schema_version: 1,
                project_id: self.source.project_id(),
                project_database: self.source.path(),
                generation: self.head(),
                evidence_sha256: &self.evidence,
                producer_times: ProducerTimes {
                    started_at: manifest.started_at.clone(),
                    finished_at: manifest.finished_at.clone(),
                },
                producer,
            },
        })?;
        manifest.id = consumer.into();
        manifest.started_at = crate::util::now_rfc3339();
        manifest.finished_at = crate::util::now_rfc3339();
        Ok(())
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
        self.proof
            .file_witness(path)
            .context("shared result file is not sealed")
    }

    pub fn artifact(&self, kind: ArtifactKind) -> Result<&ManifestArtifact> {
        let records = self.proof.artifacts().iter().filter(|r| r.kind == kind);
        let record = rnaa_runtime::at_most_one(records, || {
            anyhow::anyhow!("shared result has ambiguous output roles")
        })?
        .context("shared result lacks a required output role")?;
        self.sealed_file(Path::new(&record.path))
    }

    pub fn manifest(&self, fence: &Fence<'_>) -> Result<StageManifest> {
        self.read_metadata(self.artifact(ArtifactKind::Manifest)?, fence)
    }

    /// Move the verified quantification producer's execution details into provenance.
    pub fn reissue_quant_manifest(
        &self,
        consumer: &str,
        fence: &Fence<'_>,
    ) -> Result<StageManifest> {
        let witness = self.artifact(ArtifactKind::Manifest)?;
        let mut manifest: StageManifest = self.read_metadata(witness, fence)?;
        let parameters = manifest
            .parameters
            .as_object_mut()
            .context("quantification parameters require an object")?;
        let producer_execution = [
            "threads",
            "match_cache",
            "index_execution",
            "resource_execution",
            "fastq_execution",
            "input_lineage",
        ]
        .into_iter()
        .filter_map(|key| parameters.remove(key).map(|value| (key.into(), value)))
        .collect();
        self.record_manifest_reuse(
            &mut manifest,
            consumer,
            ProducerProvenance::Quant {
                producer_manifest_sha256: &witness.checksum,
                producer_execution,
            },
        )?;
        Ok(manifest)
    }

    /// Decode an admitted registered metadata output and authenticate consumed bytes.
    pub fn read_json<T: serde::de::DeserializeOwned>(
        &self,
        path: &Path,
        fence: &Fence<'_>,
    ) -> Result<T> {
        self.read_metadata(self.artifact_path(path)?, fence)
    }

    fn read_metadata<T: serde::de::DeserializeOwned>(
        &self,
        file: &ManifestArtifact,
        fence: &Fence<'_>,
    ) -> Result<T> {
        self.check_metadata_size(file)?;
        file.read_required_json(&self.source.ownership_fence(Some(fence)))
    }

    /// Reissue the decoded manifest and retain its exact producer bytes as a receipt.
    pub fn copy_manifest_receipt(
        &self,
        path: &Path,
        target: &Path,
        kind: &str,
        consumer: &str,
        fence: &Fence<'_>,
    ) -> Result<StageManifest> {
        let (mut manifest, mut witness) = self.copy_json(path, target, fence)?;
        witness.kind = kind.into();
        self.record_manifest_reuse(
            &mut manifest,
            consumer,
            ProducerProvenance::Receipt {
                producer_manifest: witness,
            },
        )?;
        Ok(manifest)
    }

    /// Decode the same authenticated JSON bytes written to the local receipt.
    pub fn copy_json<T: serde::de::DeserializeOwned>(
        &self,
        path: &Path,
        target: &Path,
        fence: &Fence<'_>,
    ) -> Result<(T, ManifestArtifact)> {
        let source = self.artifact_path(path)?;
        self.check_metadata_size(source)?;
        let checks = self.source.ownership_fence(Some(fence));
        self.check_copy_destination(target, &checks)?;
        let result = source.publish_copy(target, &checks, |input, output| {
            rnaa_runtime::json::decode(CopyingReader { input, output })
        })?;
        Ok((result, source.at_path(target)))
    }

    fn check_metadata_size(&self, file: &ManifestArtifact) -> Result<()> {
        let limits = self
            .source
            .inspection_limits
            .context("shared result has no admitted inspection limits")?;
        if file.bytes > limits.max_json_bytes {
            bail!("shared result JSON exceeds admitted metadata bounds");
        }
        Ok(())
    }

    /// Copy precisely the witnessed bytes onto an independent inode. A reader
    /// verifies the bytes it consumed, including temporary source mutations.
    pub fn copy(
        &self,
        kind: ArtifactKind,
        target: &Path,
        fence: &Fence<'_>,
    ) -> Result<ManifestArtifact> {
        self.copy_witness(self.artifact(kind)?, target, fence)
    }

    /// Copy one exact registered output, including roles with several contrasts.
    /// Producer paths are read-only even when the destination aliases that project.
    pub fn copy_path(
        &self,
        path: &Path,
        target: &Path,
        fence: &Fence<'_>,
    ) -> Result<ManifestArtifact> {
        self.copy_witness(self.artifact_path(path)?, target, fence)
    }

    fn copy_witness(
        &self,
        source: &ManifestArtifact,
        target: &Path,
        fence: &Fence<'_>,
    ) -> Result<ManifestArtifact> {
        let checks = self.source.ownership_fence(Some(fence));
        self.check_copy_destination(target, &checks)?;
        source.copy_to(target, &checks)
    }

    fn check_copy_destination(&self, target: &Path, checks: &Fence<'_>) -> Result<()> {
        checks.poll()?;
        let root = self.source.canonical_project_root()?;
        let destination = crate::generations::canonical_missing_path(target)?;
        let payload = fs::canonicalize(&self.head().payload_path)?;
        if destination.starts_with(root) || destination.starts_with(payload) {
            return Err(crate::error::Condition::InvalidInput
                .with_message("shared result copy cannot write into the source project"));
        }
        Ok(())
    }

    pub fn verify_current(&self, fence: &Fence<'_>) -> Result<()> {
        let checks = self.source.ownership_fence(Some(fence));
        checks.poll()?;
        current_proof(&self.source, self.head(), &self.evidence, &checks)
            .context("cannot use shared result for consumer publication")?;
        Ok(())
    }
}

fn prepare_source_proof(
    source: &Database,
    head: &crate::generations::GenerationHead,
    fence: &Fence<'_>,
) -> Result<Option<VerifiedGenerationReuse>> {
    // Authenticate the complete canonical request and drop its decoded model
    // before constructing the reusable generation proof.
    if !source
        .scientific_request(&head.request_sha256)?
        .is_some_and(|request| request.stage == head.stage)
    {
        return Ok(None);
    }
    source.prepare_generation_reuse(head, fence)
}

fn current_proof(
    source: &Database,
    head: &crate::generations::GenerationHead,
    evidence: &str,
    fence: &Fence<'_>,
) -> Result<VerifiedGenerationReuse> {
    let proof = prepare_source_proof(source, head, fence)?
        .context("shared result request or generation no longer verifies")?;
    if proof.evidence_sha256(fence)? != evidence {
        bail!("shared result provenance changed");
    }
    Ok(proof)
}
