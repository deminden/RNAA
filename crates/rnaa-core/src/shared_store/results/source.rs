use super::*;
use crate::generations::{GenerationStorePin, VerifiedGenerationReuse};
use crate::resources::{ExecutionResources, ResourceRequest, ResourceReservation};
use crate::{ArtifactKind, ManifestArtifact, StageManifest};
use serde_json::json;

/// A verified complete source with maintenance exclusion and admitted decoded
/// metadata. Keep it alive through the consumer's final provenance validation.
pub struct SharedResult {
    source: Database,
    proof: VerifiedGenerationReuse,
    evidence: String,
    max_json_bytes: u64,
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
    let memory = resources.reserve(
        "shared_result.inspect",
        ResourceRequest {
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
        || head.stage != claim.request.stage
        || head.request_sha256 != claim.digest
    {
        return Ok(None);
    }
    let Some(request) = source.scientific_request(&claim.digest)? else {
        return Ok(None);
    };
    if serde_json::to_value(request)? != serde_json::to_value(&claim.request)? {
        return Ok(None);
    }
    let Some(proof) = source.prepare_generation_reuse(&head)? else {
        return Ok(None);
    };
    let evidence = proof.evidence_sha256()?;
    Ok(Some(SharedResult {
        source,
        proof,
        evidence,
        max_json_bytes: plan.limits.max_json_bytes,
        _metadata: memory,
    }))
}

impl SharedResult {
    pub fn head(&self) -> &crate::generations::GenerationHead {
        self.proof.head()
    }

    pub fn origin(&self) -> Value {
        json!({"schema_version":1,"project_id":self.source.project_id(),
            "project_database":self.source.path(),"generation":self.proof.head(),
            "evidence_sha256":self.evidence})
    }

    pub fn artifact(&self, kind: ArtifactKind) -> Result<&ManifestArtifact> {
        let mut records = self.proof.artifacts().iter().filter(|r| r.kind == kind);
        let record = records
            .next()
            .context("shared result lacks a required output role")?;
        if records.next().is_some() {
            bail!("shared result has ambiguous output roles");
        }
        self.proof
            .file_witness(Path::new(&record.path))
            .context("shared result output is not sealed")
    }

    pub fn manifest(&self) -> Result<StageManifest> {
        let file = self.artifact(ArtifactKind::Manifest)?;
        if file.bytes > self.max_json_bytes {
            bail!("shared result manifest exceeds admitted metadata bounds");
        }
        let mut reader = file.reader_checked(|| self.source.check_job())?;
        let manifest = serde_json::from_reader(&mut reader)?;
        reader.finish()?;
        Ok(manifest)
    }

    /// Copy precisely the witnessed bytes onto an independent inode. A reader
    /// verifies the bytes it consumed, including temporary source mutations.
    pub fn copy(&self, kind: ArtifactKind, target: &Path) -> Result<()> {
        let source = self.artifact(kind)?;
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
        let Some(proof) = self.source.prepare_generation_reuse(self.proof.head())? else {
            bail!("shared result changed before consumer publication");
        };
        if proof.evidence_sha256()? != self.evidence {
            bail!("shared result provenance changed before publication");
        }
        Ok(())
    }
}
