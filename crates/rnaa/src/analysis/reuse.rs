//! Shared current-request admission and immutable historical result selection.
use super::currency::AnalysisCurrency;
use super::inputs::admission_process_overhead;
use crate::context::StageCtx;
use anyhow::{Context, Result, bail};
use rnaa_stages::analysis_request::AnalysisRequest;
use rnaa_storage::{
    ContrastSpec, Database, Fence, ManifestArtifact, ProjectConfig, ProjectPaths, RunRecord,
    StageManifest,
    fingerprint::StageRequest,
    generations::{OutputGroup, VerifiedGenerationReuse},
    resources::{DiskRequest, ResourceRequest, ResourceReservation},
    shared_store::{SharedResult, SharedResultClaim, SharedResultKey, SharedStore},
    state::ProjectStageState,
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::path::{Path, PathBuf};

fn store(paths: &ProjectPaths, config: &ProjectConfig) -> Result<Option<SharedStore>> {
    crate::storage::resolve_shared_root(config, &paths.root)
        .map(|path| SharedStore::open(&path))
        .transpose()
}

pub(super) fn claim(
    ctx: StageCtx<'_>,
    group: OutputGroup,
    key: &SharedResultKey,
) -> Result<Option<SharedResultClaim>> {
    store(ctx.project.paths, ctx.project.config)?
        .map(|store| {
            store.claim_result_key(
                group,
                key,
                ctx.project.db,
                ctx.resources.timeout(),
                ctx.fence,
                None,
            )
        })
        .transpose()
}

pub(super) fn shared_receipt(
    source: &SharedResult,
    original: &Path,
    receipt: &Path,
    kind: &str,
    consumer_id: &str,
    fence: &Fence<'_>,
) -> Result<StageManifest> {
    std::fs::create_dir_all(
        receipt
            .parent()
            .context("shared receipt has no directory")?,
    )?;
    let (mut manifest, mut witness) =
        source.copy_json::<StageManifest>(original, receipt, fence)?;
    witness.kind = kind.into();
    let mut origin = source.origin();
    origin["producer_manifest"] = serde_json::to_value(witness)?;
    manifest.record_shared_reuse(consumer_id, origin);
    Ok(manifest)
}

pub(super) struct CopyAdmission {
    pub cap: u64,
    pub reservation: ResourceReservation,
}

pub(super) struct CopyRequest<'a, P> {
    pub request: &'a AnalysisRequest<P>,
    pub digest: &'a str,
}

impl CopyAdmission {
    pub fn memory_bytes(&self) -> u64 {
        self.reservation.snapshot().requested.memory_bytes
    }

    pub fn write_manifest(
        &self,
        kind: &str,
        path: &Path,
        manifest: &StageManifest,
        fence: &Fence<'_>,
    ) -> Result<ManifestArtifact> {
        ManifestArtifact::write_json_checked(kind, path, manifest, Some(self.cap), fence)
    }
}

impl<P> CopyRequest<'_, P> {
    pub fn publish_manifest(
        self,
        ctx: StageCtx<'_>,
        source: &SharedResult,
        admission: &CopyAdmission,
        mut manifest: StageManifest,
        path: &Path,
    ) -> Result<ManifestArtifact> {
        let (kind, message) = match source.head().output_group {
            OutputGroup::De => (
                "ANALYSIS_MANIFEST",
                "complete scientific analysis result reused across projects",
            ),
            OutputGroup::Corr => (
                rnaa_storage::ArtifactKind::Manifest.as_str(),
                "complete scientific correlation result reused across projects",
            ),
            _ => bail!("unsupported shared analysis manifest"),
        };
        manifest.parameters["resource_execution"] =
            serde_json::to_value(admission.reservation.snapshot())?;
        manifest.input_artifacts.clone_from(&self.request.inputs);
        let witness = admission.write_manifest(kind, path, &manifest, ctx.fence)?;
        source.verify_current(ctx.fence)?;
        ctx.project.db.append_event(
            &self.request.request.stage,
            None,
            message,
            json!({"origin": manifest.shared_result(), "request_sha256": self.digest}),
        )?;
        Ok(witness)
    }
}

pub(super) fn admit_copy(
    ctx: StageCtx<'_>,
    source: SharedResult,
    json_bytes: u64,
    payload_bytes: u64,
    memory_bytes: u64,
    shared_root: Option<&Path>,
) -> Result<(SharedResult, CopyAdmission)> {
    let cap = json_bytes
        .checked_mul(4)
        .and_then(|n| n.checked_add(65536))
        .context("shared analysis JSON cap overflow")?;
    let project_bytes = cap
        .checked_mul(8)
        .and_then(|n| n.checked_add(payload_bytes))
        .context("shared analysis copy disk overflow")?;
    let mut disks = vec![DiskRequest::new(
        ctx.project.paths.root.clone(),
        project_bytes,
    )];
    if let Some(root) = shared_root {
        disks.push(DiskRequest::new(root, 16 * 1024 * 1024));
    }
    let (source_phase, work_phase) = match source.head().output_group {
        OutputGroup::De => ("shared-de.source", "shared-de.copy"),
        OutputGroup::Corr => ("shared-corr.source", "shared-corr.copy"),
        _ => bail!("unsupported shared analysis copy"),
    };
    let source = source.suspend(ctx.fence)?;
    let request = ResourceRequest::new(
        1,
        memory_bytes
            .checked_add(admission_process_overhead())
            .context("shared analysis copy memory overflow")?,
        disks,
    );
    let (source, reservation) = source.resume_with_work(
        ctx.resources,
        source_phase,
        (work_phase, request),
        ctx.fence,
        None,
    )?;
    Ok((source, CopyAdmission { cap, reservation }))
}

pub(super) fn find_shared_result<Files: IntoIterator<Item = PathBuf>>(
    ctx: StageCtx<'_>,
    claim: &SharedResultClaim,
    [source_phase, inspection_phase]: [&str; 2],
    hdf5_files: impl Fn(&SharedResult) -> Files,
    validate: impl Fn(&SharedResult) -> Result<bool>,
) -> Result<Option<SharedResult>> {
    let StageCtx {
        project,
        resources,
        fence,
    } = ctx;
    let resident_bytes = admission_process_overhead();
    claim.find(
        project.db,
        resources,
        resident_bytes,
        fence,
        |source| {
            // The authenticated file inventory sizes the HDF5 allowance before
            // decoding any producer documents. Resume verifies that inventory
            // again under the combined claim. Its source claim covers the
            // process throughout validation.
            let largest = hdf5_files(&source).into_iter().try_fold(0, |max, path| {
                Ok::<_, anyhow::Error>(max.max(source.artifact_path(&path)?.bytes))
            })?;
            let (source, _inspection) = source.suspend(fence)?.resume_with_work(
                resources,
                source_phase,
                (
                    inspection_phase,
                    ResourceRequest::compute(
                        1,
                        rnaa_stages::matrix_io::inspection_buffer_bytes(largest)
                            .checked_add(resident_bytes)
                            .context("shared analysis validation memory overflow")?,
                    ),
                ),
                fence,
                None,
            )?;
            Ok(validate(&source)?.then_some(source))
        },
        None,
    )
}

#[derive(Deserialize)]
struct SharedDescriptor {
    schema_version: u32,
    request_sha256: String,
    request: Value,
    input_witnesses: Vec<Value>,
}

pub(super) fn shared_request(
    source: &SharedResult,
    manifest_path: &Path,
    descriptor_path: &Path,
    fence: &Fence<'_>,
) -> Result<Option<(StageManifest, StageRequest<serde_json::Value>)>> {
    // Discovery already authenticated the head against the consumer's claim.
    let head = source.head();
    let digest = head.request_sha256.as_str();
    let manifest: StageManifest = source.read_json(manifest_path, fence)?;
    if !matches_manifest(&manifest, head) {
        return Ok(None);
    }
    {
        let descriptor: SharedDescriptor = source.read_json(descriptor_path, fence)?;
        if descriptor.schema_version != 1
            || descriptor.request_sha256 != digest
            || descriptor.input_witnesses.len() != manifest.input_artifacts.len()
        {
            return Ok(None);
        }
        for (received, expected) in descriptor
            .input_witnesses
            .iter()
            .zip(&manifest.input_artifacts)
        {
            fence.poll()?;
            if *received != serde_json::to_value(expected)? {
                return Ok(None);
            }
        }
        // The common case shares the manifest's canonical request verification.
        // Different input order can still encode the same scientific request.
        if manifest.request() != Some(&descriptor.request)
            && serde_json::from_value::<StageRequest<Value>>(descriptor.request)?.digest()?
                != digest
        {
            return Ok(None);
        }
    }
    let Some(saved) = manifest.verified_request::<Value>()? else {
        return Ok(None);
    };
    if saved.stage != head.stage {
        return Ok(None);
    }
    Ok(Some((manifest, saved)))
}

fn matches_manifest(
    manifest: &StageManifest,
    head: &rnaa_storage::generations::GenerationHead,
) -> bool {
    let stage = if head.output_group == OutputGroup::De {
        "deseq2"
    } else {
        "corr"
    };
    manifest.schema_version == 1
        && manifest.stage == stage
        && manifest.id == head.subject
        && manifest.request_sha256() == Some(head.request_sha256.as_str())
}

pub(super) fn artifact_bytes(
    source: &SharedResult,
    paths: impl IntoIterator<Item = PathBuf>,
) -> Result<u64> {
    paths.into_iter().try_fold(0u64, |bytes, path| {
        bytes
            .checked_add(source.artifact_path(&path)?.bytes)
            .context("shared analysis output size overflow")
    })
}

pub(super) fn matches_outputs(
    source: &SharedResult,
    manifest: &StageManifest,
    paths: impl IntoIterator<Item = impl AsRef<Path>>,
) -> Result<bool> {
    for path in paths {
        let file = source.artifact_path(path.as_ref())?;
        if !manifest
            .output_artifacts
            .iter()
            .any(|saved| saved.same_file_identity(file))
        {
            return Ok(false);
        }
    }
    Ok(true)
}

pub(super) struct AnalysisReuse<'a> {
    pub paths: &'a ProjectPaths,
    pub db: &'a Database,
    pub currency: &'a AnalysisCurrency,
    pub runs: &'a [RunRecord],
    pub group: OutputGroup,
    pub stage: &'a str,
    pub contrasts: Option<&'a [ContrastSpec]>,
    pub fence: &'a Fence<'a>,
}

pub(super) struct OutputContract {
    pub descriptor: PathBuf,
    pub manifest: PathBuf,
    pub required: Vec<PathBuf>,
}
impl OutputContract {
    fn matches(
        &self,
        verified: &VerifiedGenerationReuse,
        request: &Value,
        decoded: Option<&Value>,
        maximum: Option<u64>,
        fence: &Fence<'_>,
    ) -> Result<bool> {
        let head = verified.head();
        let digest = head.request_sha256.as_str();
        let (Some(descriptor), Some(manifest)) = (
            verified.file_witness(&self.descriptor),
            verified.file_witness(&self.manifest),
        ) else {
            return Ok(false);
        };
        if maximum.is_some_and(|limit| descriptor.bytes.max(manifest.bytes) > limit) {
            bail!("analysis reuse JSON exceeds its admitted byte limit");
        }
        if let Some(decoded) = decoded {
            if decoded != request {
                return Ok(false);
            }
        } else {
            let Some(descriptor) = descriptor.read_json_checked::<Value>(fence)? else {
                return Ok(false);
            };
            if descriptor["schema_version"] != 1
                || descriptor["request_sha256"] != digest
                || &descriptor["request"] != request
            {
                return Ok(false);
            }
        }
        let Some(manifest) = manifest.read_json_checked::<StageManifest>(fence)? else {
            return Ok(false);
        };
        if !matches_manifest(&manifest, head)
            || manifest.request() != Some(request)
            || manifest.input_artifacts.is_empty()
            || manifest.output_artifacts.is_empty()
            || self
                .required
                .iter()
                .filter(|path| **path != self.manifest)
                .any(|path| {
                    !manifest
                        .output_artifacts
                        .iter()
                        .any(|file| Path::new(&file.path) == path && file.bytes > 0)
                })
        {
            return Ok(false);
        }
        // The generation already verified its inventory. Authenticate original
        // inputs outside that inventory as well, including historical sources.
        if !manifest.output_artifacts.iter().all(|file| {
            verified
                .file_witness(Path::new(&file.path))
                .is_some_and(|sealed| file.same_content(sealed))
        }) {
            return Ok(false);
        }
        for file in &manifest.input_artifacts {
            fence.poll()?;
            let valid = match verified.file_witness(Path::new(&file.path)) {
                Some(sealed) => file.same_content(sealed),
                None => file.matches_file_checked(fence)?,
            };
            if !valid {
                return Ok(false);
            }
        }
        Ok(true)
    }
}
#[derive(Debug, Clone, Copy)]
pub(super) struct ReuseBounds {
    pub json_bytes: u64,
    pub observation_bytes: u64,
}

/// The verified generation and the exact descriptor request already decoded
/// while reconstructing its correlation model.
pub(super) type PreparedCandidate = (VerifiedGenerationReuse, Value);

impl AnalysisReuse<'_> {
    pub fn reconcile<P: Serialize>(
        &self,
        request: &AnalysisRequest<P>,
        outputs: impl Fn(&ProjectPaths) -> OutputContract,
        bounds: Option<ReuseBounds>,
        mut prepared: Option<PreparedCandidate>,
    ) -> Result<Option<(u64, u64)>> {
        let maximum = bounds.map(|bounds| bounds.json_bytes);
        let Self {
            db,
            currency,
            fence,
            ..
        } = self;
        let digest = request.request.digest()?;
        let candidates =
            db.generation_candidates(self.group, self.stage, db.project_id(), &[&digest])?;
        if candidates.is_empty() {
            return Ok(None);
        }
        db.set_job_request(&digest)?;
        let request_json = serde_json::to_value(&request.request)?;
        for head in candidates {
            // Keep catalog ordering even when a different generation supplied the model.
            let candidate = match prepared.as_ref() {
                Some((verified, _)) if verified.head() == &head => prepared
                    .take()
                    .map(|(verified, request)| (verified, Some(request))),
                _ => db
                    .prepare_generation_reuse(&head, fence)?
                    .map(|verified| (verified, None)),
            };
            let Some((verified, decoded)) = candidate else {
                continue;
            };
            let contract = outputs(&head.paths(self.paths)?);
            if !contract.matches(&verified, &request_json, decoded.as_ref(), maximum, fence)? {
                continue;
            }
            currency.verify_current(db, request, fence)?;
            let metadata_witnesses = request.retain_metadata_witnesses_checked(
                &self.paths.metadata_dir.join("analysis_observations"),
                bounds.map(|bounds| bounds.observation_bytes),
                fence,
            )?;
            let observation = request.configuration_observation()?;
            let recorded = verified.artifact_count() as u64;
            db.reattach_generation(verified, fence, |db| {
                currency.publish_settings(db, request)?;
                if let Some(contrasts) = self.contrasts {
                    db.replace_contrasts(contrasts)?;
                }
                db.set_project_stage_state(self.stage, ProjectStageState::Done, None)?;
                db.append_event(
                    self.stage,
                    None,
                    "stage reconciled from existing outputs",
                    serde_json::json!({
                        "generation_id": head.generation_id,
                        "request_manifest": contract.descriptor,
                        "metadata_witnesses": metadata_witnesses,
                        "configuration_observation": observation,
                        "outputs_recorded": recorded,
                        "contributing_runs": self.runs.len(),
                    }),
                )?;
                Ok(())
            })?;
            let indexed = (|| -> Result<()> {
                if let Some(store) = store(self.paths, &currency.config)? {
                    store.register_result(db, &head)?;
                }
                Ok(())
            })();
            if let Err(error) = indexed {
                tracing::warn!(stage = self.stage, %error, "local analysis is healthy but shared discovery registration is unavailable");
            }
            return Ok(Some((contract.required.len() as u64 + 1, recorded)));
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_storage::{
        ArtifactKind, ArtifactRecord, ManifestArtifact, ProjectConfig,
        generations::Generation,
        jobs::{JobLease, JobOutcome, JobStage},
        util::write_json_pretty,
    };
    use serde_json::json;
    use std::fs;

    #[test]
    fn reuse_requires_the_manifest_outputs_to_match_the_seal_and_cover_the_contract() -> Result<()>
    {
        let root = tempfile::tempdir()?;
        let db = Database::create(root.path(), &ProjectConfig::default())?;
        let source = root.path().join("source.tsv");
        fs::write(&source, b"input")?;
        let input = ManifestArtifact::snapshot("MATRIX", &source)?;
        let request = StageRequest::new("corr", 1, true).with_inputs(vec![(&input).into()]);
        let digest = request.digest()?;
        let request_json = serde_json::to_value(&request)?;
        let fence = &Fence::never();
        for valid in [true, false] {
            let lease = JobLease::try_acquire(&db, JobStage::Corr, None, &[])?.unwrap();
            let owned = lease.database();
            owned.set_job_request(&digest)?;
            let mut generation = Generation::begin(&owned, OutputGroup::Corr)?;
            let directory = generation.head().payload_path.clone();
            let output = directory.join("edges.h5");
            let mut contract = OutputContract {
                descriptor: directory.join("request.json"),
                manifest: directory.join("manifest.json"),
                required: vec![output.clone()],
            };
            fs::write(&output, b"result")?;
            let mut witness = ManifestArtifact::snapshot("CORR_EDGES", &output)?;
            let record = ArtifactRecord::local(
                db.project_id(),
                None,
                ArtifactKind::CorrEdges,
                witness.clone(),
            );
            if !valid {
                witness.checksum = "0".repeat(64);
            }
            write_json_pretty(
                &contract.descriptor,
                &json!({
                    "schema_version": 1, "request": request, "request_sha256": digest,
                }),
            )?;
            write_json_pretty(
                &contract.manifest,
                &StageManifest {
                    finished_at: String::new(),
                    parameters: json!({"request": request, "request_sha256": digest}),
                    input_artifacts: vec![input.clone()],
                    output_artifacts: vec![witness],
                    ..StageManifest::completed("corr", db.project_id(), String::new())
                },
            )?;
            generation.seal_with_inputs(&[output], &digest, std::slice::from_ref(&input))?;
            generation.commit(&[record], |_| Ok(()))?;
            lease.finish_and_release(JobOutcome::Succeeded, None)?;
            let verified = db
                .prepare_generation_reuse(generation.head(), fence)?
                .unwrap();
            for decoded in [None, Some(&request_json)] {
                assert_eq!(
                    contract.matches(&verified, &request_json, decoded, None, fence)?,
                    valid
                );
            }
            if valid {
                contract.required.push(directory.join("missing.h5"));
                assert!(!contract.matches(&verified, &request_json, None, None, fence)?);
            }
        }
        Ok(())
    }
}
