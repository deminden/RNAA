//! Shared current-request admission and immutable historical result selection.
use super::currency::AnalysisCurrency;
use super::inputs::admission_process_overhead;
use crate::context::StageCtx;
use crate::storage::open_shared_store;
use anyhow::{Context, Result, bail};
use rnaa_stages::analysis_request::{AnalysisDescriptor, AnalysisRequest, DescriptorEvidence};
use rnaa_storage::{
    ContrastSpec, Database, Fence, ManifestArtifact, ProjectPaths, RunRecord, StageManifest,
    fingerprint::StageRequest,
    generations::{OutputGroup, VerifiedGenerationReuse},
    resources::{DiskRequest, ResourceRequest, ResourceReservation},
    shared_store::{SharedResult, SharedResultClaim, SharedResultKey},
};
use serde::{Serialize, de::DeserializeOwned};
use serde_json::{Value, json};
use std::path::{Path, PathBuf};

pub(super) fn claim(
    ctx: StageCtx<'_>,
    group: OutputGroup,
    key: &SharedResultKey,
) -> Result<Option<SharedResultClaim>> {
    open_shared_store(ctx.project.config, &ctx.project.paths.root)?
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
    pub fn publish_manifest<T>(
        self,
        ctx: StageCtx<'_>,
        source: &SharedResult,
        admission: &CopyAdmission,
        mut manifest: StageManifest,
        write: impl FnOnce(StageManifest) -> Result<T>,
    ) -> Result<T> {
        let message = match source.head().output_group {
            OutputGroup::De => "complete scientific analysis result reused across projects",
            OutputGroup::Corr => "complete scientific correlation result reused across projects",
            _ => bail!("unsupported shared analysis manifest"),
        };
        #[derive(Serialize)]
        struct Execution<'a> {
            resource_execution: &'a rnaa_storage::resources::ReservationSnapshot,
        }
        manifest.extend_parameters(&Execution {
            resource_execution: admission.reservation.snapshot(),
        })?;
        let origin = manifest.shared_result().cloned();
        let output = write(manifest)?;
        source.verify_current(ctx.fence)?;
        ctx.project.db.append_event(
            &self.request.request.stage,
            None,
            message,
            json!({"origin": origin, "request_sha256": self.digest}),
        )?;
        Ok(output)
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

fn matches_manifest(
    manifest: &StageManifest,
    head: &rnaa_storage::generations::GenerationHead,
) -> bool {
    let stage = if head.output_group == OutputGroup::De {
        "deseq2"
    } else {
        "corr"
    };
    manifest.matches_identity(stage, &head.subject)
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

pub(super) fn matches_outputs<'a>(
    manifest: &StageManifest,
    paths: impl ExactSizeIterator<Item = impl AsRef<Path>>,
    sealed: impl Fn(&Path) -> Result<Option<&'a ManifestArtifact>>,
    fence: &Fence<'_>,
) -> Result<bool> {
    if manifest.output_artifacts.len() != paths.len() {
        return Ok(false);
    }
    for path in paths {
        fence.poll()?;
        if !sealed(path.as_ref())?.is_some_and(|file| {
            file.bytes > 0
                && manifest
                    .output_artifacts
                    .iter()
                    .any(|saved| saved.same_file_identity(file))
        }) {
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
    pub contrasts: Option<&'a [ContrastSpec]>,
    pub fence: &'a Fence<'a>,
}

pub(super) struct OutputContract {
    pub descriptor: PathBuf,
    pub manifest: PathBuf,
    pub payloads: Vec<PathBuf>,
}
type RecordedDescriptor = AnalysisDescriptor<Value, Vec<ManifestArtifact>>;

impl OutputContract {
    pub fn read_shared<P: DeserializeOwned + Serialize>(
        &self,
        source: &SharedResult,
        fence: &Fence<'_>,
    ) -> Result<Option<(StageManifest, StageRequest<P>)>> {
        // Discovery already authenticated the head against the consumer's claim.
        let head = source.head();
        let digest = head.request_sha256.as_str();
        let manifest: StageManifest = source.read_json(&self.manifest, fence)?;
        if !matches_manifest(&manifest, head) {
            return Ok(None);
        }
        let descriptor: RecordedDescriptor = source.read_json(&self.descriptor, fence)?;
        let Some(evidence) = descriptor.into_evidence(digest) else {
            return Ok(None);
        };
        if !evidence.matches_manifest(&manifest, fence)? {
            return Ok(None);
        }
        drop(evidence);
        let Some(saved) = manifest.verified_request::<P>()? else {
            return Ok(None);
        };
        if saved.stage != head.stage
            || !matches_outputs(
                &manifest,
                self.payloads.iter(),
                |path| source.artifact_path(path).map(Some),
                fence,
            )?
        {
            return Ok(None);
        }
        Ok(Some((manifest, saved)))
    }

    fn matches(
        &self,
        verified: &VerifiedGenerationReuse,
        request: &Value,
        decoded: Option<&DescriptorEvidence>,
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
        let read;
        let evidence = if let Some(decoded) = decoded {
            decoded
        } else {
            let Some(evidence) = descriptor
                .read_json_checked::<RecordedDescriptor>(fence)?
                .and_then(|descriptor| descriptor.into_evidence(digest))
            else {
                return Ok(false);
            };
            read = evidence;
            &read
        };
        if &evidence.request != request {
            return Ok(false);
        }
        let Some(manifest) = manifest.read_json_checked::<StageManifest>(fence)? else {
            return Ok(false);
        };
        if !matches_manifest(&manifest, head)
            || manifest.input_artifacts.is_empty()
            || !evidence.matches_manifest(&manifest, fence)?
            || !matches_outputs(
                &manifest,
                self.payloads.iter(),
                |path| Ok(verified.file_witness(path)),
                fence,
            )?
        {
            return Ok(false);
        }
        // The generation already verified its inventory. Authenticate original
        // inputs outside that inventory as well, including historical sources.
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

/// The verified generation and descriptor already read to reconstruct its model.
pub(super) type PreparedCandidate = (VerifiedGenerationReuse, DescriptorEvidence);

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
        let stage = request.request.stage.as_str();
        let candidates =
            db.generation_candidates(self.group, stage, db.project_id(), &[&digest])?;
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
                currency.complete(
                    db,
                    request,
                    self.contrasts,
                    "stage reconciled from existing outputs",
                    serde_json::json!({
                        "generation_id": head.generation_id,
                        "request_manifest": contract.descriptor,
                        "metadata_witnesses": metadata_witnesses,
                        "configuration_observation": observation,
                        "outputs_recorded": recorded,
                        "contributing_runs": self.runs.len(),
                    }),
                )
            })?;
            let indexed = (|| -> Result<()> {
                if let Some(store) = open_shared_store(&currency.config, &self.paths.root)? {
                    store.register_result(db, &head)?;
                }
                Ok(())
            })();
            if let Err(error) = indexed {
                tracing::warn!(stage, %error, "local analysis is healthy but shared discovery registration is unavailable");
            }
            return Ok(Some((contract.payloads.len() as u64 + 2, recorded)));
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
        for case in ["valid", "output digest", "missing inputs", "input role"] {
            let lease = JobLease::try_acquire(&db, JobStage::Corr, None, &[])?.unwrap();
            let owned = lease.database();
            owned.set_job_request(&digest)?;
            let mut generation = Generation::begin(&owned, OutputGroup::Corr)?;
            let directory = generation.head().payload_path.clone();
            let output = directory.join("edges.h5");
            let mut contract = OutputContract {
                descriptor: directory.join("request.json"),
                manifest: directory.join("manifest.json"),
                payloads: vec![output.clone()],
            };
            fs::write(&output, b"result")?;
            let mut witness = ManifestArtifact::snapshot("CORR_EDGES", &output)?;
            let record = ArtifactRecord::local(
                db.project_id(),
                None,
                ArtifactKind::CorrEdges,
                witness.clone(),
            );
            if case == "output digest" {
                witness.checksum = "0".repeat(64);
            }
            let mut witnessed_input = input.clone();
            if case == "input role" {
                witnessed_input.kind = "WRONG_ROLE".into();
            }
            write_json_pretty(
                &contract.descriptor,
                &json!({
                    "schema_version": 1, "request": request, "request_sha256": digest,
                    "input_witnesses": (case != "missing inputs").then_some([witnessed_input]),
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
            let evidence = ManifestArtifact::snapshot("DESCRIPTOR", &contract.descriptor)?
                .read_required_json::<RecordedDescriptor>(fence)?
                .into_evidence(&digest);
            for decoded in [None, evidence.as_ref()] {
                assert_eq!(
                    contract.matches(&verified, &request_json, decoded, None, fence)?,
                    case == "valid",
                    "{case}",
                );
            }
            if case == "valid" {
                contract.payloads.push(directory.join("missing.h5"));
                assert!(!contract.matches(&verified, &request_json, None, None, fence)?);
            }
        }
        Ok(())
    }
}
