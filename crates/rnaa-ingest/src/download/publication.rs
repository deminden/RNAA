//! Complete-copy admission, provenance and atomic generation publication.
use super::*;
use crate::http_transfer::{Checkpoint, TransferExecution};
use rnaa_storage::jobs::lifecycle;
use rnaa_storage::resources::{Admission, ReservationSnapshot, ResourceReservation};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Deserialize)]
struct TransferReceipt {
    http: Checkpoint,
    resource_execution: Option<TransferExecution>,
}

#[derive(Serialize)]
struct DownloadParameters<'a> {
    request: &'a DownloadRequest<'a>,
    request_sha256: &'a str,
    method: &'static str,
    http_sources: Vec<&'a Checkpoint>,
    resource_execution: DownloadExecution<'a>,
}

#[derive(Serialize)]
struct DownloadExecution<'a> {
    publication_estimate: &'a resources::PublicationPlan,
    publication_reservation: &'a ReservationSnapshot,
    transfers: Vec<Option<&'a TransferExecution>>,
}

struct StagedDownload {
    generation: Generation,
    manifest_path: PathBuf,
    // Archives carry their transfer digests into preparation and sealing.
    verified: Vec<VerifiedFile>,
    source_versions: Vec<TransferReceipt>,
    publication_plan: resources::PublicationPlan,
    publication: ResourceReservation,
}

impl Attempt<'_> {
    pub(super) fn publish(
        &self,
        transfer: &Path,
        cached: Vec<CachedFile>,
        admission: &ExecutionResources,
        measurement: &rnaa_runtime::metrics::Measurement,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let staged = self.stage(cached, admission, fence)?;
        let outputs = self.write_manifest(&staged, measurement, fence)?;
        let StagedDownload {
            mut generation,
            verified,
            source_versions,
            publication_plan,
            publication,
            ..
        } = staged;
        drop(source_versions);
        let control = crate::payload_publication::control_bytes(
            &(
                self.run,
                self.config,
                &self.request,
                &verified,
                &outputs,
                &publication_plan,
            ),
            128 * 1024,
            fence,
        )?;
        let prepared = crate::payload_publication::prepare(
            self.db,
            &mut generation,
            self.paths,
            &self.config.storage.shared_root,
            crate::payload_publication::Payload {
                outputs: &outputs,
                resources: admission,
                claims: vec![publication],
                control_bytes: control,
                source_verification_bytes: 0,
            },
            fence,
            &|bounded, _| self.verify_current(bounded, fence),
        )?;
        prepared.commit(
            lifecycle::Publication::new(&mut generation, &self.request, &[]),
            fence,
            |_| self.verify_current(&prepared.db, fence),
            |db, ()| {
                self.verify_catalog(db)?;
                self.complete(db, verified.iter().map(|file| file.bytes).sum(), false)
            },
        )?;
        self.db.cache_sealed_digests(generation.head(), &outputs);
        // The run writer lock protects the private cache after catalog commit.
        if let Err(error) = fs::remove_dir_all(transfer) {
            warn!("could not remove completed transfer cache: {error}");
        }
        Ok(())
    }

    fn stage(
        &self,
        cached: Vec<CachedFile>,
        admission: &ExecutionResources,
        fence: &Fence<'_>,
    ) -> Result<StagedDownload> {
        let Self { config, run, .. } = *self;
        let fastq = cached
            .iter()
            .try_fold([0; 2], |mut largest, file| {
                let mate = usize::from(file.artifact.artifact_kind == ArtifactKind::FastqR2);
                largest[mate] = largest[mate].max(file.fastq_decoded_lane_bytes?);
                Some(largest)
            })
            .map(|largest| {
                crate::fastq::FastqLimits::try_from(&config.quant)
                    .map(|limits| largest.map(|bytes| limits.bounded_by_lane(bytes)))
            })
            .transpose()?;
        let mut private = BTreeMap::new();
        let cached: Vec<_> = cached
            .into_iter()
            .map(|file| {
                if let Some(source) = file.private_file {
                    private.insert(file.artifact.path.clone(), source);
                }
                file.artifact
            })
            .collect();
        let full_plan = resources::PublicationPlan::inspect(&cached, run, fastq, fence)?;
        self.stage_files(cached, fastq, private, full_plan, admission, fence)
    }

    fn stage_files(
        &self,
        cached: Vec<VerifiedFile>,
        fastq: Option<[crate::fastq::FastqLimits; 2]>,
        mut private: BTreeMap<PathBuf, crate::http_transfer::PrivateTransferFile>,
        full_plan: resources::PublicationPlan,
        admission: &ExecutionResources,
        fence: &Fence<'_>,
    ) -> Result<StagedDownload> {
        let Self { db, paths, run, .. } = *self;
        let request =
            |plan: resources::PublicationPlan| plan.request(&paths.generations_dir, &paths.root);
        let reserve_full = || admission.reserve("publication", request(full_plan)?, fence);
        #[cfg(any(target_os = "linux", target_os = "macos"))]
        let (mut required_private, saved_bytes) =
            private_file_credit(&cached, &private, &paths.generations_dir)?;
        #[cfg(not(any(target_os = "linux", target_os = "macos")))]
        let (mut required_private, saved_bytes) = (BTreeSet::new(), 0);
        let mut publication_plan = resources::PublicationPlan {
            copy_bytes: full_plan.copy_bytes - saved_bytes,
            ..full_plan
        };
        let mut publication = if saved_bytes != 0
            && let Admission::Granted(guard) =
                admission.try_reserve("publication", request(publication_plan)?)?
        {
            fence.check_now()?;
            guard
        } else {
            required_private.clear();
            private.retain(|_, file| !file.is_publication_copy());
            publication_plan = full_plan;
            reserve_full()?
        };
        let generation = Generation::begin(db, OutputGroup::Download)?;
        let output_paths = generation.paths(paths)?;
        let target = output_paths.raw_run_dir(&run.run_accession);
        let stage = |private: &BTreeMap<PathBuf, crate::http_transfer::PrivateTransferFile>,
                     clones: &BTreeSet<PathBuf>| {
            crate::fastq::stage_download_group(
                &cached,
                fastq.map(|limits| (run.library_layout, limits)),
                &target,
                Some(private),
                clones,
                fence,
            )
        };
        if !stage(&private, &required_private)? {
            // No unadmitted copy was written. Give up the speculative file
            // and take the full write allowance before staging again.
            drop(publication);
            private.retain(|_, file| !file.is_publication_copy());
            publication_plan = full_plan;
            publication = reserve_full()?;
            required_private.clear();
            anyhow::ensure!(
                stage(&private, &required_private)?,
                "download staging needs the private transfer file"
            );
        }
        let mut source_versions = Vec::with_capacity(cached.len());
        let mut verified = cached;
        let mut remaining = publication_plan.receipt_bytes;
        for file in &mut verified {
            fence.poll()?;
            source_versions.push(resources::read_json(
                &resources::receipt_path(&file.path),
                &mut remaining,
            )?);
            let name = file.path.file_name().context("download has no basename")?;
            file.path = target.join(name);
        }
        Ok(StagedDownload {
            generation,
            manifest_path: output_paths.manifest_path("download", &run.run_accession),
            verified,
            source_versions,
            publication_plan,
            publication,
        })
    }

    fn write_manifest(
        &self,
        staged: &StagedDownload,
        measurement: &rnaa_runtime::metrics::Measurement,
        fence: &Fence<'_>,
    ) -> Result<Vec<ManifestArtifact>> {
        let Self { config, run, .. } = *self;
        let StagedDownload {
            manifest_path,
            verified,
            source_versions,
            publication_plan,
            publication,
            ..
        } = staged;
        let envelope =
            StageManifest::completed("download", run.run_accession.clone(), now_rfc3339());
        let mut manifest = StageManifest {
            parameters: serde_json::to_value(DownloadParameters {
                request: &self.request,
                request_sha256: &self.digest,
                method: "reqwest",
                http_sources: source_versions.iter().map(|receipt| &receipt.http).collect(),
                resource_execution: DownloadExecution {
                    publication_estimate: publication_plan,
                    publication_reservation: publication.snapshot(),
                    transfers: source_versions.iter().map(|receipt| receipt.resource_execution.as_ref()).collect(),
                },
            })?,
            tool_versions: BTreeMap::from([("native_http".into(), "reqwest-blocking".into())]),
            input_artifacts: select_remote_files(run, config.download.prefer)
                .iter()
                .map(|remote| ManifestArtifact {
                    kind: remote.kind.as_str().into(),
                    path: remote.url.clone(),
                    checksum_type: if remote.md5.is_some() { "md5" } else { "none" }.into(),
                    checksum: remote.md5.clone().unwrap_or_default(),
                    bytes: remote.bytes.unwrap_or_default(),
                })
                .collect(),
            output_artifacts: verified.iter().map(ManifestArtifact::from).collect(),
            notes: vec![
                "Complete run published atomically; HTTP prefix checkpoints remain outside the generation.".into(),
                "Authoritative MD5 is checked when supplied. Local SHA256 alone does not establish the publisher's content identity.".into(),
            ],
            ..envelope
        };
        manifest.set_execution_metrics(measurement)?;
        let witness = ManifestArtifact::write_json_checked(
            ArtifactKind::Manifest.as_str(),
            manifest_path,
            &manifest,
            Some(publication_plan.metadata_bytes),
            fence,
        )?;
        manifest.output_artifacts.push(witness);
        Ok(manifest.output_artifacts)
    }
}

#[cfg(any(target_os = "linux", target_os = "macos"))]
fn private_file_credit(
    cached: &[VerifiedFile],
    private: &BTreeMap<PathBuf, crate::http_transfer::PrivateTransferFile>,
    destination: &Path,
) -> Result<(BTreeSet<PathBuf>, u64)> {
    use std::os::unix::fs::MetadataExt;
    let mut clones = BTreeSet::new();
    let mut saved = 0;
    if !private.is_empty() {
        let device = fs::metadata(destination)?.dev();
        for source in cached {
            if let Some(input) = private.get(&source.path)
                && input.file.metadata()?.dev() == device
            {
                clones.insert(source.path.clone());
                // The payload already occupies disk blocks on this volume.
                // Leave additional space for filesystem metadata.
                saved += source.bytes - source.bytes.div_ceil(64);
            }
        }
    }
    Ok((clones, saved))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_storage::LibraryLayout;
    use sha2::{Digest, Sha256};

    #[test]
    fn generation_copy_rejects_invalid_sizes_and_fastq_digest_mismatches() -> Result<()> {
        let root = tempfile::tempdir()?;
        let original = b"@r\nACGT\n+\nIIII\n";
        let changed = b"@r\nTGCA\n+\nIIII\n";
        for (kind, name, limits) in [
            (
                ArtifactKind::FastqSingle,
                "reads.fastq",
                Some(crate::fastq::FastqLimits::try_from(
                    &ProjectConfig::default().quant,
                )?),
            ),
            (ArtifactKind::Sra, "reads.sra", None),
        ] {
            let path = root.path().join(name);
            let file = VerifiedFile {
                artifact_kind: kind,
                path: path.clone(),
                checksum_type: "sha256".into(),
                checksum: hex::encode(Sha256::digest(original)),
                bytes: original.len() as u64,
                integrity_source: "authoritative_md5+local_sha256".into(),
            };
            let target = root.path().join(format!("published-{name}"));
            let invalid = [
                &original[..original.len() - 1],
                b"@r\nACGT\n+\nIIII\n!".as_slice(),
            ];
            for bytes in invalid
                .into_iter()
                .chain(limits.map(|_| changed.as_slice()))
            {
                fs::write(&path, bytes)?;
                let error = crate::fastq::stage_download_group(
                    std::slice::from_ref(&file),
                    limits.map(|limits| (LibraryLayout::Single, [limits; 2])),
                    &target,
                    None,
                    &BTreeSet::new(),
                    &Fence::never(),
                )
                .unwrap_err();
                assert_eq!(
                    rnaa_storage::error::condition(&error),
                    Some(rnaa_storage::error::Condition::InputChanged)
                );
                assert!(!target.exists());
            }
        }
        Ok(())
    }
}
