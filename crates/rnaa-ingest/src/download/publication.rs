//! Complete-copy admission, provenance and atomic generation publication.
use super::*;
use crate::http_transfer::{Checkpoint, TransferExecution};
use rnaa_storage::jobs::lifecycle;
use rnaa_storage::manifest::ArchiveReference;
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
    source: SourceChoice,
    http_sources: Vec<&'a Checkpoint>,
    #[serde(skip_serializing_if = "Option::is_none")]
    library: Option<crate::joined::Library>,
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
    outputs: Vec<ManifestArtifact>,
    source_versions: Vec<TransferReceipt>,
    #[cfg(target_os = "macos")]
    archives: Vec<(ManifestArtifact, crate::http_transfer::PrivateTransferFile)>,
    publication_plan: resources::PublicationPlan,
    publication: ResourceReservation,
    /// The layout that was taken from the number of files, with their reads.
    change: Option<rnaa_storage::layout::LayoutChange>,
    reads: crate::fastq::GroupReads,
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
        let mut staged = self.stage(cached, admission, fence)?;
        let bytes = staged.outputs.iter().map(|file| file.bytes).sum();
        let outputs = self.write_manifest(&mut staged, measurement, fence)?;
        let StagedDownload {
            mut generation,
            source_versions,
            #[cfg(target_os = "macos")]
            archives,
            publication_plan,
            publication,
            change,
            ..
        } = staged;
        #[cfg(target_os = "macos")]
        let archive_references: Vec<_> = archives
            .iter()
            .map(|(output, source)| match &source.hfs {
                Some(proof) => ArchiveReference::from_hfs(output, &source.file, proof),
                None => ArchiveReference::new(output, &source.file),
            })
            .collect();
        #[cfg(not(target_os = "macos"))]
        let archive_references = [];
        drop(source_versions);
        let control = crate::payload_publication::control_bytes(
            &(
                self.run,
                self.config,
                &self.request,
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
                source_verification_bytes: if archive_references.is_empty() {
                    0
                } else {
                    ArchiveReference::EXTRA_WORKING_BYTES
                },
            },
            fence,
            &|bounded, _| self.verify_current(bounded, fence),
        )?;
        // Release the generation's work claim before its retained control.
        let mut generation = generation;
        prepared.commit(
            lifecycle::Publication::new(&mut generation, &self.request, &[])
                .with_archive_references(&archive_references),
            fence,
            |_| self.verify_current(&prepared.db, fence),
            |db, ()| {
                self.verify_catalog(db)?;
                self.complete(db, bytes, false)?;
                self.record_reads(db, change.as_ref())
            },
        )?;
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
        let Self {
            db,
            paths,
            config,
            run,
            ..
        } = *self;
        if cached.len() != self.remotes.len() {
            return Err(Condition::InputChanged
                .with_message("cached download files differ from the selected source list"));
        }
        let fastq = cached
            .iter()
            .try_fold([0; 2], |mut largest, file| {
                let mate = usize::from(file.artifact.kind == ArtifactKind::FastqR2.as_str());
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
                    private.insert(file.artifact.path().to_path_buf(), source);
                }
                file.artifact
            })
            .collect();
        let full_plan = resources::PublicationPlan::inspect(&cached, run, fastq, fence)?;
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
        let reads = std::cell::Cell::default();
        let stage = |private: &mut BTreeMap<PathBuf, crate::http_transfer::PrivateTransferFile>,
                     clones: &BTreeSet<PathBuf>| {
            crate::fastq::stage_download_group(
                &cached,
                fastq.map(|limits| (run.library_layout, limits)),
                &target,
                Some(private),
                clones,
                &reads,
                fence,
            )
        };
        let outputs = if let Some(outputs) = stage(&mut private, &required_private)? {
            outputs
        } else {
            // No unadmitted copy was written. Give up the speculative file
            // and take the full write allowance before staging again.
            drop(publication);
            private.retain(|_, file| !file.is_publication_copy());
            publication_plan = full_plan;
            publication = reserve_full()?;
            required_private.clear();
            stage(&mut private, &required_private)?
                .context("download staging needs the private transfer file")?
        };
        #[cfg(target_os = "macos")]
        let mut archives = Vec::new();
        #[cfg(target_os = "macos")]
        let compare_archives = fastq.is_none()
            && !private.is_empty()
            && rnaa_storage::filesystem::type_name(&target).as_deref() == Some("hfs");
        let mut source_versions = Vec::with_capacity(cached.len());
        let mut remaining = publication_plan.receipt_bytes;
        for ((file, remote), output) in cached.into_iter().zip(&self.remotes).zip(&outputs) {
            fence.poll()?;
            let receipt: TransferReceipt =
                resources::read_json(&resources::receipt_path(file.path()), &mut remaining)?;
            if !receipt.http.matches_completed(remote, output) {
                return Err(Condition::InputChanged.with_message(format_args!(
                    "download transfer receipt differs from the staged file: {}",
                    output.path
                )));
            }
            #[cfg(target_os = "macos")]
            if compare_archives
                && file.kind == ArtifactKind::Sra.as_str()
                && let Some(source) = private.remove(file.path())
            {
                archives.push((output.clone(), source));
            }
            source_versions.push(receipt);
        }
        let reads = reads.get();
        Ok(StagedDownload {
            change: crate::layout::check_files(db, run, &reads)?,
            generation,
            manifest_path: output_paths.manifest_path("download", &run.run_accession),
            outputs,
            source_versions,
            #[cfg(target_os = "macos")]
            archives,
            publication_plan,
            publication,
            reads,
        })
    }

    fn write_manifest(
        &self,
        staged: &mut StagedDownload,
        measurement: &rnaa_runtime::metrics::Measurement,
        fence: &Fence<'_>,
    ) -> Result<Vec<ManifestArtifact>> {
        let run = self.run;
        let joined = staged.reads.joined;
        if let Some(joined) = joined {
            crate::joined::warn_single(&run.run_accession, joined);
        }
        let library = crate::joined::Library::new(self.db, run, joined, staged.change.as_ref())?;
        let publication_plan = &staged.publication_plan;
        let source_versions = &staged.source_versions;
        let envelope =
            StageManifest::completed("download", run.run_accession.clone(), now_rfc3339());
        let mut manifest = StageManifest {
            parameters: serde_json::to_value(DownloadParameters {
                request: &self.request,
                request_sha256: &self.digest,
                method: "reqwest",
                source: SourceChoice::recorded(self.db, run, self.config.download.prefer)?,
                http_sources: source_versions.iter().map(|receipt| &receipt.http).collect(),
                library,
                resource_execution: DownloadExecution {
                    publication_estimate: publication_plan,
                    publication_reservation: staged.publication.snapshot(),
                    transfers: source_versions.iter().map(|receipt| receipt.resource_execution.as_ref()).collect(),
                },
            })?,
            tool_versions: BTreeMap::from([("native_http".into(), "reqwest-blocking".into())]),
            input_artifacts: self.remotes
                .iter()
                .map(|remote| ManifestArtifact {
                    kind: remote.kind.as_str().into(),
                    path: remote.url.clone(),
                    checksum_type: if remote.md5.is_some() { "md5" } else { "none" }.into(),
                    checksum: remote.md5.clone().unwrap_or_default(),
                    bytes: remote.bytes.unwrap_or_default(),
                })
                .collect(),
            output_artifacts: std::mem::take(&mut staged.outputs),
            notes: vec![
                "Complete run published atomically; HTTP prefix checkpoints remain outside the generation.".into(),
                "Authoritative MD5 is checked when supplied. Local SHA256 alone does not establish the publisher's content identity.".into(),
            ],
            ..envelope
        };
        manifest.set_execution_metrics(measurement)?;
        let witness = ManifestArtifact::write_json_checked(
            ArtifactKind::Manifest.as_str(),
            &staged.manifest_path,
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
    cached: &[ManifestArtifact],
    private: &BTreeMap<PathBuf, crate::http_transfer::PrivateTransferFile>,
    destination: &Path,
) -> Result<(BTreeSet<PathBuf>, u64)> {
    use std::os::unix::fs::MetadataExt;
    let mut clones = BTreeSet::new();
    let mut saved = 0;
    if !private.is_empty() {
        let device = fs::metadata(destination)?.dev();
        for source in cached {
            if let Some(input) = private.get(source.path())
                && input.can_clone_or_link()
                && input.file.metadata()?.dev() == device
            {
                clones.insert(source.path().to_path_buf());
                // The payload already occupies disk blocks on this volume.
                // Leave additional space for filesystem metadata.
                saved += source.bytes - source.bytes.div_ceil(64);
            }
        }
    }
    Ok((clones, saved))
}
