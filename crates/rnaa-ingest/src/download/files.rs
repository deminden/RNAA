//! Private verified transfer caches and bounded receipt publication.
use super::*;
use crate::http_transfer::{Checkpoint, TransferExecution};

pub(super) struct CachedFile {
    pub artifact: VerifiedFile,
    pub private_file: Option<crate::http_transfer::PrivateTransferFile>,
    pub fastq_decoded_lane_bytes: Option<u64>,
}

impl CachedFile {
    fn new(
        artifact: VerifiedFile,
        private_file: Option<crate::http_transfer::PrivateTransferFile>,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let fastq_decoded_lane_bytes = artifact
            .artifact_kind
            .is_raw_fastq()
            .then(|| crate::fastq::probe_decoded_lane_bytes(&artifact, fence))
            .transpose()?;
        Ok(Self {
            artifact,
            private_file,
            fastq_decoded_lane_bytes,
        })
    }
}

#[derive(serde::Deserialize)]
struct CacheReceipt {
    source: RemoteFile,
    artifact: ManifestArtifact,
    http: Checkpoint,
    #[serde(rename = "resource_execution")]
    _resource_execution: Option<TransferExecution>,
}

pub(super) fn verify_existing_or_download(
    remote: &RemoteFile,
    target: &Path,
    part: &Path,
    publication_directory: &Path,
    config: &rnaa_storage::config::DownloadConfig,
    admission: &rnaa_storage::resources::ExecutionResources,
    fence: &Fence<'_>,
) -> Result<CachedFile> {
    let cap = resources::receipt_cap(remote, target)?;
    let verification = resources::verify_request(cap, target)?;
    let guard = admission.reserve("verify", verification.clone(), fence)?;
    let receipt_path = resources::receipt_path(target);
    let mut remaining = cap;
    if let Ok(receipt) = resources::read_json(&receipt_path, &mut remaining)
        && let Some(artifact) = verify_completed_cache(remote, target, receipt, config, fence)?
    {
        return CachedFile::new(artifact, None, fence);
    }
    drop(guard);
    let transfer =
        crate::http_transfer::Target::new(&remote.url, part, remote.md5.as_deref(), remote.bytes)
            .with_publication_directory(publication_directory);
    let transfer = crate::http_transfer::download(transfer, config, admission, fence)?;
    let _guard = admission.reserve("verify", verification, fence)?;
    let kind = artifact_kind(remote);
    let mut artifact = transfer.artifact(kind.as_str(), part);
    // Generation publication authenticates the bytes against the HTTP digest.
    let metadata = fs::symlink_metadata(part)?;
    if !metadata.is_file() || metadata.len() != artifact.bytes {
        bail!("downloaded file failed verification");
    }
    fence.check_now()?;
    fs::rename(part, target).with_context(|| {
        format!(
            "failed to publish private download cache {}",
            target.display()
        )
    })?;
    #[cfg(target_os = "macos")]
    if transfer.private_file.is_some() {
        protect_completed_snapshot(target, artifact.bytes)?;
    }
    artifact.path = target.display().to_string();
    write_json_pretty_fenced(
        &receipt_path,
        &json!({"source":remote,
            "artifact":artifact,
            "http":transfer.receipt(),
            "resource_execution":transfer.execution,
        }),
        Some(cap),
        fence,
    )?;
    crate::http_transfer::remove_checkpoint(part, fence)?;
    CachedFile::new(
        verified_file(remote, target, artifact.checksum, artifact.bytes),
        transfer.private_file,
        fence,
    )
}

fn verify_completed_cache(
    remote: &RemoteFile,
    path: &Path,
    receipt: CacheReceipt,
    config: &rnaa_storage::config::DownloadConfig,
    fence: &Fence<'_>,
) -> Result<Option<VerifiedFile>> {
    let CacheReceipt {
        source,
        mut artifact,
        http,
        ..
    } = receipt;
    if source != *remote
        || artifact.kind != artifact_kind(remote).as_str()
        || !http.matches_completed(remote, &artifact)
    {
        return Ok(None);
    }
    if let Some(md5) = remote.md5.as_deref() {
        return Ok(verify_publisher_file(remote, path, md5, fence)?
            .filter(|file| file.checksum == artifact.checksum && file.bytes == artifact.bytes));
    }
    // A stale origin version makes the entire cached body irrelevant. For a
    // current version, authenticate the local file against the recorded SHA-256.
    if !fs::metadata(path)
        .is_ok_and(|metadata| metadata.is_file() && metadata.len() == artifact.bytes)
        || crate::http_transfer::validate_saved_version(remote, &artifact, &http, config, fence)?
            .is_none()
    {
        return Ok(None);
    }
    artifact.path = path.display().to_string();
    Ok(artifact
        .matches_file_checked(fence)?
        .then(|| verified_file(remote, path, artifact.checksum, artifact.bytes)))
}

#[cfg(target_os = "macos")]
fn protect_completed_snapshot(path: &Path, bytes: u64) -> Result<()> {
    use rnaa_storage::filesystem::{open_read_only, set_read_only};
    use std::os::unix::fs::MetadataExt;

    let file = open_read_only(path)?;
    let observed = file.metadata()?;
    if observed.is_file() && observed.nlink() == 1 && observed.len() == bytes {
        set_read_only(&file, observed.permissions())?;
        file.sync_all()?;
    }
    Ok(())
}

pub(super) fn verify_publisher_file(
    remote: &RemoteFile,
    path: &Path,
    md5: &str,
    fence: &Fence<'_>,
) -> Result<Option<VerifiedFile>> {
    Ok(ManifestArtifact::snapshot_matching_md5_checked(
        artifact_kind(remote).as_str(),
        path,
        remote.bytes,
        md5,
        fence,
    )?
    .map(|artifact| verified_file(remote, path, artifact.checksum, artifact.bytes)))
}

pub(super) fn artifact_kind(remote: &RemoteFile) -> ArtifactKind {
    match remote.kind {
        RemoteFileKind::FastqR1 => ArtifactKind::FastqR1,
        RemoteFileKind::FastqR2 => ArtifactKind::FastqR2,
        RemoteFileKind::Fastq => ArtifactKind::FastqSingle,
        RemoteFileKind::Sra | RemoteFileKind::Submitted => ArtifactKind::Sra,
    }
}

pub(super) fn verified_file(
    remote: &RemoteFile,
    path: &Path,
    checksum: String,
    bytes: u64,
) -> VerifiedFile {
    let integrity_source = if remote.md5.is_some() {
        "authoritative_md5+local_sha256"
    } else if remote.bytes.is_some() {
        "remote_size+local_sha256"
    } else {
        "local_sha256_only"
    };
    VerifiedFile {
        artifact_kind: artifact_kind(remote),
        path: path.to_path_buf(),
        checksum_type: "sha256".into(),
        checksum,
        bytes,
        integrity_source: integrity_source.into(),
    }
}
