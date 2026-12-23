use std::collections::BTreeMap;
use std::fs::{self, File, Metadata};
use std::io::{Read, Seek};
use std::path::Path;

use crate::{ArtifactKind, Fence, error::Condition, fingerprint::StageRequest};
use anyhow::{Context, Result};
pub use md5::Md5;
use rnaa_runtime::file_identity::same_observation;
use rnaa_runtime::metrics::{self, Counter};
use serde::{Deserialize, Serialize};
use sha2::Digest;
pub use sha2::Sha256;
mod archive_reference;
pub(crate) mod digest_cache;
pub mod digest_store;
#[cfg(target_os = "macos")]
mod hfs_write;
#[cfg(any(target_os = "linux", target_os = "macos"))]
mod private_publication;
mod reader;
pub use archive_reference::ArchiveReference;
use digest_cache::Algorithm;
pub use digest_cache::with_uncached_digests;
#[cfg(target_os = "macos")]
pub use hfs_write::HfsWriteProof;
#[cfg(any(target_os = "linux", target_os = "macos"))]
pub use private_publication::PrivatePublication;
pub use reader::VerifiedArtifactReader;

mod file_digest {
    use super::*;

    pub trait FileDigest: Digest {
        const ALGORITHM: Algorithm;
        const COUNTER: Counter;
    }

    impl FileDigest for Sha256 {
        const ALGORITHM: Algorithm = Algorithm::Sha256;
        const COUNTER: Counter = Counter::Sha256Bytes;
    }

    impl FileDigest for Md5 {
        const ALGORITHM: Algorithm = Algorithm::Md5;
        const COUNTER: Counter = Counter::Md5Bytes;
    }
}
use file_digest::FileDigest;

/// Compute a stable lowercase checksum with `Sha256` or `Md5`.
pub fn file_checksum<D: FileDigest>(path: &Path) -> Result<String> {
    stable_digest::<D>(path, None, None, &Fence::never())?
        .map(|(digest, _)| digest)
        .with_context(|| {
            format!(
                "could not checksum a stable regular file: {}",
                path.display()
            )
        })
}

pub(crate) fn matches_sha256_checked(
    path: &Path,
    checksum: &str,
    bytes: Option<u64>,
    fence: &Fence<'_>,
) -> Result<bool> {
    Ok(stable_digest::<Sha256>(path, bytes, Some(KnownDigest::Sha256(checksum)), fence)?.is_some())
}

// Read no more than the original length plus one byte. The descriptor and
// pathname must still refer to the observed file after hashing. Filesystem
// timestamp ticks can collide during same-size writes, so a new witness needs
// confirmation when the original observation may still be in its change tick.
// Existing witnesses already provide an independent expected digest. Neither
// protocol locks out external writers. Unchanged files are answered from the
// process digest cache without reading (see `digest_cache`).
#[derive(Clone, Copy)]
enum KnownDigest<'a> {
    Sha256(&'a str),
    PublisherMd5(&'a str),
}

fn stable_digest<D: FileDigest>(
    path: &Path,
    expected: Option<u64>,
    known_digest: Option<KnownDigest<'_>>,
    fence: &Fence<'_>,
) -> Result<Option<(String, u64)>> {
    fence.poll()?;
    let before_path = match fs::metadata(path) {
        Ok(metadata) if metadata.is_file() => metadata,
        Ok(_) => return Ok(None),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(error) => {
            return Err(error).with_context(|| format!("failed to inspect {}", path.display()));
        }
    };
    if expected.is_some_and(|size| size != before_path.len()) {
        return Ok(None);
    }
    if let Some(cached) = digest_cache::lookup(path, D::ALGORITHM, &before_path) {
        let matches = match known_digest {
            Some(KnownDigest::PublisherMd5(known)) => {
                digest_cache::lookup(path, Algorithm::Md5, &before_path)
                    .map(|md5| md5.eq_ignore_ascii_case(known))
            }
            Some(KnownDigest::Sha256(known)) => Some(known == cached),
            None => Some(true),
        };
        if let Some(matches) = matches {
            return Ok(matches.then_some((cached, before_path.len())));
        }
    }
    let read_started = digest_cache::DigestStart::now();
    let mut input =
        File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let before = input.metadata()?;
    if !same_observation(&before_path, &before) {
        return Ok(None);
    }
    Ok(
        digest_opened::<D>(&mut input, path, &before, read_started, known_digest, fence)?
            .map(|checksum| (checksum, before.len())),
    )
}

fn digest_opened<D: FileDigest>(
    input: &mut File,
    path: &Path,
    before: &Metadata,
    read_started: digest_cache::DigestStart,
    known_digest: Option<KnownDigest<'_>>,
    fence: &Fence<'_>,
) -> Result<Option<String>> {
    let mut md5 = matches!(known_digest, Some(KnownDigest::PublisherMd5(_))).then(Md5::new);
    let Some(checksum) = digest_pass::<D>(input, path, before.len(), fence, md5.as_mut())? else {
        return Ok(None);
    };
    let identity = digest_cache::reusable_identity(path, before, read_started);
    let md5 = md5.map(|md5| hex::encode(md5.finalize()));
    if let Some(expected) = known_digest {
        let matches = match expected {
            KnownDigest::Sha256(known) => checksum == known,
            KnownDigest::PublisherMd5(known) => md5
                .as_ref()
                .is_some_and(|found| found.eq_ignore_ascii_case(known)),
        };
        if !matches {
            return Ok(None);
        }
    } else if identity.is_none()
        && !confirm_digest::<D>(input, path, before.len(), &checksum, fence)?
    {
        return Ok(None);
    }
    if !observation_is_current(input, path, before)? {
        return Ok(None);
    }
    if let Some(identity) = identity {
        digest_cache::remember(path, D::ALGORITHM, identity, &checksum);
        if let Some(md5) = md5 {
            digest_cache::remember(path, Algorithm::Md5, identity, &md5);
        }
    }
    Ok(Some(checksum))
}

fn confirm_digest<D: FileDigest>(
    input: &mut File,
    path: &Path,
    bytes: u64,
    checksum: &str,
    fence: &Fence<'_>,
) -> Result<bool> {
    input.rewind()?;
    Ok(digest_pass::<D>(input, path, bytes, fence, None)?.is_some_and(|digest| digest == checksum))
}

fn digest_pass<D: FileDigest>(
    input: &mut File,
    path: &Path,
    bytes: u64,
    fence: &Fence<'_>,
    mut md5: Option<&mut Md5>,
) -> Result<Option<String>> {
    let mut hash = D::new();
    let class = metrics::digest_byte_counter(path);
    let mut remaining = bytes;
    let mut buffer = [0_u8; 64 * 1024];
    metrics::inc(Counter::WholeFileDigests);
    while remaining > 0 {
        let limit = usize::try_from(remaining.min(buffer.len() as u64))?;
        let read = input
            .read(&mut buffer[..limit])
            .with_context(|| format!("failed to read {}", path.display()))?;
        if read == 0 {
            return Ok(None);
        }
        if let Some(counter) = class {
            metrics::add(counter, read as u64);
        }
        remaining -= read as u64;
        fence.poll()?;
        let chunk = &buffer[..read];
        hash.update(chunk);
        metrics::add(D::COUNTER, read as u64);
        if let Some(md5) = md5.as_deref_mut() {
            md5.update(chunk);
            metrics::add(Counter::Md5Bytes, read as u64);
        }
    }
    let finished = input.read(&mut buffer[..1])? == 0;
    fence.poll()?;
    Ok(finished.then(|| hex::encode(hash.finalize())))
}

fn observation_is_current(input: &File, path: &Path, before: &Metadata) -> Result<bool> {
    let named = match fs::metadata(path) {
        Ok(metadata) => metadata,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(false),
        Err(error) => {
            return Err(error).with_context(|| format!("failed to inspect {}", path.display()));
        }
    };
    Ok(same_observation(before, &named) && same_observation(before, &input.metadata()?))
}

#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ManifestArtifact {
    pub kind: String,
    pub path: String,
    pub checksum_type: String,
    pub checksum: String,
    pub bytes: u64,
}

impl ManifestArtifact {
    pub fn path(&self) -> &Path {
        Path::new(&self.path)
    }

    pub fn at_path(&self, path: &Path) -> Self {
        Self {
            path: path.display().to_string(),
            ..self.clone()
        }
    }

    pub fn with_kind(&self, kind: &str) -> Self {
        Self {
            kind: kind.into(),
            ..self.clone()
        }
    }

    pub fn is_raw_fastq(&self) -> bool {
        ArtifactKind::is_raw_fastq_name(&self.kind)
    }

    pub fn is_trimmed_fastq(&self) -> bool {
        ArtifactKind::is_trimmed_fastq_name(&self.kind)
    }

    /// Compare the recorded bytes independently of the payload's role and location.
    pub fn same_content(&self, other: &Self) -> bool {
        self.bytes == other.bytes
            && self.checksum_type == other.checksum_type
            && self.checksum == other.checksum
    }

    pub fn same_file_identity(&self, other: &Self) -> bool {
        self.path == other.path && self.same_content(other)
    }
}

impl From<crate::ArtifactRecord> for ManifestArtifact {
    fn from(record: crate::ArtifactRecord) -> Self {
        Self {
            kind: record.kind.as_str().into(),
            path: record.path,
            checksum_type: record.checksum_type,
            checksum: record.checksum,
            bytes: record.bytes,
        }
    }
}

impl From<&crate::ArtifactRecord> for ManifestArtifact {
    fn from(record: &crate::ArtifactRecord) -> Self {
        Self {
            kind: record.kind.as_str().into(),
            path: record.path.clone(),
            checksum_type: record.checksum_type.clone(),
            checksum: record.checksum.clone(),
            bytes: record.bytes,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StageManifest {
    pub schema_version: u32,
    pub stage: String,
    pub id: String,
    pub started_at: String,
    pub finished_at: String,
    pub parameters: serde_json::Value,
    pub tool_versions: BTreeMap<String, String>,
    pub input_artifacts: Vec<ManifestArtifact>,
    pub output_artifacts: Vec<ManifestArtifact>,
    pub notes: Vec<String>,
}

impl StageManifest {
    const SCHEMA_VERSION: u32 = 1;

    /// Build the current manifest envelope for a completed stage.
    pub fn completed(stage: impl Into<String>, id: impl Into<String>, started_at: String) -> Self {
        Self {
            schema_version: Self::SCHEMA_VERSION,
            stage: stage.into(),
            id: id.into(),
            started_at,
            finished_at: crate::util::now_rfc3339(),
            parameters: serde_json::Value::Null,
            tool_versions: BTreeMap::new(),
            input_artifacts: Vec::new(),
            output_artifacts: Vec::new(),
            notes: Vec::new(),
        }
    }

    /// Require the current manifest schema and the expected producer identity.
    pub fn matches_identity(&self, stage: &str, id: &str) -> bool {
        self.schema_version == Self::SCHEMA_VERSION && self.stage == stage && self.id == id
    }

    /// Decode the fields used by a stage without copying the parameter document.
    pub fn decode_parameters<'a, T: Deserialize<'a>>(&'a self) -> serde_json::Result<T> {
        T::deserialize(&self.parameters)
    }

    /// Merge typed fields into an existing stage parameter object.
    pub fn extend_parameters(&mut self, fields: &impl Serialize) -> Result<()> {
        let serde_json::Value::Object(fields) = serde_json::to_value(fields)? else {
            anyhow::bail!("stage manifest parameter update requires an object");
        };
        if self.parameters.is_null() {
            self.parameters = serde_json::Value::Object(fields);
            return Ok(());
        }
        self.parameters
            .as_object_mut()
            .context("stage manifest parameters require an object")?
            .extend(fields);
        Ok(())
    }

    /// Attach execution counters outside the nested scientific request.
    pub fn set_execution_metrics(
        &mut self,
        measurement: &rnaa_runtime::metrics::Measurement,
    ) -> Result<()> {
        self.parameters["execution_metrics"] = serde_json::to_value(measurement.execution())?;
        Ok(())
    }

    /// The SHA-256 of the scientific request this output answers, if recorded.
    pub fn request_sha256(&self) -> Option<&str> {
        self.parameters.get("request_sha256")?.as_str()
    }

    /// The recorded scientific request, if any.
    pub fn request(&self) -> Option<&serde_json::Value> {
        self.parameters.get("request")
    }

    /// True when the manifest records exactly `request` with digest `digest`.
    pub fn records_request(&self, request: &impl Serialize, digest: &str) -> Result<bool> {
        Ok(self.request_sha256() == Some(digest)
            && self.request() == Some(&serde_json::to_value(request)?))
    }

    /// Decode a saved request only if its fields and canonical digest match.
    pub fn verified_request<'a, P: Deserialize<'a> + Serialize>(
        &'a self,
    ) -> Result<Option<StageRequest<P>>> {
        let Some(request) = self
            .request()
            .and_then(|value| StageRequest::deserialize(value).ok())
        else {
            return Ok(None);
        };
        Ok(self
            .records_request(&request, &request.digest()?)?
            .then_some(request))
    }

    /// Record the scientific request and its digest.
    pub fn set_request(&mut self, request: &impl Serialize, digest: &str) -> Result<()> {
        #[derive(Serialize)]
        struct RecordedRequest<'a, T> {
            request_sha256: &'a str,
            request: &'a T,
        }
        self.extend_parameters(&RecordedRequest {
            request_sha256: digest,
            request,
        })
    }

    /// Where a shared scientific result was reused from, if it was.
    pub fn shared_result(&self) -> Option<&serde_json::Value> {
        self.parameters.get("shared_result")
    }
}

impl ManifestArtifact {
    /// Build an artifact with the supplied byte count and SHA-256 digest.
    pub fn from_sha256(kind: &str, path: &Path, checksum: String, bytes: u64) -> Self {
        Self {
            kind: kind.into(),
            path: path.display().to_string(),
            checksum_type: "sha256".into(),
            checksum,
            bytes,
        }
    }

    pub fn from_digest(kind: &str, path: &Path, digest: crate::util::ByteDigest) -> Self {
        Self::from_sha256(kind, path, digest.sha256, digest.bytes)
    }

    pub fn write_json_checked(
        kind: &str,
        path: &Path,
        value: &(impl Serialize + ?Sized),
        maximum: Option<u64>,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        Self::write_json_encoding(
            kind,
            path,
            value,
            maximum.unwrap_or(u64::MAX),
            rnaa_runtime::json::Layout::Pretty,
            fence,
        )
    }

    pub fn write_json_encoding(
        kind: &str,
        path: &Path,
        value: &(impl Serialize + ?Sized),
        maximum: u64,
        layout: rnaa_runtime::json::Layout,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let encoded = crate::util::write_json_encoding_fenced(path, value, maximum, layout, fence)?;
        Ok(Self::from_digest(kind, path, encoded))
    }

    pub fn snapshot(kind: &str, path: &std::path::Path) -> anyhow::Result<Self> {
        Self::snapshot_checked(kind, path, &Fence::never())
    }

    /// Capture stable bytes while allowing the owning job to cancel hashing.
    pub fn snapshot_checked(kind: &str, path: &Path, fence: &Fence<'_>) -> Result<Self> {
        Self::snapshot_size_checked(kind, path, None, fence)
    }

    /// Verify the publisher checksum and capture a SHA-256 of the same bytes.
    pub fn snapshot_matching_md5_checked(
        kind: &str,
        path: &Path,
        expected_bytes: Option<u64>,
        expected_md5: &str,
        fence: &Fence<'_>,
    ) -> Result<Option<Self>> {
        Ok(stable_digest::<Sha256>(
            path,
            expected_bytes,
            Some(KnownDigest::PublisherMd5(expected_md5)),
            fence,
        )?
        .map(|(checksum, bytes)| Self::from_sha256(kind, path, checksum, bytes)))
    }

    pub fn snapshot_exact_checked(
        kind: &str,
        path: &Path,
        bytes: u64,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        Self::snapshot_size_checked(kind, path, Some(bytes), fence)
    }

    fn snapshot_size_checked(
        kind: &str,
        path: &Path,
        expected: Option<u64>,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let Some((checksum, bytes)) = stable_digest::<Sha256>(path, expected, None, fence)? else {
            let error = if path.exists() {
                anyhow::anyhow!(
                    "artifact changed or is not a regular file: {}",
                    path.display()
                )
            } else {
                anyhow::anyhow!("file not found: {}", path.display())
            };
            return Err(if expected.is_some() {
                crate::error::tag(error, Condition::InputChanged)
            } else {
                error
            });
        };
        Ok(Self::from_sha256(kind, path, checksum, bytes))
    }

    pub fn matches_file(&self) -> anyhow::Result<bool> {
        self.matches_file_checked(&Fence::never())
    }

    /// Validate the stable file observation, checking cancellation during hashing.
    pub fn matches_file_checked(&self, fence: &Fence<'_>) -> Result<bool> {
        if self.checksum_type != "sha256" {
            return Ok(false);
        }
        matches_sha256_checked(
            Path::new(&self.path),
            &self.checksum,
            Some(self.bytes),
            fence,
        )
    }

    /// Require that the file still matches this witness, with a diagnostic on mismatch.
    pub fn require_current(
        &self,
        fence: &Fence<'_>,
        message: impl std::fmt::Display,
    ) -> Result<()> {
        if !self.matches_file_checked(fence)? {
            return Err(Condition::InputChanged.with_message(message));
        }
        Ok(())
    }

    /// Authenticate the descriptor used by a random-access reader and return
    /// the observation that reader must continue to check. The file is rewound.
    pub fn open_verified_file(&self, fence: &crate::Fence<'_>) -> Result<(File, Metadata)> {
        self.open_verified_file_with(fence, |path| File::open(path))
    }

    pub(crate) fn open_verified_file_with(
        &self,
        fence: &crate::Fence<'_>,
        open: impl FnOnce(&Path) -> std::io::Result<File>,
    ) -> Result<(File, Metadata)> {
        fence.poll()?;
        let path = Path::new(&self.path);
        if self.checksum_type != "sha256" {
            anyhow::bail!("artifact reader requires a SHA-256 witness");
        }
        let read_started = digest_cache::DigestStart::now();
        let mut file = open(path).with_context(|| format!("failed to open {}", path.display()))?;
        let opened = file.metadata()?;
        if !opened.is_file() || opened.len() != self.bytes {
            return Err(Condition::InputChanged.with_message(format_args!(
                "artifact changed before reading: {}",
                self.path
            )));
        }
        fence.poll()?;
        let valid = if let Some(cached) =
            digest_cache::lookup(path, digest_cache::Algorithm::Sha256, &opened)
        {
            cached == self.checksum && observation_is_current(&file, path, &opened)?
        } else {
            let digest = digest_opened::<Sha256>(
                &mut file,
                path,
                &opened,
                read_started,
                Some(KnownDigest::Sha256(&self.checksum)),
                fence,
            )?;
            file.rewind()?;
            digest.is_some()
        };
        if !valid {
            return Err(Condition::InputChanged.with_message(format_args!(
                "artifact changed or differs from its witness: {}",
                self.path
            )));
        }
        Ok((file, opened))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::error::{Condition, condition};
    use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

    #[test]
    fn reference_prefix_capture_uses_the_digest_of_the_entire_file() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("input");
        let data = (0..180_000).map(|i| (i % 251) as u8).collect::<Vec<_>>();
        fs::write(&path, &data)?;
        let expected = ManifestArtifact::snapshot("TEST", &path)?;
        let prefix =
            || ManifestArtifact::snapshot_prefix_checked::<3>("TEST", &path, &Fence::never());
        assert_eq!(
            with_uncached_digests(prefix)?,
            (expected.clone(), [0, 1, 2])
        );
        if let Some(identity) = digest_cache::FileIdentity::of(&fs::metadata(&path)?) {
            digest_cache::remember(
                &path,
                digest_cache::Algorithm::Sha256,
                identity,
                &expected.checksum,
            );
        }
        assert_eq!(prefix()?, (expected, [0, 1, 2]));
        fs::write(&path, b"x")?;
        assert_eq!(prefix()?.1, [b'x', 0, 0]);
        Ok(())
    }

    #[test]
    fn checked_file_verification_propagates_cancellation_during_hashing() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("input");
        fs::write(&path, vec![b'x'; 2 * 1024 * 1024])?;
        let source = ManifestArtifact::snapshot("TEST", &path)?;
        let checks = AtomicUsize::new(0);
        let probe = || {
            if checks.fetch_add(1, Relaxed) >= 2 {
                return Err(Condition::Cancelled.into());
            }
            Ok(())
        };
        let fence = Fence::unthrottled(&probe);
        let error = with_uncached_digests(|| source.matches_file_checked(&fence)).unwrap_err();
        assert_eq!(condition(&error), Some(Condition::Cancelled));
        assert!(source.matches_file()?);
        Ok(())
    }

    #[test]
    #[cfg(unix)]
    fn snapshots_reject_growth_truncation_and_path_replacement_during_reads() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let path = temp.path().join("input");
        let original = vec![b'a'; 128 * 1024];
        for change in ["grow", "truncate", "replace", "rewrite"] {
            fs::write(&path, &original)?;
            let checks = AtomicUsize::new(0);
            let probe = || {
                // The second poll occurs after the first chunk was read.
                if checks.fetch_add(1, Relaxed) != 1 {
                    return Ok(());
                }
                match change {
                    "grow" => {
                        use std::io::Write;
                        fs::OpenOptions::new()
                            .append(true)
                            .open(&path)?
                            .write_all(b"extra")?;
                    }
                    "truncate" => fs::write(&path, b"short")?,
                    "replace" => {
                        let replacement = temp.path().join("replacement");
                        fs::write(&replacement, &original)?;
                        fs::rename(replacement, &path)?;
                    }
                    "rewrite" => fs::write(&path, vec![b'b'; original.len()])?,
                    _ => unreachable!(),
                }
                Ok(())
            };
            let fence = Fence::unthrottled(&probe);
            let result =
                with_uncached_digests(|| stable_digest::<Sha256>(&path, None, None, &fence))?;
            assert!(checks.load(Relaxed) >= 2, "{change} was not exercised");
            assert!(result.is_none(), "{change} was not detected");
        }
        fs::write(&path, &original)?;
        let witness = ManifestArtifact::snapshot("TEST", &path)?;
        assert_eq!(witness.bytes, original.len() as u64);
        assert_eq!(
            witness.checksum,
            crate::util::file_checksum::<crate::util::Sha256>(&path)?
        );
        assert_eq!(
            ManifestArtifact::snapshot_exact_checked(
                "TEST",
                &path,
                witness.bytes,
                &Fence::never()
            )?,
            witness
        );
        assert!(
            ManifestArtifact::snapshot_exact_checked(
                "TEST",
                &path,
                witness.bytes - 1,
                &Fence::never()
            )
            .is_err()
        );
        assert!(witness.matches_file()?);
        fs::remove_file(&path)?;
        assert!(!witness.matches_file()?);
        assert!(ManifestArtifact::snapshot("TEST", &path).is_err());
        Ok(())
    }

    #[test]
    fn witness_detects_same_size_corruption() -> anyhow::Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("artifact");
        fs::write(&path, b"source")?;
        let witness = ManifestArtifact::snapshot("TEST", &path)?;
        assert!(witness.matches_file()?);
        fs::write(&path, b"broken")?;
        assert!(!witness.matches_file()?);
        Ok(())
    }
}
