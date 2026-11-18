use std::collections::BTreeMap;
use std::fs::{self, File, Metadata};
use std::io::{Read, Seek};
use std::path::Path;

use anyhow::{Context, Result};
use rnaa_runtime::metrics::{self, Counter};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
pub(crate) mod digest_cache;
mod reader;
pub use digest_cache::forget_all as forget_cached_digests;
pub use reader::VerifiedArtifactReader;

#[cfg(unix)]
fn same_observation(left: &Metadata, right: &Metadata) -> bool {
    use std::os::unix::fs::MetadataExt;
    left.is_file()
        && right.is_file()
        && left.dev() == right.dev()
        && left.ino() == right.ino()
        && left.len() == right.len()
        && left.mtime() == right.mtime()
        && left.mtime_nsec() == right.mtime_nsec()
        && left.ctime() == right.ctime()
        && left.ctime_nsec() == right.ctime_nsec()
}

#[cfg(not(unix))]
fn same_observation(left: &Metadata, right: &Metadata) -> bool {
    left.is_file()
        && right.is_file()
        && left.len() == right.len()
        && left.modified().ok() == right.modified().ok()
        && left.created().ok() == right.created().ok()
}

// Read no more than the original length plus one byte. The descriptor and
// pathname must still refer to the observed file after hashing. Filesystem
// timestamp ticks can collide during same-size writes, so a new witness of a
// recently modified file is confirmed by a second bounded pass; a file that was
// settled before reading began cannot be rewritten without a later timestamp.
// Existing witnesses already provide an independent expected digest. Neither
// protocol locks out external writers. Unchanged files are answered from the
// process digest cache without reading (see `digest_cache`).
fn stable_digest<F: FnMut(u64)>(
    path: &Path,
    expected: Option<u64>,
    mut after_read: F,
) -> Result<Option<(String, u64)>> {
    stable_digest_checked(path, expected, |bytes| {
        if bytes > 0 {
            after_read(bytes);
        }
        Ok(())
    })
}

fn stable_digest_checked<F: FnMut(u64) -> Result<()>>(
    path: &Path,
    expected: Option<u64>,
    mut check: F,
) -> Result<Option<(String, u64)>> {
    stable_digest_inspected(path, expected, None, true, |_, bytes| check(bytes))
}

fn stable_digest_inspected<F: FnMut(&[u8], u64) -> Result<()>>(
    path: &Path,
    expected: Option<u64>,
    known_digest: Option<&str>,
    use_cache: bool,
    mut inspect: F,
) -> Result<Option<(String, u64)>> {
    inspect(&[], 0)?;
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
    if use_cache
        && let Some(cached) =
            digest_cache::lookup(path, digest_cache::Algorithm::Sha256, &before_path)
    {
        if known_digest.is_some_and(|known| known != cached) {
            return Ok(None);
        }
        return Ok(Some((cached, before_path.len())));
    }
    let read_started = std::time::SystemTime::now();
    let mut input =
        File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let before = input.metadata()?;
    if !same_observation(&before_path, &before) {
        return Ok(None);
    }
    let mut remaining = before.len();
    let mut hasher = Sha256::new();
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
        hasher.update(&buffer[..read]);
        metrics::add(Counter::Sha256Bytes, read as u64);
        metrics::add_digest_bytes(path, read as u64);
        remaining -= read as u64;
        inspect(&buffer[..read], before.len() - remaining)?;
    }
    if input.read(&mut buffer[..1])? != 0 {
        return Ok(None);
    }
    let checksum = hex::encode(hasher.finalize());
    if let Some(known) = known_digest {
        if checksum != known {
            return Ok(None);
        }
    } else if !digest_cache::settled(&before, read_started) {
        input.rewind()?;
        let mut confirmation = Sha256::new();
        let mut remaining = before.len();
        metrics::inc(Counter::WholeFileDigests);
        while remaining > 0 {
            // Inspection sees the source once; this empty chunk supplies only
            // cancellation/fencing while the independent digest is confirmed.
            inspect(&[], before.len())?;
            let limit = usize::try_from(remaining.min(buffer.len() as u64))?;
            let read = input.read(&mut buffer[..limit])?;
            if read == 0 {
                return Ok(None);
            }
            confirmation.update(&buffer[..read]);
            metrics::add(Counter::Sha256Bytes, read as u64);
            metrics::add_digest_bytes(path, read as u64);
            remaining -= read as u64;
        }
        if input.read(&mut buffer[..1])? != 0 || hex::encode(confirmation.finalize()) != checksum {
            return Ok(None);
        }
    }
    let after = input.metadata()?;
    let after_path = match fs::metadata(path) {
        Ok(metadata) => metadata,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(error) => {
            return Err(error).with_context(|| format!("failed to inspect {}", path.display()));
        }
    };
    if !same_observation(&before, &after) || !same_observation(&before, &after_path) {
        return Ok(None);
    }
    digest_cache::remember(
        path,
        digest_cache::Algorithm::Sha256,
        &before,
        read_started,
        &checksum,
    );
    Ok(Some((checksum, before.len())))
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ManifestArtifact {
    pub kind: String,
    pub path: String,
    pub checksum_type: String,
    pub checksum: String,
    pub bytes: u64,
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

    /// Record the scientific request and its digest.
    pub fn set_request(&mut self, request: &impl Serialize, digest: &str) -> Result<()> {
        self.parameters["request_sha256"] = serde_json::Value::from(digest);
        self.parameters["request"] = serde_json::to_value(request)?;
        Ok(())
    }

    /// Where a shared scientific result was reused from, if it was.
    pub fn shared_result(&self) -> Option<&serde_json::Value> {
        self.parameters.get("shared_result")
    }

    pub fn set_shared_result(&mut self, origin: serde_json::Value) {
        self.parameters["shared_result"] = origin;
    }

    /// Strict local-stage validation; remote download/source manifests are not
    /// eligible because a local digest alone cannot attest their provenance.
    pub fn verify_local_artifacts(&self) -> anyhow::Result<bool> {
        self.verify_local_artifacts_checked(&|| Ok(()))
    }
    pub fn verify_local_artifacts_checked(
        &self,
        check: &impl Fn() -> Result<()>,
    ) -> anyhow::Result<bool> {
        if self.schema_version != 1
            || self.input_artifacts.is_empty()
            || self.output_artifacts.is_empty()
        {
            return Ok(false);
        }
        for artifact in self.input_artifacts.iter().chain(&self.output_artifacts) {
            if !artifact.matches_file_checked(check)? {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

impl ManifestArtifact {
    pub fn snapshot(kind: &str, path: &std::path::Path) -> anyhow::Result<Self> {
        Self::snapshot_with_size(kind, path, None)
    }

    /// Capture stable bytes while allowing the owning job to cancel hashing.
    pub fn snapshot_checked(
        kind: &str,
        path: &Path,
        mut check: impl FnMut() -> Result<()>,
    ) -> Result<Self> {
        Self::snapshot_size_checked(kind, path, None, &mut check)
    }

    /// Inspect the same fixed-size chunks that establish the source digest.
    /// The visitor sees nonempty chunks only; callers finalize streaming parsers
    /// after return. Changed file observations cannot return a valid witness.
    pub fn snapshot_inspected_checked(
        kind: &str,
        path: &Path,
        expected_bytes: Option<u64>,
        mut inspect: impl FnMut(&[u8]) -> Result<()>,
        mut check: impl FnMut() -> Result<()>,
    ) -> Result<Self> {
        let (checksum, bytes) =
            stable_digest_inspected(path, expected_bytes, None, false, |chunk, _| {
                check()?;
                if !chunk.is_empty() {
                    inspect(chunk)?;
                }
                Ok(())
            })?
            .with_context(|| {
                format!(
                    "artifact changed during inspected capture: {}",
                    path.display()
                )
            })?;
        Ok(Self {
            kind: kind.into(),
            path: path.display().to_string(),
            checksum_type: "sha256".into(),
            checksum,
            bytes,
        })
    }

    pub fn snapshot_exact_checked(
        kind: &str,
        path: &Path,
        bytes: u64,
        mut check: impl FnMut() -> Result<()>,
    ) -> Result<Self> {
        Self::snapshot_size_checked(kind, path, Some(bytes), &mut check)
    }

    fn snapshot_size_checked(
        kind: &str,
        path: &Path,
        expected: Option<u64>,
        check: &mut impl FnMut() -> Result<()>,
    ) -> Result<Self> {
        let (checksum, bytes) =
            stable_digest_checked(path, expected, |_| check())?.with_context(|| {
                format!(
                    "artifact changed or is not a regular file: {}",
                    path.display()
                )
            })?;
        Ok(Self {
            kind: kind.into(),
            path: path.display().to_string(),
            checksum_type: "sha256".into(),
            checksum,
            bytes,
        })
    }

    /// Capture a regular file only if it still has the size admitted by the caller.
    pub fn snapshot_exact(kind: &str, path: &std::path::Path, bytes: u64) -> anyhow::Result<Self> {
        Self::snapshot_with_size(kind, path, Some(bytes))
    }

    fn snapshot_with_size(
        kind: &str,
        path: &std::path::Path,
        expected: Option<u64>,
    ) -> anyhow::Result<Self> {
        let (checksum, bytes) = stable_digest(path, expected, |_| {})?.with_context(|| {
            format!(
                "artifact changed, differs from its admitted size, or is not a regular file: {}",
                path.display()
            )
        })?;
        Ok(Self {
            kind: kind.into(),
            path: path.display().to_string(),
            checksum_type: "sha256".into(),
            checksum,
            bytes,
        })
    }
    pub fn matches_file(&self) -> anyhow::Result<bool> {
        let path = std::path::Path::new(&self.path);
        if self.checksum_type != "sha256" {
            return Ok(false);
        }
        Ok(stable_digest_inspected(
            path,
            Some(self.bytes),
            Some(&self.checksum),
            true,
            |_, _| Ok(()),
        )?
        .is_some())
    }

    /// Validate the stable file observation, checking cancellation during hashing.
    pub fn matches_file_checked(&self, mut check: impl FnMut() -> Result<()>) -> Result<bool> {
        if self.checksum_type != "sha256" {
            return Ok(false);
        }
        Ok(stable_digest_inspected(
            Path::new(&self.path),
            Some(self.bytes),
            Some(&self.checksum),
            true,
            |_, _| check(),
        )?
        .is_some())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inspected_capture_visits_the_same_bounded_bytes_as_its_digest() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("input");
        let data = (0..180_000).map(|i| (i % 251) as u8).collect::<Vec<_>>();
        fs::write(&path, &data)?;
        let expected = ManifestArtifact::snapshot("TEST", &path)?;
        let mut hash = Sha256::new();
        let mut bytes = 0;
        let observed = ManifestArtifact::snapshot_inspected_checked(
            "TEST",
            &path,
            Some(data.len() as u64),
            |chunk| {
                assert!(!chunk.is_empty() && chunk.len() <= 64 * 1024);
                bytes += chunk.len();
                hash.update(chunk);
                Ok(())
            },
            || Ok(()),
        )?;
        assert_eq!(bytes, data.len());
        assert_eq!(observed, expected);
        assert_eq!(hex::encode(hash.finalize()), observed.checksum);
        let mut checks = 0;
        let mut inspected = 0;
        let error = ManifestArtifact::snapshot_inspected_checked(
            "TEST",
            &path,
            None,
            |chunk| {
                inspected += chunk.len();
                Ok(())
            },
            || {
                checks += 1;
                // Initial fence plus three source chunks precede confirmation.
                if checks == 5 {
                    anyhow::bail!("cancelled during confirmation");
                }
                Ok(())
            },
        )
        .unwrap_err();
        assert!(error.to_string().contains("cancelled during confirmation"));
        assert_eq!(inspected, data.len());
        assert!(
            ManifestArtifact::snapshot_inspected_checked(
                "TEST",
                &path,
                Some(data.len() as u64 - 1),
                |_| Ok(()),
                || Ok(())
            )
            .is_err()
        );
        let error = ManifestArtifact::snapshot_inspected_checked(
            "TEST",
            &path,
            None,
            |_| anyhow::bail!("cancelled inspection"),
            || Ok(()),
        )
        .unwrap_err();
        assert!(error.to_string().contains("cancelled inspection"));
        let mut changed = false;
        let result = ManifestArtifact::snapshot_inspected_checked(
            "TEST",
            &path,
            None,
            |_| {
                if !changed {
                    changed = true;
                    fs::write(&path, b"short")?;
                }
                Ok(())
            },
            || Ok(()),
        );
        assert!(changed && result.is_err());
        Ok(())
    }

    #[test]
    fn checked_file_verification_propagates_cancellation_during_hashing() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("input");
        fs::write(&path, vec![b'x'; 2 * 1024 * 1024])?;
        let source = ManifestArtifact::snapshot("TEST", &path)?;
        let mut checks = 0;
        let error = source
            .matches_file_checked(|| {
                checks += 1;
                if checks == 3 {
                    anyhow::bail!("cancelled during hash");
                }
                Ok(())
            })
            .unwrap_err();
        assert!(format!("{error:#}").contains("cancelled during hash"));
        assert_eq!(checks, 3);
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
            let mut changed = false;
            let mut observed = 0;
            let result = stable_digest(&path, None, |bytes| {
                observed = bytes;
                if changed {
                    return;
                }
                changed = true;
                match change {
                    "grow" => {
                        use std::io::Write;
                        fs::OpenOptions::new()
                            .append(true)
                            .open(&path)
                            .unwrap()
                            .write_all(b"extra")
                            .unwrap();
                    }
                    "truncate" => fs::write(&path, b"short").unwrap(),
                    "replace" => {
                        let replacement = temp.path().join("replacement");
                        fs::write(&replacement, &original).unwrap();
                        fs::rename(replacement, &path).unwrap();
                    }
                    "rewrite" => fs::write(&path, vec![b'b'; original.len()]).unwrap(),
                    _ => unreachable!(),
                }
            })?;
            assert!(changed, "{change} was not exercised");
            assert!(result.is_none(), "{change} was not detected");
            assert!(
                observed <= original.len() as u64,
                "read beyond the original bound"
            );
        }
        fs::write(&path, &original)?;
        let witness = ManifestArtifact::snapshot("TEST", &path)?;
        assert_eq!(witness.bytes, original.len() as u64);
        assert_eq!(witness.checksum, crate::util::compute_sha256(&path)?);
        assert_eq!(
            ManifestArtifact::snapshot_exact("TEST", &path, witness.bytes)?,
            witness
        );
        assert!(ManifestArtifact::snapshot_exact("TEST", &path, witness.bytes - 1).is_err());
        assert!(witness.matches_file()?);
        fs::remove_file(&path)?;
        assert!(!witness.matches_file()?);
        assert!(ManifestArtifact::snapshot("TEST", &path).is_err());
        Ok(())
    }

    #[test]
    fn verifies_inputs_and_outputs_including_same_size_corruption() -> anyhow::Result<()> {
        let root = tempfile::TempDir::new()?;
        let input = root.path().join("input");
        let output = root.path().join("output");
        std::fs::write(&input, b"source")?;
        std::fs::write(&output, b"result")?;
        let artifact = |path: &std::path::Path| -> anyhow::Result<ManifestArtifact> {
            Ok(ManifestArtifact {
                kind: "TEST".into(),
                path: path.display().to_string(),
                checksum_type: "sha256".into(),
                checksum: crate::util::compute_sha256(path)?,
                bytes: crate::util::file_size(path)?,
            })
        };
        let manifest = StageManifest {
            schema_version: 1,
            stage: "test".into(),
            id: "test".into(),
            started_at: String::new(),
            finished_at: String::new(),
            parameters: serde_json::Value::Null,
            tool_versions: BTreeMap::new(),
            input_artifacts: vec![artifact(&input)?],
            output_artifacts: vec![artifact(&output)?],
            notes: vec![],
        };
        assert!(manifest.verify_local_artifacts()?);
        std::fs::write(&output, b"broken")?;
        assert!(!manifest.verify_local_artifacts()?);
        std::fs::write(&output, b"result")?;
        std::fs::write(&input, b"edited")?;
        assert!(!manifest.verify_local_artifacts()?);
        Ok(())
    }
}
