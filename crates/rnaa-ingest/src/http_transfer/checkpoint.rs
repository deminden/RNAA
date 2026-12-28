//! The durable prefix of a transfer and its receipt.
use super::*;

pub(super) const CHECKPOINT_METADATA_LIMIT: u64 = 1024 * 1024;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Checkpoint {
    pub(super) schema_version: u32,
    pub(super) url: String,
    #[serde(deserialize_with = "Deserialize::deserialize")]
    pub(super) expected_md5: Option<String>,
    #[serde(deserialize_with = "Deserialize::deserialize")]
    pub(super) expected_bytes: Option<u64>,
    pub(super) effective_url: String,
    #[serde(deserialize_with = "Deserialize::deserialize")]
    pub(super) etag: Option<String>,
    #[serde(deserialize_with = "Deserialize::deserialize")]
    pub(super) last_modified: Option<String>,
    #[serde(deserialize_with = "Deserialize::deserialize")]
    pub(super) total_bytes: Option<u64>,
    pub(super) committed_bytes: u64,
    pub(super) prefix_sha256: String,
}

pub(super) struct TransferDigests {
    pub(super) sha256: Sha256,
    md5: Option<Md5>,
    digest_class: Option<Counter>,
}

impl TransferDigests {
    fn new(path: &Path, expected_md5: Option<&str>) -> Self {
        Self {
            sha256: Sha256::new(),
            md5: expected_md5.map(|_| Md5::new()),
            digest_class: metrics::digest_byte_counter(path),
        }
    }

    pub(super) fn update(&mut self, bytes: &[u8]) {
        self.sha256.update(bytes);
        metrics::add(Counter::Sha256Bytes, bytes.len() as u64);
        if let Some(md5) = &mut self.md5 {
            md5.update(bytes);
            metrics::add(Counter::Md5Bytes, bytes.len() as u64);
        }
        // A single traversal supplies both digest algorithms.
        if let Some(counter) = self.digest_class {
            metrics::add(counter, bytes.len() as u64);
        }
    }

    pub(super) fn matches_md5(&self, expected: Option<&str>) -> bool {
        expected.is_none_or(|expected| {
            self.md5.as_ref().is_some_and(|md5| {
                hex::encode(md5.clone().finalize()).eq_ignore_ascii_case(expected)
            })
        })
    }
}

pub(super) fn sidecar(part: &Path) -> PathBuf {
    part.with_added_extension("rnaa-resume.json")
}

pub(super) fn digest(hash: &Sha256) -> String {
    hex::encode(hash.clone().finalize())
}

#[cfg(test)]
pub(super) fn hash_prefix(path: &Path, bytes: u64) -> Result<Sha256> {
    let fence = &Fence::never();
    let control = Transfer::new(fence, &DownloadConfig::default())?;
    Ok(
        hash_prefix_checked(&mut File::open(path)?, path, bytes, None, &control)?
            .context("resume prefix is unreadable or truncated")?
            .sha256,
    )
}

pub(super) fn hash_prefix_checked(
    file: &mut impl Read,
    path: &Path,
    bytes: u64,
    md5: Option<&str>,
    control: &Transfer<'_>,
) -> Result<Option<TransferDigests>> {
    let mut input = file.take(bytes);
    let mut hasher = TransferDigests::new(path, md5);
    let mut buffer = [0_u8; 65536];
    let mut total = 0_u64;
    loop {
        control.poll()?;
        let Ok(count) = input.read(&mut buffer) else {
            return Ok(None);
        };
        if count == 0 {
            break;
        }
        hasher.update(&buffer[..count]);
        total += count as u64;
    }
    Ok((total == bytes).then_some(hasher))
}

pub(super) struct TransferState {
    pub(super) hash: TransferDigests,
    pub(super) output: Option<TransferOutput>,
}

pub(super) type PendingPrefix = Option<(Option<Checkpoint>, TransferState)>;

impl TransferState {
    pub(super) fn empty(part: &Path, md5: Option<&str>) -> Self {
        Self {
            hash: TransferDigests::new(part, md5),
            output: None,
        }
    }
}

pub(super) fn keep_private_prefix(
    pending: &mut PendingPrefix,
    saved: Checkpoint,
    hash: TransferDigests,
    output: TransferOutput,
) {
    if output.is_private()
        && saved.committed_bytes > 0
        && (saved.expected_md5.is_some() || saved.validator().is_some())
    {
        *pending = Some((
            Some(saved),
            TransferState {
                hash,
                output: Some(output),
            },
        ));
    }
}

pub(super) fn load_prefix(
    target: &Target<'_>,
    control: &Transfer<'_>,
    scan: &mut ResourceReservation,
) -> Result<(Option<Checkpoint>, TransferState)> {
    let Target {
        url,
        part,
        md5,
        expected_bytes: bytes,
        private_output,
        ..
    } = *target;
    let saved = checkpoint_bytes(part)
        .ok()
        .and_then(|raw| serde_json::from_slice::<Checkpoint>(&raw).ok());
    if let Some(saved) = saved
        && saved.schema_version == 1
        && saved.url == url
        && saved.expected_md5.as_deref() == md5
        && saved.expected_bytes == bytes
        && (md5.is_some() || saved.validator().is_some())
        && bytes.is_none_or(|total| saved.committed_bytes <= total)
        && saved
            .total_bytes
            .is_none_or(|total| saved.committed_bytes <= total)
    {
        let committed = saved.committed_bytes;
        let private = if private_output && committed > 0 {
            TransferOutput::private_prefix(part, committed)?
        } else {
            None
        };
        let mirror = if committed > 0
            && private.is_none()
            && let Some(directory) = target.publication_copy_directory()
            && admission::admit_prefix_copy(scan, part, directory, committed)?
        {
            control.check_now()?;
            Some(directory)
        } else {
            None
        };
        if let Some(mut output) = private.or_else(|| TransferOutput::resume(part, mirror))
            && let Some(hash) = hash_prefix_checked(&mut output, part, committed, md5, control)?
            && digest(&hash.sha256) == saved.prefix_sha256
        {
            truncate_uncommitted_tail(&output.file, committed, control)?;
            return Ok((
                Some(saved),
                TransferState {
                    hash,
                    output: Some(output),
                },
            ));
        }
    }
    if part.exists() {
        let file = OpenOptions::new().write(true).open(part)?;
        control.check_now()?;
        file.set_len(0)?;
        file.sync_all()?;
    }
    Ok((None, TransferState::empty(part, md5)))
}

pub(super) fn truncate_uncommitted_tail(
    file: &File,
    committed: u64,
    control: &Transfer<'_>,
) -> Result<()> {
    let actual = file.metadata()?.len();
    if actual < committed {
        bail!("resume prefix changed during validation");
    }
    if actual > committed {
        control.check_now()?;
        file.set_len(committed)?;
    }
    Ok(())
}

impl Checkpoint {
    #[cfg(test)]
    pub(crate) fn completed_fixture(source: &RemoteFile, artifact: &ManifestArtifact) -> Self {
        Self {
            schema_version: 1,
            url: source.url.clone(),
            expected_md5: source.md5.clone(),
            expected_bytes: source.bytes,
            effective_url: source.url.clone(),
            etag: None,
            last_modified: None,
            total_bytes: Some(artifact.bytes),
            committed_bytes: artifact.bytes,
            prefix_sha256: artifact.checksum.clone(),
        }
    }

    pub(crate) fn matches_completed(
        &self,
        source: &RemoteFile,
        artifact: &ManifestArtifact,
    ) -> bool {
        let md5_matches = match (self.expected_md5.as_deref(), source.md5.as_deref()) {
            (Some(recorded), Some(current)) => recorded.eq_ignore_ascii_case(current),
            (None, None) => true,
            _ => false,
        };
        self.schema_version == 1
            && self.url == source.url
            && md5_matches
            && self.expected_bytes == source.bytes
            && source.bytes.is_none_or(|bytes| bytes == artifact.bytes)
            && artifact.checksum_type == "sha256"
            && artifact.checksum.len() == 64
            && artifact
                .checksum
                .bytes()
                .all(|byte| byte.is_ascii_hexdigit())
            && self.prefix_sha256 == artifact.checksum
            && self.committed_bytes == artifact.bytes
            && self.total_bytes.is_none_or(|total| total == artifact.bytes)
    }

    pub(super) fn strong_etag(&self) -> Option<&str> {
        self.etag.as_deref().filter(|tag| version::strong_etag(tag))
    }

    pub(super) fn validator(&self) -> Option<&str> {
        self.strong_etag().or_else(|| {
            self.expected_md5
                .as_ref()
                .and(self.last_modified.as_deref())
        })
    }
}

pub(super) fn checkpoint_bytes(part: &Path) -> Result<Vec<u8>> {
    let mut bytes = Vec::new();
    File::open(sidecar(part))?
        .take(CHECKPOINT_METADATA_LIMIT + 1)
        .read_to_end(&mut bytes)?;
    if bytes.len() as u64 > CHECKPOINT_METADATA_LIMIT {
        bail!("HTTP checkpoint metadata exceeds its bounded allowance");
    }
    Ok(bytes)
}

pub(crate) fn remove_checkpoint(part: &Path, fence: &Fence<'_>) -> Result<()> {
    fence.check_now()?;
    match fs::remove_file(sidecar(part)) {
        Ok(()) => Ok(()),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(error) => Err(error.into()),
    }
}

pub(crate) fn receipt(part: &Path) -> Result<Checkpoint> {
    Ok(serde_json::from_slice(&checkpoint_bytes(part)?)?)
}

pub(super) fn reset(part: &Path, control: &Transfer<'_>) -> Result<()> {
    control.check_deadline()?;
    if part.exists() {
        control.check_now()?;
        File::create(part)?.sync_all()?;
    }
    remove_checkpoint(part, control.fence)
}
