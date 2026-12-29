//! Verify the exact bytes consumed by a parser, under an admitted source size.
use super::{
    ManifestArtifact, confirm_digest, digest_cache, observation_is_current, same_observation,
};
use crate::{
    Fence,
    error::{Condition, io_error, probe_io_error, tag},
};
use anyhow::{Context, Result, anyhow, bail};
use rnaa_runtime::metrics::{self, Counter};
use rnaa_runtime::sha256::{Digest, Sha256};
use std::{
    fs::{self, File, Metadata},
    io::{self, Read},
    path::{Path, PathBuf},
};

pub struct VerifiedArtifactReader<'a> {
    source: ManifestArtifact,
    path: PathBuf,
    input: File,
    observed: Metadata,
    read_started: digest_cache::DigestStart,
    hash: Option<Sha256>,
    digest_class: Option<Counter>,
    bytes: u64,
    fence: &'a Fence<'a>,
}

impl ManifestArtifact {
    /// Return the authenticated prefix, zero-padded if the file is shorter than N.
    pub fn snapshot_prefix_checked<const N: usize>(
        kind: &str,
        path: &Path,
        fence: &Fence<'_>,
    ) -> Result<(Self, [u8; N])> {
        let mut input = VerifiedArtifactReader::capture_checked(kind, path, None, fence)?;
        let mut prefix = [0; N];
        let len = input.source.bytes.min(N as u64) as usize;
        input.read_exact(&mut prefix[..len])?;
        Ok((input.finish_prefix()?, prefix))
    }

    /// Publish an independent file containing the exact witnessed bytes.
    pub fn copy_to(&self, target: &Path, fence: &Fence<'_>) -> Result<Self> {
        crate::util::publish_file(
            target,
            |staged| self.copy_into(staged.as_file_mut(), fence),
            fence,
        )?;
        Ok(self.at_path(target))
    }

    /// Copy into an already staged destination, verifying the bytes consumed.
    pub fn copy_into(&self, output: &mut impl io::Write, fence: &Fence<'_>) -> Result<()> {
        self.read_verified(fence, |input| Ok(io::copy(input, output)?))
            .map(drop)
    }

    /// Inspect the same bytes written to a staged copy.
    pub(crate) fn publish_copy<T>(
        &self,
        target: &Path,
        fence: &Fence<'_>,
        consume: impl FnOnce(&mut VerifiedArtifactReader<'_>, &mut File) -> Result<T>,
    ) -> Result<T> {
        crate::util::publish_file(
            target,
            |staged| self.read_verified(fence, |input| consume(input, staged.as_file_mut())),
            fence,
        )
    }

    /// Decode a required JSON document and verify its consumed bytes.
    pub fn read_required_json<T: serde::de::DeserializeOwned>(
        &self,
        fence: &Fence<'_>,
    ) -> Result<T> {
        self.read_verified(fence, |input| {
            rnaa_runtime::json::decode(input)
                .with_context(|| format!("invalid JSON in {}", self.path))
        })
    }

    fn read_verified<T>(
        &self,
        fence: &Fence<'_>,
        consume: impl FnOnce(&mut VerifiedArtifactReader<'_>) -> Result<T>,
    ) -> Result<T> {
        let mut input = self.reader_checked(fence)?;
        let result = consume(&mut input)?;
        input.finish()?;
        Ok(result)
    }

    /// Decode witnessed JSON. Invalid syntax or shape is a cache miss.
    /// Read, integrity, and ownership failures propagate.
    pub fn read_json_checked<T: serde::de::DeserializeOwned>(
        &self,
        fence: &Fence<'_>,
    ) -> Result<Option<T>> {
        match self.read_required_json(fence) {
            Err(error) if error.is::<serde_json::Error>() => Ok(None),
            result => result.map(Some),
        }
    }

    /// Read the witnessed bytes under their size limit. Reuse a digest only
    /// when it was authenticated for the same opened file identity.
    pub fn reader_checked<'a>(&self, fence: &'a Fence<'a>) -> Result<VerifiedArtifactReader<'a>> {
        VerifiedArtifactReader::open(
            &self.kind,
            Path::new(&self.path),
            Some(self),
            Some(self.bytes),
            fence,
        )
    }

    /// Bound text rows, including quoted breaks and an unterminated last row.
    pub fn text_row_bound(&self, fence: &Fence<'_>) -> Result<u64> {
        let mut reader = self.reader_checked(fence)?;
        let mut buffer = [0_u8; 64 * 1024];
        let mut rows = 1_u64;
        loop {
            let bytes = reader.read(&mut buffer)?;
            if bytes == 0 {
                break;
            }
            let breaks = buffer[..bytes]
                .iter()
                .filter(|&&byte| matches!(byte, b'\r' | b'\n'))
                .count();
            rows = rows
                .checked_add(breaks as u64)
                .context("text row bound overflow")?;
        }
        reader.finish()?;
        Ok(rows)
    }

    /// Capture the digest and parsed result from the same byte stream. An
    /// admitted length must match before the parser receives any bytes.
    pub fn snapshot_parsed_checked<T>(
        kind: &str,
        path: &Path,
        expected_bytes: Option<u64>,
        fence: &Fence<'_>,
        parse: impl FnOnce(&mut dyn Read) -> Result<T>,
    ) -> Result<(Self, T)> {
        let mut reader =
            VerifiedArtifactReader::capture_checked(kind, path, expected_bytes, fence)?;
        let parsed = parse(&mut reader)?;
        Ok((reader.finish_witness()?, parsed))
    }
}

impl<'a> VerifiedArtifactReader<'a> {
    /// Capture a digest while consuming a file without an expected digest.
    pub fn capture_checked(
        kind: &str,
        path: &Path,
        expected_bytes: Option<u64>,
        fence: &'a Fence<'a>,
    ) -> Result<Self> {
        Self::open(kind, path, None, expected_bytes, fence)
    }

    fn open(
        kind: &str,
        path: &Path,
        expected: Option<&ManifestArtifact>,
        expected_bytes: Option<u64>,
        fence: &'a Fence<'a>,
    ) -> Result<Self> {
        fence.poll()?;
        if expected
            .is_some_and(|source| source.checksum_type != "sha256" || source.checksum.len() != 64)
        {
            bail!("artifact reader requires a SHA-256 witness");
        }
        let read_started = digest_cache::DigestStart::now();
        let before = fs::metadata(path).map_err(tag_missing_artifact)?;
        if !before.is_file() {
            return Err(Condition::InputChanged.with_message(format_args!(
                "artifact is not a regular file: {}",
                path.display()
            )));
        }
        let input = File::open(path).map_err(tag_missing_artifact)?;
        let observed = input.metadata()?;
        if !observed.is_file()
            || !same_observation(&before, &observed)
            || expected_bytes.is_some_and(|bytes| bytes != observed.len())
        {
            return Err(tag(
                anyhow!(
                    "artifact changed before bounded parsing: {}",
                    path.display()
                ),
                Condition::InputChanged,
            ));
        }
        let cached = digest_cache::lookup(path, digest_cache::Algorithm::Sha256, &observed)
            .filter(|digest| expected.is_none_or(|source| &source.checksum == digest));
        let hash = cached.is_none().then(|| {
            metrics::inc(Counter::WholeFileDigests);
            Sha256::new()
        });
        let digest_class = hash
            .as_ref()
            .and_then(|_| metrics::digest_byte_counter(path));
        Ok(Self {
            source: expected.cloned().unwrap_or_else(|| {
                ManifestArtifact::from_sha256(
                    kind,
                    path,
                    cached.unwrap_or_default(),
                    observed.len(),
                )
            }),
            path: path.to_path_buf(),
            input,
            observed,
            read_started,
            hash,
            digest_class,
            bytes: 0,
            fence,
        })
    }
}
impl Read for VerifiedArtifactReader<'_> {
    fn read(&mut self, buffer: &mut [u8]) -> std::io::Result<usize> {
        if buffer.is_empty() {
            return Ok(0);
        }
        self.fence.poll().map_err(probe_io_error)?;
        let remaining = self
            .source
            .bytes
            .saturating_sub(self.bytes)
            .saturating_add(1);
        let limit = buffer
            .len()
            .min(64 * 1024)
            .min(remaining.min(usize::MAX as u64) as usize);
        let count = self.input.read(&mut buffer[..limit])?;
        self.bytes = self
            .bytes
            .checked_add(count as u64)
            .ok_or_else(|| std::io::Error::other("artifact reader byte count overflow"))?;
        if self.bytes > self.source.bytes {
            return Err(io_error(
                io::ErrorKind::Other,
                tag(
                    anyhow!("artifact grew beyond its admitted byte limit"),
                    Condition::InputChanged,
                ),
            ));
        }
        if let Some(hash) = &mut self.hash {
            hash.update(&buffer[..count]);
            metrics::add(Counter::Sha256Bytes, count as u64);
            if let Some(counter) = self.digest_class {
                metrics::add(counter, count as u64);
            }
        }
        Ok(count)
    }
}
impl VerifiedArtifactReader<'_> {
    /// Call after the parser has consumed EOF, before publishing parsed results.
    pub fn finish(self) -> Result<()> {
        self.finish_witness().map(|_| ())
    }

    /// Return the digest of the bytes consumed from the unchanged file.
    pub fn finish_witness(self) -> Result<ManifestArtifact> {
        self.authenticate(false)
    }

    /// Authenticate a parsed prefix. Read the remaining bytes only when the
    /// opened file did not have a qualified cached digest.
    pub fn finish_prefix(self) -> Result<ManifestArtifact> {
        self.authenticate(true)
    }

    fn authenticate(mut self, prefix: bool) -> Result<ManifestArtifact> {
        let need_bytes = !prefix || self.hash.is_some();
        if prefix && need_bytes {
            let mut buffer = [0_u8; 64 * 1024];
            while self.read(&mut buffer)? != 0 {}
        }
        self.fence.poll()?;
        let digest = self.hash.map(|hash| hex::encode(hash.finalize()));
        // During capture the digest is still empty until the read completes.
        if (need_bytes && self.bytes != self.source.bytes)
            || (!self.source.checksum.is_empty()
                && digest
                    .as_ref()
                    .is_some_and(|hash| hash != &self.source.checksum))
        {
            return Err(tag(
                anyhow!(
                    "artifact consumed bytes differ from their witness: {}",
                    self.source.path
                ),
                Condition::InputChanged,
            ));
        }
        let identity = digest.as_ref().and_then(|_| {
            digest_cache::reusable_identity(&self.path, &self.observed, self.read_started)
        });
        // A new witness has no independent digest to confirm the consumed
        // bytes when the file could still be in its original change tick.
        if identity.is_none()
            && self.source.checksum.is_empty()
            && let Some(checksum) = &digest
            && !confirm_digest::<Sha256>(
                &mut self.input,
                &self.path,
                self.source.bytes,
                checksum,
                self.fence,
            )?
        {
            return Err(Condition::InputChanged.with_message(format_args!(
                "artifact changed during digest confirmation: {}",
                self.source.path
            )));
        }
        if !observation_is_current(&self.input, &self.path, &self.observed)? {
            return Err(Condition::InputChanged.with_message(format_args!(
                "artifact changed during bounded parsing: {}",
                self.source.path
            )));
        }
        if let Some(digest) = digest {
            self.source.checksum = digest;
            if let Some(identity) = identity {
                digest_cache::remember(
                    &self.path,
                    digest_cache::Algorithm::Sha256,
                    identity,
                    &self.source.checksum,
                );
            }
        }
        Ok(self.source)
    }
}

fn tag_missing_artifact(error: io::Error) -> anyhow::Error {
    if error.kind() == io::ErrorKind::NotFound {
        tag(error.into(), Condition::InputChanged)
    } else {
        error.into()
    }
}

#[cfg(test)]
mod tests;
