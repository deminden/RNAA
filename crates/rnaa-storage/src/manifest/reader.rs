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
use sha2::{Digest, Sha256};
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
mod tests {
    use super::*;
    use crate::error::condition;
    use crate::test_support::write_witness;
    use std::{
        io::Write,
        sync::atomic::{AtomicBool, Ordering::Relaxed},
        time::Duration,
    };

    #[test]
    fn capture_confirms_bytes_when_a_rewrite_could_share_the_original_timestamp() -> Result<()> {
        super::super::with_uncached_digests(|| {
            let root = tempfile::tempdir()?;
            let path = root.path().join("input");
            fs::write(&path, b"original")?;
            let fence = Fence::never();
            let mut reader = VerifiedArtifactReader::capture_checked("TEST", &path, None, &fence)?;
            io::copy(&mut reader, &mut io::sink())?;
            fs::write(&path, b"replaced")?;
            // Simulate a filesystem whose change tick cannot distinguish the rewrite.
            reader.observed = fs::metadata(&path)?;
            reader.read_started = digest_cache::DigestStart::at(std::time::UNIX_EPOCH);
            let error = reader.finish_witness().unwrap_err();
            assert_eq!(condition(&error), Some(Condition::InputChanged));
            assert!(error.to_string().contains("digest confirmation"));
            Ok(())
        })
    }

    #[test]
    fn parsed_capture_rejects_changes_after_the_first_byte() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("input");
        fs::write(&path, b"original contents")?;
        let fence = &Fence::never();
        let (witness, parsed) =
            ManifestArtifact::snapshot_parsed_checked("TEST", &path, None, fence, |input| {
                let mut text = String::new();
                input.read_to_string(&mut text)?;
                Ok(text)
            })?;
        assert_eq!(parsed, "original contents");
        assert_eq!(witness.checksum, crate::util::sha256_hex(parsed.as_bytes()));

        let error =
            ManifestArtifact::snapshot_parsed_checked("TEST", &path, None, fence, |input| {
                input.read_exact(&mut [0])?;
                fs::write(&path, b"replaced contents")?;
                File::open(&path)?.set_modified(std::time::UNIX_EPOCH)?;
                io::copy(input, &mut io::sink())?;
                Ok(())
            })
            .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InputChanged));
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn prefix_uses_cached_digest_and_checks_unread_bytes_on_a_cache_miss() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("input");
        let source = write_witness("TEST", &path, vec![b'a'; 512 * 1024])?;
        let identity = digest_cache::FileIdentity::of(&fs::metadata(&path)?).unwrap();
        digest_cache::remember(
            &path,
            digest_cache::Algorithm::Sha256,
            identity,
            &source.checksum,
        );
        let polls = std::sync::atomic::AtomicUsize::new(0);
        let probe = || {
            polls.fetch_add(1, Relaxed);
            Ok(())
        };
        let fence = Fence::unthrottled(&probe);
        let mut reader = source.reader_checked(&fence)?;
        let mut first = [0];
        reader.read_exact(&mut first)?;
        assert_eq!(first, [b'a']);
        polls.store(0, Relaxed);
        assert_eq!(reader.finish_prefix()?, source);
        assert_eq!(polls.load(Relaxed), 1);

        super::super::with_uncached_digests(|| {
            let mut reader = source.reader_checked(&fence)?;
            reader.read_exact(&mut first)?;
            let mut file = fs::OpenOptions::new().write(true).open(&path)?;
            use std::io::{Seek, SeekFrom};
            file.seek(SeekFrom::End(-1))?;
            file.write_all(b"b")?;
            assert_eq!(
                condition(&reader.finish_prefix().unwrap_err()),
                Some(Condition::InputChanged)
            );
            Ok(())
        })
    }
    #[test]
    fn consumed_source_growth_truncation_and_partial_reads_are_rejected() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("source");
        let fence = Fence::never();
        for change in ["grow", "truncate", "partial", "remove"] {
            let source = write_witness("TEST", &path, b"original bytes")?;
            let mut input = source.reader_checked(&fence)?;
            match change {
                "grow" => {
                    fs::OpenOptions::new()
                        .append(true)
                        .open(&path)?
                        .write_all(b"extra")?;
                }
                "truncate" => fs::write(&path, b"short")?,
                _ => {}
            }
            let mut data = Vec::new();
            let read = if change == "partial" {
                input.read(&mut [0; 1]).map(|_| ())
            } else {
                input.read_to_end(&mut data).map(|_| ())
            };
            let error = if change == "grow" {
                read.expect_err("the reader must reject growth before finishing")
                    .into()
            } else {
                read?;
                if change == "remove" {
                    fs::remove_file(&path)?;
                    let error = source
                        .reader_checked(&Fence::never())
                        .err()
                        .context("missing witnessed file opened")?;
                    assert_eq!(condition(&error), Some(Condition::InputChanged));
                }
                input.finish().unwrap_err()
            };
            assert_eq!(condition(&error), Some(Condition::InputChanged), "{change}");
        }
        Ok(())
    }
    #[test]
    fn parser_cancellation_and_temporary_changes_cannot_publish_wrong_data() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("source");
        let source = write_witness("TEST", &path, b"original bytes")?;
        let never = Fence::never();
        let mut input = source.reader_checked(&never)?;
        fs::write(&path, b"modified bytes")?;
        let mut data = Vec::new();
        input.read_to_end(&mut data)?;
        fs::write(&path, b"original bytes")?;
        assert_eq!(
            condition(&input.finish().unwrap_err()),
            Some(Condition::InputChanged)
        );
        let cancel = AtomicBool::new(false);
        let probe = || {
            if cancel.load(Relaxed) {
                return Err(Condition::Cancelled.into());
            }
            Ok(())
        };
        let fence = Fence::with_interval(&probe, Duration::ZERO);
        let input = source.reader_checked(&fence)?;
        let mut csv = csv::Reader::from_reader(input);
        cancel.store(true, Relaxed);
        let error = csv
            .records()
            .next()
            .context("expected a read error")?
            .unwrap_err();
        let error = anyhow::Error::new(error).context("parse witnessed table");
        assert_eq!(condition(&error), Some(Condition::Cancelled));
        Ok(())
    }
    #[test]
    fn unchanged_parsed_bytes_finish_successfully() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("source");
        let source = write_witness("TEST", &path, b"id\tvalue\na\t1\n")?;
        let fence = Fence::never();
        let mut csv = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .from_reader(source.reader_checked(&fence)?);
        assert_eq!(csv.records().count(), 1);
        csv.into_inner().finish()?;
        let json = source.read_json_checked::<serde_json::Value>(&fence)?;
        assert!(json.is_none());
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn remembered_digest_is_bound_to_the_reader_identity() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("source");
        let original = b"original bytes";
        let source = write_witness("TEST", &path, original)?;
        let metadata = fs::metadata(&path)?;
        let settled = std::time::SystemTime::now() + Duration::from_secs(3);
        let identity = digest_cache::reusable_identity(
            &path,
            &metadata,
            digest_cache::DigestStart::at(settled),
        )
        .unwrap();
        digest_cache::remember(
            &path,
            digest_cache::Algorithm::Sha256,
            identity,
            &source.checksum,
        );

        let fence = Fence::never();
        let mut cached = source.reader_checked(&fence)?;
        assert!(cached.hash.is_none());
        let mut bytes = Vec::new();
        cached.read_to_end(&mut bytes)?;
        assert_eq!(bytes, original);
        cached.finish()?;

        super::super::with_uncached_digests(|| -> Result<()> {
            let mut fresh = source.reader_checked(&fence)?;
            assert!(fresh.hash.is_some());
            fresh.read_to_end(&mut Vec::new())?;
            fresh.finish()
        })?;

        let mut cached = source.reader_checked(&fence)?;
        assert!(cached.hash.is_none());
        fs::write(&path, b"modified bytes")?;
        File::open(&path)?.set_modified(settled)?;
        cached.read_to_end(&mut Vec::new())?;
        let error = cached.finish().unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InputChanged));
        assert!(source.reader_checked(&fence)?.hash.is_some());
        Ok(())
    }
}
