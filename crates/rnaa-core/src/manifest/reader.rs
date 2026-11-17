//! Verify the exact bytes consumed by a parser, under an admitted source size.
use super::{ManifestArtifact, same_observation};
use anyhow::{Context, Result, bail};
use sha2::{Digest, Sha256};
use std::{
    fs::{self, File, Metadata},
    io::Read,
};

pub struct VerifiedArtifactReader<F> {
    source: ManifestArtifact,
    input: File,
    observed: Metadata,
    hash: Sha256,
    bytes: u64,
    check: F,
}
impl ManifestArtifact {
    pub fn reader_checked<F: FnMut() -> Result<()>>(
        &self,
        mut check: F,
    ) -> Result<VerifiedArtifactReader<F>> {
        check()?;
        if self.checksum_type != "sha256" {
            bail!("artifact reader requires a SHA-256 witness");
        }
        let before = fs::metadata(&self.path)?;
        let input = File::open(&self.path)?;
        let observed = input.metadata()?;
        if !same_observation(&before, &observed) || observed.len() != self.bytes {
            bail!("artifact changed before bounded parsing: {}", self.path);
        }
        rnaa_runtime::metrics::inc(rnaa_runtime::metrics::Counter::WholeFileDigests);
        Ok(VerifiedArtifactReader {
            source: self.clone(),
            input,
            observed,
            hash: Sha256::new(),
            bytes: 0,
            check,
        })
    }
}
impl<F: FnMut() -> Result<()>> Read for VerifiedArtifactReader<F> {
    fn read(&mut self, buffer: &mut [u8]) -> std::io::Result<usize> {
        if buffer.is_empty() {
            return Ok(0);
        }
        (self.check)().map_err(|error| std::io::Error::other(format!("{error:#}")))?;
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
            return Err(std::io::Error::other(
                "artifact grew beyond its admitted byte limit",
            ));
        }
        self.hash.update(&buffer[..count]);
        rnaa_runtime::metrics::add(rnaa_runtime::metrics::Counter::Sha256Bytes, count as u64);
        rnaa_runtime::metrics::add_digest_bytes(
            std::path::Path::new(&self.source.path),
            count as u64,
        );
        Ok(count)
    }
}
impl<F: FnMut() -> Result<()>> VerifiedArtifactReader<F> {
    /// Call after the parser has consumed EOF, before publishing parsed results.
    pub fn finish(mut self) -> Result<()> {
        (self.check)()?;
        if self.bytes != self.source.bytes
            || hex::encode(self.hash.finalize()) != self.source.checksum
        {
            bail!(
                "artifact consumed bytes differ from their witness: {}",
                self.source.path
            );
        }
        let path = fs::metadata(&self.source.path)
            .context("artifact path changed during bounded parsing")?;
        if !same_observation(&self.observed, &self.input.metadata()?)
            || !same_observation(&self.observed, &path)
        {
            bail!(
                "artifact changed during bounded parsing: {}",
                self.source.path
            );
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    #[test]
    fn consumed_source_growth_truncation_and_partial_reads_are_rejected() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("source");
        for change in ["grow", "truncate", "partial"] {
            fs::write(&path, b"original bytes")?;
            let source = ManifestArtifact::snapshot("TEST", &path)?;
            let mut input = source.reader_checked(|| Ok(()))?;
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
            assert!(read.is_err() || input.finish().is_err(), "{change}");
        }
        Ok(())
    }
    #[test]
    fn parser_cancellation_and_temporary_changes_cannot_publish_wrong_data() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("source");
        fs::write(&path, b"original bytes")?;
        let source = ManifestArtifact::snapshot("TEST", &path)?;
        let mut input = source.reader_checked(|| Ok(()))?;
        fs::write(&path, b"modified bytes")?;
        let mut data = Vec::new();
        input.read_to_end(&mut data)?;
        fs::write(&path, b"original bytes")?;
        assert!(input.finish().is_err());
        let cancel = std::cell::Cell::new(false);
        let mut input = source.reader_checked(|| {
            if cancel.get() {
                bail!("cancelled");
            }
            Ok(())
        })?;
        cancel.set(true);
        assert!(
            input
                .read_to_end(&mut Vec::new())
                .unwrap_err()
                .to_string()
                .contains("cancelled")
        );
        Ok(())
    }
    #[test]
    fn unchanged_parsed_bytes_finish_successfully() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("source");
        fs::write(&path, b"id\tvalue\na\t1\n")?;
        let source = ManifestArtifact::snapshot("TEST", &path)?;
        let mut csv = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .from_reader(source.reader_checked(|| Ok(()))?);
        assert_eq!(csv.records().count(), 1);
        csv.into_inner().finish()?;
        Ok(())
    }
}
