//! Authenticate published archive bytes against a live private transfer descriptor.
use super::{ManifestArtifact, observation_is_current, same_observation};
use crate::{ArtifactKind, Fence, filesystem::open_read_only};
use anyhow::Result;
use std::{
    fs::File,
    io::{Read, Seek},
};

/// A producer witness and the live file that can establish its published bytes.
pub struct ArchiveReference<'a> {
    witness: &'a ManifestArtifact,
    source: &'a File,
    #[cfg(target_os = "macos")]
    hfs: Option<&'a super::HfsWriteProof>,
}

impl<'a> ArchiveReference<'a> {
    const BUFFER_BYTES: usize = 64 * 1024;
    pub const EXTRA_WORKING_BYTES: u64 = Self::BUFFER_BYTES as u64;

    /// The transfer producer must supply the same bytes and checksum that it
    /// recorded while writing this private descriptor.
    pub fn new(witness: &'a ManifestArtifact, source: &'a File) -> Self {
        Self {
            witness,
            source,
            #[cfg(target_os = "macos")]
            hfs: None,
        }
    }

    #[cfg(target_os = "macos")]
    pub fn from_hfs(
        witness: &'a ManifestArtifact,
        installed: &'a File,
        proof: &'a super::HfsWriteProof,
    ) -> Self {
        Self {
            witness,
            source: installed,
            hfs: Some(proof),
        }
    }

    pub(crate) fn matches(
        &self,
        witness: &ManifestArtifact,
        fence: &Fence<'_>,
    ) -> Result<Option<bool>> {
        if self.witness.path != witness.path
            || self.witness.kind != ArtifactKind::Sra.as_str()
            || witness.checksum_type != "sha256"
            || !self.witness.same_content(witness)
        {
            return Ok(None);
        }
        #[cfg(target_os = "macos")]
        if let Some(proof) = self.hfs {
            fence.poll()?;
            return Ok(proof
                .matches(self.source, witness.path(), witness.bytes)
                .then_some(true));
        }
        let source = self.source.metadata()?;
        if !anonymous(&source) || source.len() != witness.bytes {
            return Ok(None);
        }
        let path = witness.path();
        let named = path.symlink_metadata()?;
        let mut installed = open_read_only(path)?;
        let observed = installed.metadata()?;
        if !same_observation(&named, &observed) || observed.len() != witness.bytes {
            return Ok(Some(false));
        }
        let mut reference = self.source;
        reference.rewind()?;
        let mut read = [0; Self::BUFFER_BYTES];
        let mut expected = [0; Self::BUFFER_BYTES];
        let mut remaining = witness.bytes;
        while remaining != 0 {
            fence.poll()?;
            let limit = remaining.min(read.len() as u64) as usize;
            let count = installed.read(&mut read[..limit])?;
            if count == 0 {
                return Ok(Some(false));
            }
            reference.read_exact(&mut expected[..count])?;
            if read[..count] != expected[..count] {
                return Ok(Some(false));
            }
            remaining -= count as u64;
        }
        Ok(Some(
            installed.read(&mut read[..1])? == 0
                && reference.read(&mut expected[..1])? == 0
                && same_observation(&source, &reference.metadata()?)
                && observation_is_current(&installed, path, &observed)?,
        ))
    }
}

fn anonymous(metadata: &std::fs::Metadata) -> bool {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        metadata.is_file() && metadata.permissions().readonly() && metadata.nlink() == 0
    }
    #[cfg(not(unix))]
    {
        let _ = metadata;
        false
    }
}
