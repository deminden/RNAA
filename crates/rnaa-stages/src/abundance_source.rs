//! Abundance inputs as the importer reads them.
use anyhow::{Context, Result, bail};
use rnaa_core::{
    ManifestArtifact,
    resources::{DiskRequest, ResourceRequest},
};
use rnaa_formats::quant_h5::{QuantReader, QuantRow, QuantShape};
use std::path::Path;
mod plan;
pub use plan::AbundanceInputPlan;

#[derive(Clone, Copy)]
pub enum AbundanceSource<'a> {
    Original(&'a ManifestArtifact),
}
impl<'a> AbundanceSource<'a> {
    pub fn identity(self) -> &'a ManifestArtifact {
        match self {
            Self::Original(input) => input,
        }
    }
    pub fn is_hdf5(self) -> bool {
        crate::abundance::is_hdf5(Path::new(&self.identity().path))
    }
    fn verify_binding(self) -> Result<()> {
        rnaa_core::codec_scratch::ensure_scientific_source(Path::new(&self.identity().path))
    }
    pub fn verify_identity(self, logical: &ManifestArtifact) -> Result<()> {
        self.verify_binding()?;
        if self.identity() != logical {
            bail!("abundance input changed after planning");
        }
        Ok(())
    }
    pub fn inspection_request(self) -> Result<ResourceRequest> {
        self.verify_binding()?;
        let input = self.identity();
        Ok(ResourceRequest {
            cpu_threads: 1,
            memory_bytes: input
                .bytes
                .checked_mul(32)
                .and_then(|n| n.checked_add(64 * 1024 * 1024))
                .context("abundance inspection memory overflow")?,
            disks: vec![DiskRequest {
                path: std::env::temp_dir(),
                bytes: input.bytes.max(1),
            }],
        })
    }
    pub fn verify(self, check: &impl Fn() -> Result<()>) -> Result<()> {
        self.verify_binding()?;
        if !self.identity().matches_file_checked(check)? {
            bail!("scientific abundance changed after admission");
        }
        Ok(())
    }
    // Owned readers never escape the borrowed project/blob authority.
    fn native_reader(self, check: &impl Fn() -> Result<()>) -> Result<QuantReader> {
        self.verify_binding()?;
        let file = crate::frozen_hdf5::freeze(self.identity(), check)?;
        QuantReader::from_frozen_file(file)
    }
    pub fn inspect_hdf5(self, check: &impl Fn() -> Result<()>) -> Result<QuantShape> {
        let reader = self.native_reader(check)?;
        let shape = reader.shape();
        drop(reader);
        self.verify(check)?;
        Ok(shape)
    }
    pub fn visit(
        self,
        check: &impl Fn() -> Result<()>,
        row: impl FnMut(QuantRow) -> Result<()>,
    ) -> Result<()> {
        self.verify_binding()?;
        crate::abundance::visit_original(self.identity(), check, row)
    }
}

/// Resolution happens under the caller's admitted bundle of live read views.
/// A pooled private output is a separate witnessed original, never a lookup by
/// physical converted filename or a fabricated scientific input identity.
pub trait AbundanceSources {
    fn source<'a>(&'a self, logical: &'a ManifestArtifact) -> Result<AbundanceSource<'a>>;
}

pub struct OriginalAbundanceSources;
impl AbundanceSources for OriginalAbundanceSources {
    fn source<'a>(&'a self, logical: &'a ManifestArtifact) -> Result<AbundanceSource<'a>> {
        Ok(AbundanceSource::Original(logical))
    }
}
