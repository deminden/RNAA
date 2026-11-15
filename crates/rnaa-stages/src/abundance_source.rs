//! Logical quantification witnesses remain distinct from converted read bytes.
use anyhow::{Context, Result, bail};
use rnaa_core::{
    ManifestArtifact,
    generations::representations::{RepresentationReadPlan, RepresentationReadView},
    resources::{DiskRequest, ResourceRequest},
};
use rnaa_formats::quant_h5::{QuantReader, QuantRow, QuantShape};
use std::path::Path;
mod plan;
pub use plan::AbundanceInputPlan;

#[derive(Clone, Copy)]
pub enum AbundanceSource<'a> {
    Original(&'a ManifestArtifact),
    Converted {
        logical: &'a ManifestArtifact,
        view: &'a RepresentationReadView<'a>,
    },
}
impl<'a> AbundanceSource<'a> {
    /// The consumer role may include a run ID. Never replace it, or any original
    /// path/size/checksum, with the operational representation's identity.
    pub fn identity(self) -> &'a ManifestArtifact {
        match self {
            Self::Original(input) | Self::Converted { logical: input, .. } => input,
        }
    }
    pub fn representation(self) -> Option<&'a RepresentationReadPlan> {
        match self {
            Self::Original(_) => None,
            Self::Converted { view, .. } => Some(view.plan()),
        }
    }
    pub fn is_hdf5(self) -> bool {
        match self {
            Self::Original(input) => crate::abundance::is_hdf5(Path::new(&input.path)),
            Self::Converted { .. } => true,
        }
    }
    fn verify_binding(self) -> Result<()> {
        rnaa_core::codec_scratch::ensure_scientific_source(Path::new(&self.identity().path))?;
        if let Self::Converted { logical, view } = self {
            let original = view.original();
            if logical.path != original.path
                || logical.bytes != original.bytes
                || logical.checksum != original.checksum
                || logical.checksum_type != original.checksum_type
            {
                bail!("converted abundance differs from its logical scientific witness");
            }
            if view.conversion().kind != crate::format_conversion::ConversionKind::Quant {
                bail!("converted abundance requires a verified quantification format");
            }
        }
        Ok(())
    }
    pub fn verify_identity(
        self,
        logical: &ManifestArtifact,
        representation: Option<&RepresentationReadPlan>,
    ) -> Result<()> {
        self.verify_binding()?;
        if self.identity() != logical || self.representation() != representation {
            bail!("abundance input format or authority changed after planning");
        }
        Ok(())
    }
    pub fn inspection_request(self) -> Result<ResourceRequest> {
        self.verify_binding()?;
        match self {
            Self::Converted { view, .. } => {
                crate::format_conversion::projection::request(view.plan())
            }
            Self::Original(input) => Ok(ResourceRequest {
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
            }),
        }
    }
    pub fn validate_work(self, request: ResourceRequest) -> Result<()> {
        self.verify_binding()?;
        if let Self::Converted { view, .. } = self {
            view.work_for(request)?;
        }
        Ok(())
    }
    pub fn verify(self, check: &impl Fn() -> Result<()>) -> Result<()> {
        self.verify_binding()?;
        match self {
            Self::Original(input) => {
                if !input.matches_file_checked(check)? {
                    bail!("scientific abundance changed after admission");
                }
                Ok(())
            }
            Self::Converted { view, .. } => view.verify(check),
        }
    }
    fn check(self, check: &impl Fn() -> Result<()>) -> Result<()> {
        check()?;
        if let Self::Converted { view, .. } = self {
            view.plan().validate_locations()?;
        }
        Ok(())
    }
    // Owned readers never escape the borrowed project/blob authority.
    fn native_reader(self, check: &impl Fn() -> Result<()>) -> Result<QuantReader> {
        self.verify_binding()?;
        let file = match self {
            Self::Original(input) => crate::frozen_hdf5::freeze(input, check)?,
            Self::Converted { view, .. } => {
                crate::format_conversion::projection::freeze_verified(view, check)?
            }
        };
        let reader = QuantReader::from_frozen_file(file)?;
        if let Self::Converted { view, .. } = self {
            let conversion = view.conversion();
            if reader.shape().transcripts != conversion.rows
                || conversion.columns != 4
                || conversion.annotated
            {
                bail!("converted abundance layout differs from its authenticated contract");
            }
        }
        Ok(reader)
    }
    pub fn inspect_hdf5(self, check: &impl Fn() -> Result<()>) -> Result<QuantShape> {
        let reader = self.native_reader(&|| self.check(check))?;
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
        match self {
            Self::Original(input) => crate::abundance::visit_original(input, check, row),
            Self::Converted { .. } => {
                let reader = self.native_reader(&|| self.check(check))?;
                reader.visit(&|| self.check(check), row)?;
                drop(reader);
                self.verify(check)
            }
        }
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
