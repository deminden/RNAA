//! Scientific matrix identity stays separate from its authenticated read format.
//! A converted reader borrows genuine project/blob authority for its lifetime;
//! its immutable private HDF5 copy never becomes a replacement scientific input.
use anyhow::{Result, bail};
use rnaa_core::{
    ManifestArtifact,
    generations::representations::{RepresentationReadPlan, RepresentationReadView},
    resources::ResourceRequest,
};
use rnaa_formats::matrix_h5::{MatrixReader, MatrixShape};
use std::path::Path;

#[derive(Clone, Copy)]
pub enum MatrixSource<'a> {
    Original(&'a ManifestArtifact),
    Converted(&'a RepresentationReadView<'a>),
}
impl<'a> MatrixSource<'a> {
    /// MATRIX is the consumer role. Path, size and checksum still identify the
    /// original scientific bytes; the physical checksum is never substituted.
    pub fn identity(self) -> ManifestArtifact {
        match self {
            Self::Original(source) => source.clone(),
            Self::Converted(view) => ManifestArtifact {
                kind: "MATRIX".into(),
                ..view.original().clone()
            },
        }
    }
    pub fn representation(self) -> Option<&'a RepresentationReadPlan> {
        match self {
            Self::Original(_) => None,
            Self::Converted(view) => Some(view.plan()),
        }
    }
    pub fn is_hdf5(self) -> bool {
        match self {
            Self::Original(source) => crate::matrix_io::is_hdf5(Path::new(&source.path)),
            Self::Converted(_) => true,
        }
    }
    pub fn inspection_request(self) -> Result<ResourceRequest> {
        match self {
            Self::Original(source) => crate::matrix_io::inspection_request(source),
            Self::Converted(view) => crate::format_conversion::projection::request(view.plan()),
        }
    }
    pub fn validate_work(self, request: ResourceRequest) -> Result<()> {
        if let Self::Converted(view) = self {
            view.work_for(request)?;
        }
        Ok(())
    }
    pub fn verify_identity(
        self,
        original: &ManifestArtifact,
        representation: Option<&RepresentationReadPlan>,
    ) -> Result<()> {
        if &self.identity() != original || self.representation() != representation {
            bail!("scientific matrix format or authority changed after input planning");
        }
        Ok(())
    }
    pub fn verify(self, check: &impl Fn() -> Result<()>) -> Result<()> {
        match self {
            Self::Original(source) => {
                if !source.matches_file_checked(check)? {
                    bail!("scientific matrix original changed after admission");
                }
                Ok(())
            }
            Self::Converted(view) => view.verify(check),
        }
    }
}

/// Methods borrow this reader rather than exposing an owned MatrixReader that
/// could escape its live representation authority. Explicit finish rechecks the
/// original and operational catalogs before a consumer publishes its result.
pub struct ScientificMatrixReader<'a> {
    reader: MatrixReader,
    source: MatrixSource<'a>,
}
impl<'a> ScientificMatrixReader<'a> {
    pub fn open(source: MatrixSource<'a>, check: &impl Fn() -> Result<()>) -> Result<Self> {
        let reader = match source {
            MatrixSource::Original(original) => crate::matrix_io::open_hdf5(original, check)?,
            MatrixSource::Converted(view) => {
                use crate::format_conversion::ConversionKind;
                use rnaa_formats::matrix_h5::MatrixKind;
                let expected = match view.conversion().kind {
                    ConversionKind::Counts => MatrixKind::Counts,
                    ConversionKind::Expression => MatrixKind::Expression,
                    ConversionKind::DenseCorrelation => MatrixKind::DenseCorrelation,
                    _ => bail!("converted scientific input is not a matrix"),
                };
                let file = crate::format_conversion::projection::freeze_verified(view, check)?;
                let reader = MatrixReader::from_frozen_file(file, check)?;
                let shape = reader.shape();
                let conversion = view.conversion();
                if shape.kind != expected
                    || shape.rows != conversion.rows
                    || shape.columns != conversion.columns
                    || shape.annotated != conversion.annotated
                {
                    bail!(
                        "converted scientific matrix layout differs from its authenticated contract"
                    );
                }
                reader
            }
        };
        Ok(Self { reader, source })
    }
    fn check(&self, check: &impl Fn() -> Result<()>) -> Result<()> {
        check()?;
        if let MatrixSource::Converted(view) = self.source {
            view.plan().validate_locations()?;
        }
        Ok(())
    }
    pub fn shape(&self) -> MatrixShape {
        self.reader.shape()
    }
    pub fn columns(&self, check: &impl Fn() -> Result<()>) -> Result<Vec<String>> {
        check()?;
        self.reader.columns(&|| self.check(check))
    }
    pub fn row_id(&self, row: u64, check: &impl Fn() -> Result<()>) -> Result<String> {
        check()?;
        self.reader.row_id(row, &|| self.check(check))
    }
    pub fn row_values(&self, row: u64, check: &impl Fn() -> Result<()>) -> Result<Vec<f64>> {
        check()?;
        self.reader.row_values(row, &|| self.check(check))
    }
    pub fn biotype_max_bytes(&self) -> Option<u64> {
        self.reader.biotype_max_bytes()
    }
    pub fn biotype(&self, row: u64, check: &impl Fn() -> Result<()>) -> Result<String> {
        check()?;
        self.reader.biotype(row, &|| self.check(check))
    }
    pub fn finish(self, check: &impl Fn() -> Result<()>) -> Result<()> {
        self.source.verify(check)
    }
}
