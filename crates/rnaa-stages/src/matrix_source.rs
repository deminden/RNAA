//! Scientific matrix identity and its authenticated native HDF5 reader.
use anyhow::{Result, bail};
use rnaa_core::{ManifestArtifact, resources::ResourceRequest};
use rnaa_formats::matrix_h5::{MatrixReader, MatrixShape};
use std::path::Path;

#[derive(Clone, Copy)]
pub enum MatrixSource<'a> {
    Original(&'a ManifestArtifact),
}
impl MatrixSource<'_> {
    /// MATRIX is the consumer role; path, size and checksum identify the bytes.
    pub fn identity(self) -> ManifestArtifact {
        let Self::Original(source) = self;
        source.clone()
    }
    pub fn is_hdf5(self) -> bool {
        let Self::Original(source) = self;
        crate::matrix_io::is_hdf5(Path::new(&source.path))
    }
    pub fn inspection_request(self) -> Result<ResourceRequest> {
        let Self::Original(source) = self;
        crate::matrix_io::inspection_request(source)
    }
    pub fn verify_identity(self, original: &ManifestArtifact) -> Result<()> {
        if &self.identity() != original {
            bail!("scientific matrix changed after input planning");
        }
        Ok(())
    }
    pub fn verify(self, check: &impl Fn() -> Result<()>) -> Result<()> {
        let Self::Original(source) = self;
        if !source.matches_file_checked(check)? {
            bail!("scientific matrix original changed after admission");
        }
        Ok(())
    }
}

/// Methods borrow this reader; explicit finish rechecks the original before a
/// consumer publishes its result.
pub struct ScientificMatrixReader<'a> {
    reader: MatrixReader,
    source: MatrixSource<'a>,
}
impl<'a> ScientificMatrixReader<'a> {
    pub fn open(source: MatrixSource<'a>, check: &impl Fn() -> Result<()>) -> Result<Self> {
        let MatrixSource::Original(original) = source;
        let reader = crate::matrix_io::open_hdf5(original, check)?;
        Ok(Self { reader, source })
    }
    fn check(&self, check: &impl Fn() -> Result<()>) -> Result<()> {
        check()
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
