//! Bounded run metadata and custom matrix headers before cohort preparation.
use super::{plan, read};
use crate::corr::limits::{BoundedMatrixReader, Shape, ShapeInspector};
use crate::matrix_source::MatrixSource;
use anyhow::{Context, Result};
use rnaa_core::{ManifestArtifact, metadata::MetadataConfig, sample_plan::SamplePlan};
use std::{io::Read, path::Path};

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct MetadataInputPlan {
    source: ManifestArtifact,
    shape: Shape,
    memory_bytes: u64,
    output_bytes: u64,
}
impl MetadataInputPlan {
    pub fn capture_checked(
        path: &Path,
        maximum: Option<u64>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        let bytes = std::fs::metadata(path)?.len();
        if maximum.is_some_and(|maximum| bytes > maximum) {
            anyhow::bail!("metadata input exceeds its admitted encoded-byte limit");
        }
        let mut inspector = ShapeInspector::table();
        let source = ManifestArtifact::snapshot_inspected_checked(
            "SAMPLESHEET_SOURCE",
            path,
            Some(bytes),
            |chunk| inspector.push(chunk),
            check,
        )?;
        let shape = inspector.finish()?;
        let rows = shape.genes as u128;
        let columns = shape.samples as u128 + 1;
        // Run maps, pooled sample metadata, the current frozen column projection,
        // and intermediate filtered tables coexist. Long column names can be
        // replicated per row, even when the encoded cells themselves are tiny.
        let estimate = || -> Option<u128> {
            (512 * 1024_u128)
                .checked_add((source.bytes as u128).checked_mul(32)?)?
                .checked_add(rows.checked_mul(columns)?.checked_mul(2048)?)?
                .checked_add(rows.checked_mul(shape.header_bytes)?.checked_mul(16)?)?
                .checked_add(shape.max_record_bytes.checked_mul(16)?)
        };
        let memory_bytes = estimate()
            .context("metadata preparation estimate overflow")?
            .try_into()
            .context("metadata preparation exceeds byte accounting")?;
        // Numeric normalization may expand short exponent notation to a
        // decimal string over 300 bytes. Both filtered and grouped tables can
        // coexist; source-size multiples alone do not bound those writes.
        let output_bytes = (source.bytes as u128)
            .checked_mul(16)
            .and_then(|n| n.checked_add(rows.checked_mul(columns)?.checked_mul(768)?))
            .and_then(|n| n.checked_add(shape.header_bytes.checked_mul(4)?))
            .context("metadata output estimate overflow")?
            .try_into()
            .context("metadata output exceeds byte accounting")?;
        Ok(Self {
            source,
            shape,
            memory_bytes,
            output_bytes,
        })
    }
    pub fn source(&self) -> &ManifestArtifact {
        &self.source
    }
    pub fn memory_bytes(&self) -> u64 {
        self.memory_bytes
    }
    pub fn output_bytes(&self) -> u64 {
        self.output_bytes
    }
    /// The caller holds memory_bytes() through the returned value's lifetime.
    /// Shape checks run before CSV grows fields; digest checks bind consumed data.
    pub fn with_reader_checked<T>(
        &self,
        check: &impl Fn() -> Result<()>,
        read: impl FnOnce(&mut dyn Read) -> Result<T>,
    ) -> Result<T> {
        let mut reader =
            BoundedMatrixReader::for_model_metadata(self.source.reader_checked(check)?, self.shape);
        let output = read(&mut reader)?;
        reader.into_inner().finish()?;
        check()?;
        Ok(output)
    }
    pub fn sample_plan_checked(
        &self,
        formula: &str,
        contrasts: &[rnaa_core::ContrastSpec],
        schema: &MetadataConfig,
        check: &impl Fn() -> Result<()>,
    ) -> Result<SamplePlan> {
        self.with_reader_checked(check, |reader| {
            SamplePlan::from_reader_with_metadata_checked(reader, formula, contrasts, schema, check)
        })
    }
}

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct CorrelationHeaderPlan {
    source: ManifestArtifact,
    representation: Option<rnaa_core::generations::representations::RepresentationReadPlan>,
    shape: Shape,
    memory_bytes: u64,
}
impl CorrelationHeaderPlan {
    pub fn capture_checked(
        path: &Path,
        maximum: Option<u64>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        let (source, shape) = plan::capture_header(path, maximum, check)?;
        let memory_bytes = plan::header_memory(shape)?
            .checked_add(if crate::matrix_io::is_hdf5(path) {
                source.bytes / 64
            } else {
                0
            })
            .context("native matrix header memory overflow")?;
        Ok(Self {
            source,
            representation: None,
            shape,
            memory_bytes,
        })
    }
    pub fn capture_read_source_checked(
        source: MatrixSource<'_>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        let (identity, shape) = plan::capture_header_read_source(source, check)?;
        let memory_bytes = plan::header_memory(shape)?
            .checked_add(if source.is_hdf5() {
                identity.bytes / 64
            } else {
                0
            })
            .context("native matrix header memory overflow")?;
        Ok(Self {
            source: identity,
            representation: source.representation().cloned(),
            shape,
            memory_bytes,
        })
    }
    pub fn source(&self) -> &ManifestArtifact {
        &self.source
    }
    pub fn memory_bytes(&self) -> u64 {
        self.memory_bytes
    }
    pub fn samples_checked(&self, check: &impl Fn() -> Result<()>) -> Result<Vec<String>> {
        self.samples_read_source_checked(MatrixSource::Original(&self.source), check)
    }
    pub fn samples_read_source_checked(
        &self,
        source: MatrixSource<'_>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Vec<String>> {
        source.verify_identity(&self.source, self.representation.as_ref())?;
        let mut work = source.inspection_request()?;
        work.memory_bytes = work
            .memory_bytes
            .checked_add(self.memory_bytes)
            .context("correlation header and decoder memory overflow")?;
        source.validate_work(work)?;
        read::read_samples_source(source, self.shape, check)
    }
}

#[cfg(test)]
mod tests;
