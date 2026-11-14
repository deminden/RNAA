use super::super::limits::{Shape, ShapeInspector};
use crate::matrix_source::{MatrixSource, ScientificMatrixReader};
use anyhow::{Context, Result, bail};
use rnaa_core::ManifestArtifact;
use rnaa_core::generations::representations::RepresentationReadPlan;
use std::path::Path;

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct CorrelationModelInputPlan {
    pub(super) matrix: ManifestArtifact,
    pub(super) representation: Option<RepresentationReadPlan>,
    pub(super) metadata: ManifestArtifact,
    pub(super) header: Shape,
    pub(super) table: Shape,
    memory_bytes: u64,
}
impl CorrelationModelInputPlan {
    pub fn verify_read_source(&self, source: MatrixSource<'_>) -> Result<()> {
        source.verify_identity(&self.matrix, self.representation.as_ref())
    }
    pub fn input_memory_bytes(&self) -> u64 {
        self.memory_bytes
    }
    pub fn matrix_input(&self) -> &ManifestArtifact {
        &self.matrix
    }
    pub fn metadata_input(&self) -> &ManifestArtifact {
        &self.metadata
    }
    pub fn verify_sources_checked(&self, check: &impl Fn() -> Result<()>) -> Result<()> {
        for source in [&self.matrix, &self.metadata] {
            if !source.matches_file_checked(check)? {
                bail!(
                    "correlation model input changed during preparation: {}",
                    source.path
                );
            }
        }
        Ok(())
    }
}

pub(super) fn inspect_metadata(
    path: &Path,
    check: &impl Fn() -> Result<()>,
) -> Result<(ManifestArtifact, Shape)> {
    let mut inspector = ShapeInspector::table();
    let source = ManifestArtifact::snapshot_inspected_checked(
        "METADATA",
        path,
        None,
        |chunk| inspector.push(chunk),
        check,
    )?;
    Ok((source, inspector.finish()?))
}

pub(super) fn input_memory(header: Shape, source: &ManifestArtifact, table: Shape) -> Result<u64> {
    let rows = table.genes as u128;
    let columns = table.samples as u128 + 1;
    let header_bytes = header_memory(header)? as u128;
    let calculate = || -> Option<u128> {
        header_bytes
            .checked_add((source.bytes as u128).checked_mul(16)?)?
            .checked_add(rows.checked_mul(columns)?.checked_mul(1024)?)?
            .checked_add(rows.checked_mul(table.header_bytes)?.checked_mul(4)?)?
            .checked_add(columns.checked_mul(256)?)?
            .checked_add(table.max_record_bytes.checked_mul(8)?)
    };
    calculate()
        .context("correlation model input estimate overflow")?
        .try_into()
        .context("correlation model input estimate exceeds byte accounting")
}

pub(super) fn header_memory(header: Shape) -> Result<u64> {
    (512 * 1024_u128)
        .checked_add(
            header
                .header_bytes
                .checked_mul(16)
                .context("model header estimate overflow")?,
        )
        .and_then(|bytes| bytes.checked_add((header.samples as u128) * 512))
        .context("model header estimate overflow")?
        .try_into()
        .context("model header estimate exceeds byte accounting")
}

pub(super) fn capture_header(
    matrix: &Path,
    admitted_matrix_bytes: Option<u64>,
    check: &impl Fn() -> Result<()>,
) -> Result<(ManifestArtifact, Shape)> {
    if crate::matrix_io::is_hdf5(matrix) {
        let source = if let Some(bytes) = admitted_matrix_bytes {
            ManifestArtifact::snapshot_exact_checked("MATRIX", matrix, bytes, check)?
        } else {
            ManifestArtifact::snapshot_checked("MATRIX", matrix, check)?
        };
        let mut shape = super::super::matrix_input::inspect(&source, check)?;
        shape.genes = 0;
        return Ok((source, shape));
    }
    let mut inspector = ShapeInspector::header();
    let matrix = ManifestArtifact::snapshot_inspected_checked(
        "MATRIX",
        matrix,
        admitted_matrix_bytes,
        |chunk| inspector.push(chunk),
        check,
    )?;
    let header = inspector.finish()?;
    if header.samples == 0 {
        bail!("matrix has no sample columns");
    }
    Ok((matrix, header))
}

pub(super) fn capture_header_read_source(
    source: MatrixSource<'_>,
    check: &impl Fn() -> Result<()>,
) -> Result<(ManifestArtifact, Shape)> {
    source.validate_work(source.inspection_request()?)?;
    let identity = source.identity();
    if let MatrixSource::Original(_) = source {
        let (observed, shape) =
            capture_header(Path::new(&identity.path), Some(identity.bytes), check)?;
        if observed != identity {
            bail!("correlation header differs from its original matrix witness");
        }
        return Ok((observed, shape));
    }
    let reader = ScientificMatrixReader::open(source, check)?;
    let mut shape = super::super::matrix_input::native_shape(reader.shape())?;
    shape.genes = 0;
    if shape.samples == 0 {
        bail!("matrix has no sample columns");
    }
    reader.finish(check)?;
    Ok((identity, shape))
}

/// Capture source digests and decoded bounds in the same fixed-buffer scans.
/// The matrix body is hashed but is not parsed or retained during preparation.
pub fn preflight_model_inputs_checked(
    matrix: &Path,
    sheet: &Path,
    admitted_matrix_bytes: Option<u64>,
    check: &impl Fn() -> Result<()>,
) -> Result<CorrelationModelInputPlan> {
    let (matrix, header) = capture_header(matrix, admitted_matrix_bytes, check)?;
    let (metadata, table) = inspect_metadata(sheet, check)?;
    let memory_bytes = input_memory(header, &metadata, table)?
        .checked_add(if crate::matrix_io::is_hdf5(Path::new(&matrix.path)) {
            matrix.bytes / 64
        } else {
            0
        })
        .context("native model header memory overflow")?;
    Ok(CorrelationModelInputPlan {
        matrix,
        representation: None,
        metadata,
        header,
        table,
        memory_bytes,
    })
}

pub fn preflight_model_inputs_read_source_checked(
    source: MatrixSource<'_>,
    sheet: &Path,
    check: &impl Fn() -> Result<()>,
) -> Result<CorrelationModelInputPlan> {
    let (matrix, header) = capture_header_read_source(source, check)?;
    let (metadata, table) = inspect_metadata(sheet, check)?;
    let memory_bytes = input_memory(header, &metadata, table)?
        .checked_add(if source.is_hdf5() {
            matrix.bytes / 64
        } else {
            0
        })
        .context("native model header memory overflow")?;
    Ok(CorrelationModelInputPlan {
        matrix,
        representation: source.representation().cloned(),
        metadata,
        header,
        table,
        memory_bytes,
    })
}
