use super::super::CorrelationInput;
use super::super::limits::{Shape, ShapeInspector, capture_table_shape};
use anyhow::{Context, Result, bail};
use rnaa_storage::{Fence, ManifestArtifact, manifest::VerifiedArtifactReader};
use std::{io::Read, path::Path};

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct CorrelationModelInputPlan {
    pub(super) matrix: ManifestArtifact,
    pub(super) metadata: ManifestArtifact,
    pub(super) header: Shape,
    pub(super) table: Shape,
    memory_bytes: u64,
}
impl CorrelationModelInputPlan {
    pub fn input_memory_bytes(&self) -> u64 {
        self.memory_bytes
    }
    pub fn matrix_input(&self) -> &ManifestArtifact {
        &self.matrix
    }
    pub fn metadata_input(&self) -> &ManifestArtifact {
        &self.metadata
    }
    pub fn verify_sources_checked(&self, fence: &Fence<'_>) -> Result<()> {
        for source in [&self.matrix, &self.metadata] {
            source.require_current(
                fence,
                format_args!(
                    "correlation model input changed during preparation: {}",
                    source.path
                ),
            )?;
        }
        Ok(())
    }
}

fn input_memory(
    header: Shape,
    matrix: &ManifestArtifact,
    table: Shape,
    metadata: &ManifestArtifact,
) -> Result<u64> {
    // Selected rows hold one decoded table. Allow for copied model columns,
    // identifier validation and allocation growth. Column names are shared
    // across rows. The native design expansion has a separate allowance.
    let rows = header.samples.min(table.genes) as u128;
    let columns = table.samples as u128 + 1;
    let header_bytes = header_memory(header, matrix)? as u128;
    let calculate = || -> Option<u128> {
        header_bytes
            .checked_add((metadata.bytes as u128).checked_mul(6)?)?
            .checked_add(rows.checked_mul(columns)?.checked_mul(1024)?)?
            .checked_add((table.genes as u128).checked_mul(192)?)?
            .checked_add(columns.checked_mul(256)?)?
            .checked_add(table.max_record_bytes.checked_mul(8)?)
    };
    calculate()
        .context("correlation model input estimate overflow")?
        .try_into()
        .context("correlation model input estimate exceeds byte accounting")
}

pub(super) fn header_memory(header: Shape, matrix: &ManifestArtifact) -> Result<u64> {
    let native = if crate::matrix_io::is_hdf5(Path::new(&matrix.path)) {
        matrix.bytes / 64
    } else {
        0
    };
    (512 * 1024_u128 + u128::from(native))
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
    matrix: CorrelationInput<'_>,
    fence: &Fence<'_>,
) -> Result<(ManifestArtifact, Shape)> {
    if crate::matrix_io::is_hdf5(matrix.path()) {
        let source = matrix.into_witness("MATRIX", fence)?;
        let mut shape = super::super::matrix_input::inspect(&source, fence)?;
        shape.genes = 0;
        return Ok((source, shape));
    }
    let mut reader = match matrix {
        CorrelationInput::Path {
            path,
            admitted_bytes,
        } => VerifiedArtifactReader::capture_checked("MATRIX", path, admitted_bytes, fence)?,
        CorrelationInput::Verified(source) => source.reader_checked(fence)?,
    };
    let header = inspect_text_header(&mut reader, fence)?;
    Ok((reader.finish_prefix()?, header))
}

fn inspect_text_header(input: impl Read, fence: &Fence<'_>) -> Result<Shape> {
    let header = ShapeInspector::header().read_shape(input, fence)?;
    if header.samples == 0 {
        bail!("matrix has no sample columns");
    }
    Ok(header)
}

/// Capture source digests and decoded bounds in fixed-buffer scans. Text
/// header inspection skips the rest of the file when its digest is cached.
pub fn preflight_model_inputs<'a>(
    matrix: impl Into<CorrelationInput<'a>>,
    sheet: &Path,
    fence: &Fence<'_>,
) -> Result<CorrelationModelInputPlan> {
    let (mut matrix, header) = capture_header(matrix.into(), fence)?;
    if matrix.kind != "MATRIX" {
        matrix.kind = "MATRIX".into();
    }
    let (metadata, table) = capture_table_shape("METADATA", sheet, None, fence)?;
    let memory_bytes = input_memory(header, &matrix, table, &metadata)?;
    Ok(CorrelationModelInputPlan {
        matrix,
        metadata,
        header,
        table,
        memory_bytes,
    })
}
