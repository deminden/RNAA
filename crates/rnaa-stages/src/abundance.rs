//! Native HDF5 and explicitly declared external TSV abundance inputs.
use crate::matrix_io::is_hdf5;
use anyhow::{Context, Result};
use rnaa_formats::quant_h5::{QuantReader, QuantRow, visit_tsv};
use rnaa_storage::{Fence, ManifestArtifact, QuantArtifacts};
use std::{
    io::Write,
    path::{Path, PathBuf},
};

/// Select a run's abundance and the matching provenance document together.
pub fn run_paths(dir: &Path) -> (PathBuf, PathBuf) {
    let import = dir.join(QuantArtifacts::EXTERNAL_DECLARATION);
    if import.exists() {
        (dir.join(QuantArtifacts::EXTERNAL_ABUNDANCE), import)
    } else {
        (
            dir.join(QuantArtifacts::ABUNDANCE_H5),
            dir.join(QuantArtifacts::MANIFEST),
        )
    }
}

/// Upper bounds for transcript rows and decoded identifier bytes used in DE
/// admission. Inspect the original artifact without retaining decoder state.
pub fn bounds(input: &ManifestArtifact, fence: &Fence<'_>) -> Result<(u64, u64)> {
    if is_hdf5(Path::new(&input.path)) {
        let shape = open_hdf5(input, fence)?.shape();
        verify(input, fence)?;
        return Ok((shape.transcripts, shape.identifier_bytes));
    }
    let rows = input.text_row_bound(fence)?;
    verify(input, fence)?;
    Ok((rows, input.bytes))
}

pub fn verify(input: &ManifestArtifact, fence: &Fence<'_>) -> Result<()> {
    input.require_current(fence, "scientific abundance changed after admission")
}

fn open_hdf5(input: &ManifestArtifact, fence: &Fence<'_>) -> Result<QuantReader> {
    let (file, observed) = input.open_verified_file(fence)?;
    QuantReader::open(file, Some(&observed), fence)
}

pub(crate) fn visit(
    path: &Path,
    expected: Option<&[ManifestArtifact]>,
    fence: &Fence<'_>,
    row: impl FnMut(QuantRow<f64, &str>) -> Result<()>,
) -> Result<()> {
    let captured;
    let input = if let Some(inputs) = expected {
        inputs
            .iter()
            .find(|input| {
                Path::new(&input.path) == path
                    && (input.kind.starts_with("ABUNDANCE:")
                        || matches!(input.kind.as_str(), "ABUNDANCE" | "ABUNDANCE_H5"))
            })
            .context("abundance input is absent from the frozen scientific request")?
    } else {
        captured = ManifestArtifact::snapshot_checked("ABUNDANCE", path, fence)?;
        &captured
    };
    if is_hdf5(path) {
        open_hdf5(input, fence)?.visit(fence, row)
    } else {
        // Sequential text: authenticate exactly the bytes the parser consumes.
        visit_tsv(input.reader_checked(fence)?, Some(0.0), fence, row)
            .with_context(|| format!("read abundance table {}", path.display()))?
            .finish()
    }
}

/// Generate an interchange table without adding it to a native count generation.
pub fn export_hdf5(
    input: &ManifestArtifact,
    output: impl Write,
    delimiter: u8,
    fence: &Fence<'_>,
) -> Result<u64> {
    let reader = open_hdf5(input, fence)?;
    reader.export(output, delimiter, fence)?;
    Ok(reader.shape().transcripts)
}

#[cfg(test)]
mod tests;
