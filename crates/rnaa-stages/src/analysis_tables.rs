//! Registered export formats and verified readers for analysis payloads.
use anyhow::{Context, Result, bail};
use rnaa_formats::{
    delimited::Tables,
    edge_h5::EdgeReader,
    matrix_h5::{MatrixKind, MatrixReader},
    table_h5::{TableKind, TableReader},
};
use rnaa_storage::{ArtifactKind, Fence, ManifestArtifact, manifest::VerifiedArtifactReader};
use std::{
    io::{self, Read, Write},
    path::Path,
};

/// Encoding and schema of a registered export input.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
pub enum TableFormat {
    Matrix { kind: MatrixKind, annotated: bool },
    Table(TableKind),
    Abundance,
    Edges,
    Text,
}

impl TableFormat {
    pub fn for_artifact(input: &ManifestArtifact) -> Self {
        if !crate::matrix_io::is_hdf5(Path::new(&input.path)) {
            return Self::Text;
        }
        input.kind.parse().map_or(Self::Text, Self::for_native_kind)
    }

    /// Schema required by a registered native analysis artifact.
    pub fn for_native_kind(kind: ArtifactKind) -> Self {
        let (kind, annotated) = match kind {
            ArtifactKind::Counts | ArtifactKind::UniqueForward | ArtifactKind::UniqueReverse => {
                (MatrixKind::Counts, true)
            }
            ArtifactKind::NormalizedCounts | ArtifactKind::Vst | ArtifactKind::TranscriptCounts => {
                (MatrixKind::Expression, true)
            }
            ArtifactKind::AdjustedMatrix => (MatrixKind::Expression, false),
            ArtifactKind::CorrDense => (MatrixKind::DenseCorrelation, false),
            ArtifactKind::DeTable => return Self::Table(TableKind::DeResults),
            ArtifactKind::TranscriptDeTable => {
                return Self::Table(TableKind::TranscriptResults);
            }
            ArtifactKind::SizeFactors => return Self::Table(TableKind::SizeFactors),
            ArtifactKind::QuantAbundanceH5 => return Self::Abundance,
            ArtifactKind::CorrEdges => return Self::Edges,
            _ => return Self::Text,
        };
        Self::Matrix { kind, annotated }
    }

    pub fn has_annotations(self) -> bool {
        matches!(
            self,
            Self::Matrix {
                annotated: true,
                ..
            } | Self::Table(TableKind::DeResults | TableKind::TranscriptResults)
        )
    }

    /// The writer formats native numeric values into text fields.
    pub fn has_numeric_columns(self) -> bool {
        matches!(self, Self::Matrix { .. } | Self::Table(_) | Self::Abundance)
    }

    pub fn has_anndata_projection(self) -> bool {
        matches!(
            self,
            Self::Matrix {
                kind: MatrixKind::Counts | MatrixKind::Expression,
                ..
            }
        )
    }
}

#[derive(Clone, Copy)]
pub struct EdgeProjection {
    pub decoded_bytes: u64,
    pub record_memory: u64,
}

/// Measure decoded record extents with fixed-size buffers before CSV allocates
/// a row, including when quoting or many small fields span multiple chunks.
pub fn inspect_edge_projection(
    input: &ManifestArtifact,
    fence: &Fence<'_>,
) -> Result<EdgeProjection> {
    let mut reader = TextTableReader::open(input, fence)?;
    let TextTableReader::Edges(edges) = &reader else {
        bail!("expected a native sparse edge table");
    };
    let decoded_bytes = edges.decoded_bytes();
    let shape = crate::corr::inspect_table_shape_reader(&mut reader, fence)?;
    reader.finish()?;
    // Cover the header and current record, allocation growth, and field offsets.
    let record_memory =
        u64::try_from(shape.max_record_bytes * 8 + (shape.samples as u128 + 1) * 128)
            .context("sparse edge record memory estimate overflow")?;
    Ok(EdgeProjection {
        decoded_bytes,
        record_memory,
    })
}

/// The TSV stream of a registered text table or native sparse edge table.
pub enum TextTableReader<'a> {
    Plain(Box<VerifiedArtifactReader<'a>>),
    Edges(EdgeReader<'a>),
}

impl<'a> TextTableReader<'a> {
    pub fn open(input: &ManifestArtifact, fence: &'a Fence<'a>) -> Result<Self> {
        if input.kind == ArtifactKind::CorrEdges.as_str() {
            let (file, observed) = input.open_verified_file(fence)?;
            Ok(Self::Edges(EdgeReader::from_verified_file(
                file, &observed, fence,
            )?))
        } else {
            Ok(Self::Plain(Box::new(input.reader_checked(fence)?)))
        }
    }

    pub fn finish(self) -> Result<()> {
        match self {
            Self::Plain(reader) => reader.finish(),
            Self::Edges(reader) => reader.finish(),
        }
    }
}

impl Read for TextTableReader<'_> {
    fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
        match self {
            Self::Plain(reader) => reader.read(bytes),
            Self::Edges(reader) => reader
                .read_checked(bytes)
                .map_err(|error| rnaa_storage::error::io_error(io::ErrorKind::Other, error)),
        }
    }
}

/// Authenticate a native table and check its expected kind before decoding rows.
pub fn open_table(
    input: &ManifestArtifact,
    expected: TableKind,
    fence: &Fence<'_>,
) -> Result<TableReader> {
    let (file, observed) = input.open_verified_file(fence)?;
    let reader = TableReader::open(file, Some(&observed), fence)?;
    if reader.shape().kind != expected {
        bail!("native HDF5 table kind differs from its registered artifact");
    }
    Ok(reader)
}

pub fn table_export_memory(input: &ManifestArtifact, fence: &Fence<'_>) -> Result<u64> {
    let (file, observed) = input.open_verified_file(fence)?;
    TableReader::export_memory_bytes(file, &observed, fence)
}

fn open_matrix(
    input: &ManifestArtifact,
    expected: MatrixKind,
    fence: &Fence<'_>,
) -> Result<MatrixReader> {
    let reader = crate::matrix_io::open_hdf5(input, fence)?;
    if reader.shape().kind != expected {
        bail!("native matrix kind differs from its registered artifact");
    }
    Ok(reader)
}

/// The caller reserves the bounded HDF5 parsing and decoded label memory.
/// Text is written to the supplied export stream.
pub fn export_hdf5(
    input: &ManifestArtifact,
    outputs: Tables<impl Write>,
    fence: &Fence<'_>,
) -> Result<(u64, u64)> {
    let annotation_columns = outputs.primary_annotation_columns();
    let expected = match TableFormat::for_artifact(input) {
        TableFormat::Matrix { kind, .. } => {
            let reader = open_matrix(input, kind, fence)?;
            let shape = reader.shape();
            reader.export(outputs, fence)?;
            return Ok((shape.rows, shape.columns + 1 + annotation_columns));
        }
        TableFormat::Table(kind) => kind,
        _ => bail!("unsupported native analysis table artifact"),
    };
    let reader = open_table(input, expected, fence)?;
    let shape = reader.shape();
    let columns = reader.exported_columns() as u64;
    reader.export(outputs, fence)?;
    Ok((shape.rows, 1 + columns + annotation_columns))
}

/// Write a native sample matrix as AnnData (samples x genes). The caller
/// reserves the in-memory projection based on the authenticated matrix shape.
pub fn export_h5ad(
    input: &ManifestArtifact,
    output: impl Write,
    fence: &Fence<'_>,
) -> Result<(u64, u64)> {
    let TableFormat::Matrix {
        kind: expected @ (MatrixKind::Counts | MatrixKind::Expression),
        ..
    } = TableFormat::for_artifact(input)
    else {
        bail!(
            "only native counts, normalized, vst and adjusted matrices have an AnnData projection"
        );
    };
    let reader = open_matrix(input, expected, fence)?;
    rnaa_formats::anndata::write_h5ad(&reader, output, fence)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_formats::table_h5::{TableValues, write};
    #[test]
    fn registered_kind_and_consumed_bytes_are_verified_before_projection() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("size_factors.h5");
        write(
            std::fs::File::create(&path)?,
            TableValues {
                kind: TableKind::SizeFactors,
                ids: &["sample1"],
                annotations: None,
                estimability: None,
                stagewise: false,
                value: &|_, _| Some(1.25),
            },
            &Fence::never(),
        )?;
        let wrong_kind = ManifestArtifact::snapshot("DE_TABLE", &path)?;
        let mut output = Vec::new();
        assert!(
            export_hdf5(
                &wrong_kind,
                Tables::single(&mut output, b'\t', false),
                &Fence::never()
            )
            .is_err()
        );
        assert!(output.is_empty());
        let input = ManifestArtifact::snapshot("SIZE_FACTORS", &path)?;
        let mut bytes = std::fs::read(&path)?;
        bytes[0] ^= 1;
        std::fs::write(&path, bytes)?;
        assert!(
            export_hdf5(
                &input,
                Tables::single(&mut output, b'\t', false),
                &Fence::never()
            )
            .is_err()
        );
        assert!(output.is_empty());
        Ok(())
    }
}
