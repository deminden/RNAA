//! Typed numerical rows from authenticated native HDF5 or explicitly supplied TSV.
use super::{
    CorrelationInput,
    limits::{BoundedMatrixReader, Shape, ShapeInspector},
};
use crate::matrix_io::{finish_hdf5, is_hdf5, open_hdf5};
use anyhow::{Context, Result};
use rnaa_formats::{
    matrix::{append_matrix_row, matrix_csv_error, matrix_tsv, validate_axis_ids},
    matrix_h5::{MatrixKind, MatrixReader, MatrixShape},
};
use rnaa_storage::{Fence, ManifestArtifact, error::Condition, manifest::VerifiedArtifactReader};
use std::{borrow::Cow, fs, path::Path};

pub(super) fn native_shape(shape: MatrixShape) -> Result<Shape> {
    Ok(Shape {
        genes: shape.rows.try_into()?,
        samples: shape.columns.try_into()?,
        max_id: shape.max_row_id_bytes.try_into()?,
        id_bytes: shape.row_id_bytes as u128,
        header_bytes: shape.column_id_bytes as u128 + 7,
        max_record_bytes: shape.max_row_id_bytes as u128 + shape.columns as u128 * 8,
    })
}
pub(super) fn expression_plan(
    shape: Shape,
    rows: u128,
) -> Result<rnaa_formats::matrix_h5::MatrixPlan> {
    use rnaa_formats::matrix_h5::{MatrixKind, MatrixPlan};
    let labels = rows
        .checked_mul(shape.max_id as u128)
        .map(|n| n.min(shape.id_bytes))
        .and_then(|n| n.checked_add(shape.header_bytes))
        .and_then(|n| n.checked_add((rows + shape.samples as u128 + 2).checked_mul(8)?))
        .context("matrix label size overflow")?;
    MatrixPlan::new(
        rows.try_into()?,
        shape.samples.max(1) as u64,
        MatrixKind::Expression,
        false,
        labels.try_into()?,
    )
}

pub(super) fn transform_memory(
    shape: Shape,
    bookkeeping_per_gene: u128,
    native: rnaa_formats::matrix_h5::MatrixPlan,
    input_bytes: u64,
) -> Result<u128> {
    // Native working bytes include the fixed 64 MiB process allowance.
    [
        shape.id_bytes.checked_mul(8),
        (shape.genes as u128).checked_mul(bookkeeping_per_gene),
        shape.header_bytes.checked_mul(8),
        shape.max_record_bytes.checked_mul(8),
        (shape.samples as u128).checked_mul(1024),
        Some(u128::from(input_bytes / 64)),
    ]
    .into_iter()
    .try_fold(u128::from(native.working_bytes()?), |bytes, term| {
        bytes.checked_add(term?)
    })
    .context("matrix transformation memory estimate overflow")
}

pub(super) fn check_destination<'a>(
    output: &Path,
    inputs: impl IntoIterator<Item = &'a ManifestArtifact>,
    operation: &str,
) -> Result<()> {
    let target = match fs::canonicalize(output) {
        Ok(path) => path,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => fs::canonicalize(
            output
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .unwrap_or(Path::new(".")),
        )?
        .join(
            output
                .file_name()
                .with_context(|| format!("{operation} output has no file name"))?,
        ),
        Err(error) => return Err(error.into()),
    };
    for input in inputs {
        if fs::canonicalize(&input.path)? == target {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "{operation} output cannot replace an input file"
            )));
        }
    }
    Ok(())
}
pub(super) fn inspect(source: &ManifestArtifact, fence: &Fence<'_>) -> Result<Shape> {
    Ok(capture_shape(
        CorrelationInput::Verified(source),
        &source.kind,
        false,
        fence,
    )?
    .1)
}

pub(super) fn capture_shape(
    source: CorrelationInput<'_>,
    kind: &str,
    header_only: bool,
    fence: &Fence<'_>,
) -> Result<(ManifestArtifact, Shape)> {
    if is_hdf5(source.path()) {
        let artifact = source.into_witness(kind, fence)?;
        let reader = open_hdf5(&artifact, fence)?;
        let mut shape = native_shape(reader.shape())?;
        finish_hdf5(reader, &artifact, fence)?;
        if header_only {
            shape.genes = 0;
        }
        return Ok((artifact, shape));
    }
    let mut input = match source {
        CorrelationInput::Path {
            path,
            admitted_bytes,
        } => VerifiedArtifactReader::capture_checked(kind, path, admitted_bytes, fence)?,
        CorrelationInput::Verified(artifact) => artifact.reader_checked(fence)?,
    };
    if header_only {
        let shape = ShapeInspector::header().read_shape(&mut input, fence)?;
        anyhow::ensure!(shape.samples > 0, "matrix has no sample columns");
        Ok((input.finish_prefix()?, shape))
    } else {
        let shape = ShapeInspector::table().read_shape(&mut input, fence)?;
        Ok((input.finish_witness()?, shape))
    }
}

type TextRows<'a> = csv::Reader<BoundedMatrixReader<VerifiedArtifactReader<'a>>>;
enum Body<'a> {
    Text(Box<TextRows<'a>>),
    Native(Box<MatrixReader>),
}

pub(super) enum RowLocation<'a> {
    Text(&'a csv::StringRecord),
    Native(u64, &'a MatrixReader),
}

pub(super) struct Rows<'a> {
    body: Body<'a>,
    source: &'a ManifestArtifact,
    samples: Vec<String>,
    row: u64,
    record: csv::StringRecord,
    fence: &'a Fence<'a>,
}
impl<'a> Rows<'a> {
    pub(super) fn open(
        source: &'a ManifestArtifact,
        shape: Shape,
        header_only: bool,
        fence: &'a Fence<'a>,
    ) -> Result<Self> {
        let path = Path::new(&source.path);
        let (body, samples) = if is_hdf5(path) {
            let reader = open_hdf5(source, fence)?;
            let actual = native_shape(reader.shape())?;
            let matches = if header_only {
                actual.samples == shape.samples && actual.header_bytes <= shape.header_bytes
            } else {
                actual == shape
            };
            if !matches {
                return Err(Condition::InputChanged
                    .with_message("native matrix shape differs from its admitted bounds"));
            }
            let columns = reader.columns(fence)?;
            validate_axis_ids(&columns, "sample", fence)?;
            (Body::Native(Box::new(reader)), columns)
        } else {
            let input = source.reader_checked(fence)?;
            let bounded = if header_only {
                BoundedMatrixReader::for_model_header(input, shape)
            } else {
                BoundedMatrixReader::new(input, shape, "numerical matrix")
            };
            let (reader, columns) = matrix_tsv(bounded, fence)?;
            (Body::Text(Box::new(reader)), columns)
        };
        Ok(Self {
            body,
            source,
            samples,
            row: 0,
            record: csv::StringRecord::new(),
            fence,
        })
    }
    pub(super) fn samples(&self) -> &[String] {
        &self.samples
    }

    pub(super) fn native(&self) -> Option<&MatrixReader> {
        match &self.body {
            Body::Native(reader) => Some(reader),
            Body::Text(_) => None,
        }
    }

    pub(super) fn next_into(&mut self, values: &mut Vec<f64>) -> Result<Option<String>> {
        Ok(self.next_row(values)?.map(|(gene, _)| gene.into_owned()))
    }

    pub(super) fn next_row(
        &mut self,
        values: &mut Vec<f64>,
    ) -> Result<Option<(Cow<'_, str>, RowLocation<'_>)>> {
        match &mut self.body {
            Body::Native(reader) => {
                let shape = reader.shape();
                if self.row >= shape.rows {
                    self.fence.check()?;
                    return Ok(None);
                }
                let row = self.row;
                let gene = reader.row_id(row, self.fence)?;
                let offset = values.len();
                reader.append_row_values(row, values, self.fence)?;
                // Native expression and count readers already check the values.
                if gene.trim().is_empty()
                    || (shape.kind == MatrixKind::DenseCorrelation
                        && values[offset..].iter().any(|v| !v.is_finite()))
                {
                    return Err(Condition::InvalidInput
                        .with_message("matrix IDs must be nonempty and values finite"));
                }
                self.row += 1;
                Ok(Some((gene.into(), RowLocation::Native(row, reader))))
            }
            Body::Text(reader) => {
                if !reader
                    .read_record(&mut self.record)
                    .map_err(matrix_csv_error)?
                {
                    return Ok(None);
                }
                let gene = append_matrix_row(&self.record, self.samples.len(), values, self.fence)?;
                Ok(Some((gene.into(), RowLocation::Text(&self.record))))
            }
        }
    }
    pub(super) fn finish(self) -> Result<Vec<String>> {
        let (source, fence) = (self.source, self.fence);
        let (samples, native) = self.into_parts()?;
        if let Some(reader) = native {
            finish_hdf5(reader, source, fence)?;
        }
        fence.poll()?;
        Ok(samples)
    }

    /// Finish sequential verification and retain the native reader for indexed reads.
    pub(super) fn into_parts(self) -> Result<(Vec<String>, Option<MatrixReader>)> {
        match self.body {
            Body::Text(reader) => {
                reader.into_inner().into_inner().finish_prefix()?;
                Ok((self.samples, None))
            }
            Body::Native(reader) => Ok((self.samples, Some(*reader))),
        }
    }
}

fn changed_shape() -> anyhow::Error {
    Condition::InputChanged.with_message("matrix shape changed after inspection")
}

pub(super) struct Matrix {
    pub genes: Vec<String>,
    pub samples: Vec<String>,
    pub values: Vec<f64>,
}

impl Matrix {
    pub fn rows(&self) -> std::slice::ChunksExact<'_, f64> {
        self.values.chunks_exact(self.samples.len())
    }
}

/// Read the verified labels and row-major values once, in their original order.
pub(super) fn read_flat(
    source: &ManifestArtifact,
    shape: Shape,
    fence: &Fence<'_>,
) -> Result<Matrix> {
    let mut rows = Rows::open(source, shape, false, fence)?;
    if rows.samples().len() != shape.samples {
        return Err(changed_shape());
    }
    let count = shape
        .genes
        .checked_mul(shape.samples)
        .context("correlation matrix shape overflow")?;
    let mut values = Vec::new();
    values
        .try_reserve_exact(count)
        .context("correlation matrix allocation failed")?;
    let mut genes = Vec::with_capacity(shape.genes);
    for _ in 0..shape.genes {
        genes.push(rows.next_into(&mut values)?.ok_or_else(changed_shape)?);
    }
    if rows.next_into(&mut Vec::new())?.is_some() {
        return Err(changed_shape());
    }
    let samples = rows.finish()?;
    validate_axis_ids(&genes, "gene", fence)?;
    Ok(Matrix {
        genes,
        samples,
        values,
    })
}
