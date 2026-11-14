//! Typed numerical rows from authenticated native HDF5 or explicitly supplied TSV.
use super::limits::{BoundedMatrixReader, Shape, inspect_table_shape_reader};
use crate::matrix_source::{MatrixSource, ScientificMatrixReader};
use anyhow::{Context, Result, bail};
use rnaa_core::{ManifestArtifact, manifest::VerifiedArtifactReader};
use rnaa_formats::{matrix::MatrixData, matrix_h5::MatrixShape};
#[cfg(test)]
use std::path::Path;
use std::{collections::BTreeSet, io::Read};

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
pub(super) fn expression_plan(shape: Shape) -> Result<rnaa_formats::matrix_h5::MatrixPlan> {
    use rnaa_formats::matrix_h5::{MatrixKind, MatrixPlan};
    let labels = shape
        .id_bytes
        .checked_add(shape.header_bytes)
        .and_then(|n| {
            n.checked_add((shape.genes as u128 + shape.samples as u128 + 2).checked_mul(8)?)
        })
        .context("matrix label size overflow")?;
    MatrixPlan::new(
        shape.genes as u64,
        shape.samples as u64,
        MatrixKind::Expression,
        false,
        labels.try_into()?,
    )
}
pub(super) fn inspect(source: &ManifestArtifact, check: &impl Fn() -> Result<()>) -> Result<Shape> {
    inspect_source(MatrixSource::Original(source), check)
}
pub(super) fn inspect_source(
    source: MatrixSource<'_>,
    check: &impl Fn() -> Result<()>,
) -> Result<Shape> {
    if source.is_hdf5() {
        let reader = ScientificMatrixReader::open(source, check)?;
        let shape = native_shape(reader.shape())?;
        reader.finish(check)?;
        Ok(shape)
    } else {
        let source = source.identity();
        let mut input = source.reader_checked(check)?;
        let shape = inspect_table_shape_reader(&mut input, check)?;
        input.finish()?;
        Ok(shape)
    }
}

type TextRows<'a, F> = csv::Reader<BoundedMatrixReader<VerifiedArtifactReader<&'a F>>>;
enum Body<'a, F: Fn() -> Result<()>> {
    Text(Box<TextRows<'a, F>>),
    Native(Box<ScientificMatrixReader<'a>>),
}
pub(super) struct Rows<'a, F: Fn() -> Result<()>> {
    body: Body<'a, F>,
    samples: Vec<String>,
    row: u64,
    check: &'a F,
}
impl<'a, F: Fn() -> Result<()>> Rows<'a, F> {
    pub(super) fn open(
        source: &'a ManifestArtifact,
        shape: Shape,
        header_only: bool,
        check: &'a F,
    ) -> Result<Self> {
        Self::open_source(MatrixSource::Original(source), shape, header_only, check)
    }
    pub(super) fn open_source(
        source: MatrixSource<'a>,
        shape: Shape,
        header_only: bool,
        check: &'a F,
    ) -> Result<Self> {
        let (body, samples) = if source.is_hdf5() {
            let reader = ScientificMatrixReader::open(source, check)?;
            let actual = native_shape(reader.shape())?;
            if actual.samples != shape.samples
                || actual.header_bytes > shape.header_bytes
                || (!header_only
                    && (actual.genes != shape.genes
                        || actual.id_bytes > shape.id_bytes
                        || actual.max_id > shape.max_id))
            {
                bail!("native matrix shape differs from its admitted bounds");
            }
            let columns = reader.columns(check)?;
            (Body::Native(Box::new(reader)), columns)
        } else {
            let source = source.identity();
            let input = source.reader_checked(check)?;
            let bounded = if header_only {
                BoundedMatrixReader::for_model_header(input, shape)
            } else {
                BoundedMatrixReader::for_numerical_matrix(input, shape)
            };
            let mut reader = csv::ReaderBuilder::new()
                .delimiter(b'\t')
                .buffer_capacity(64 * 1024)
                .from_reader(bounded);
            let columns = reader
                .headers()?
                .iter()
                .skip(1)
                .map(str::to_owned)
                .collect();
            (Body::Text(Box::new(reader)), columns)
        };
        if samples.is_empty()
            || samples.iter().any(|id| id.trim().is_empty())
            || samples.iter().collect::<BTreeSet<_>>().len() != samples.len()
        {
            bail!("matrix contains duplicate or empty sample IDs");
        }
        Ok(Self {
            body,
            samples,
            row: 0,
            check,
        })
    }
    pub(super) fn samples(&self) -> &[String] {
        &self.samples
    }
    pub(super) fn next(&mut self) -> Result<Option<(String, Vec<f64>)>> {
        if self.row.is_multiple_of(256) {
            (self.check)()?;
        }
        let row = match &mut self.body {
            Body::Native(reader) => {
                if self.row >= reader.shape().rows {
                    return Ok(None);
                }
                (
                    reader.row_id(self.row, self.check)?,
                    reader.row_values(self.row, self.check)?,
                )
            }
            Body::Text(reader) => {
                let mut record = csv::StringRecord::new();
                if !reader.read_record(&mut record)? {
                    return Ok(None);
                }
                let gene = record.get(0).unwrap_or_default().to_owned();
                let values = record
                    .iter()
                    .skip(1)
                    .enumerate()
                    .map(|(i, field)| {
                        if i > 0 && i.is_multiple_of(1024) {
                            (self.check)()?;
                        }
                        field
                            .parse::<f64>()
                            .with_context(|| format!("failed to parse float '{field}'"))
                    })
                    .collect::<Result<Vec<_>>>()?;
                (gene, values)
            }
        };
        if row.0.trim().is_empty()
            || row.1.len() != self.samples.len()
            || row.1.iter().any(|v| !v.is_finite())
        {
            bail!("matrix IDs must be nonempty and values finite with matching sample dimensions");
        }
        self.row += 1;
        Ok(Some(row))
    }
    pub(super) fn finish(self) -> Result<()> {
        match self.body {
            Body::Text(reader) => {
                let mut source = (*reader).into_inner().into_inner();
                let mut buffer = [0_u8; 64 * 1024];
                while source.read(&mut buffer)? != 0 {}
                source.finish()?;
            }
            Body::Native(reader) => reader.finish(self.check)?,
        }
        (self.check)()
    }
}

pub(super) fn read(
    source: &ManifestArtifact,
    shape: Shape,
    check: &impl Fn() -> Result<()>,
) -> Result<MatrixData> {
    let mut rows = Rows::open(source, shape, false, check)?;
    let mut result = MatrixData {
        row_ids: Vec::new(),
        col_ids: rows.samples().to_vec(),
        values: Vec::new(),
    };
    while let Some((gene, values)) = rows.next()? {
        result.row_ids.push(gene);
        result.values.push(values);
    }
    rows.finish()?;
    if result.row_ids.len() != shape.genes {
        bail!("matrix shape changed after inspection");
    }
    result.validate_checked(check)?;
    Ok(result)
}

#[cfg(test)]
pub(super) fn text_for_test(path: &Path) -> Result<Vec<u8>> {
    if !crate::matrix_io::is_hdf5(path) {
        return Ok(std::fs::read(path)?);
    }
    let source = ManifestArtifact::snapshot("MATRIX", path)?;
    let reader = crate::matrix_io::open_hdf5(&source, &|| Ok(()))?;
    let mut text = Vec::new();
    reader.export(&mut text, b'\t', false, &|| Ok(()))?;
    Ok(text)
}
#[cfg(test)]
pub(super) fn read_for_test(path: &Path) -> Result<MatrixData> {
    let source = ManifestArtifact::snapshot("MATRIX", path)?;
    let shape = inspect(&source, &|| Ok(()))?;
    read(&source, shape, &|| Ok(()))
}

#[cfg(test)]
pub(super) fn write_for_test(path: &Path, matrix: &MatrixData) -> Result<()> {
    use rnaa_formats::matrix_h5::{MatrixKind, MatrixPlan, MatrixWriter};
    let labels = MatrixPlan::labels_size(&matrix.row_ids, &matrix.col_ids, None)?;
    let plan = MatrixPlan::new(
        matrix.row_ids.len() as u64,
        matrix.col_ids.len() as u64,
        MatrixKind::Expression,
        false,
        labels,
    )?;
    let mut writer = MatrixWriter::create(path, plan, plan.output_bytes, &|| Ok(()))?;
    for row in &matrix.values {
        writer.push_f64(row, &|| Ok(()))?;
    }
    writer.finish(&matrix.row_ids, &matrix.col_ids, None, &|| Ok(()))
}
