//! Small whole-matrix fixtures for tests of the streaming formats.
use super::{append_matrix_row, matrix_csv_error, matrix_tsv, validate_axis_ids};
use anyhow::{Context, Result, ensure};
use csv::WriterBuilder;
use rnaa_runtime::Fence;
use std::{fs::File, io::Read, path::Path};

#[derive(Debug, Clone)]
pub struct MatrixData {
    pub row_ids: Vec<String>,
    pub col_ids: Vec<String>,
    pub values: Vec<Vec<f64>>,
}

/// Read a whole matrix from either fixture format.
pub fn read_matrix(path: &Path) -> Result<MatrixData> {
    if path.extension().is_none_or(|ext| ext != "h5") {
        return read_matrix_tsv(path);
    }
    let fence = &Fence::never();
    let reader = crate::matrix_h5::MatrixReader::open(File::open(path)?, None, fence)?;
    let rows = 0..reader.shape().rows;
    let matrix = MatrixData {
        row_ids: rows
            .clone()
            .map(|row| reader.row_id(row, fence))
            .collect::<Result<_>>()?,
        col_ids: reader.columns(fence)?,
        values: rows
            .map(|row| reader.row_values(row, fence))
            .collect::<Result<_>>()?,
    };
    reader.verify_input()?;
    Ok(matrix)
}

/// Write a native expression fixture, preserving the optional row annotations.
pub fn write_expression_hdf5(
    path: &Path,
    matrix: &MatrixData,
    annotations: Option<&[(&str, &str)]>,
) -> Result<()> {
    use crate::matrix_h5::{MatrixKind, MatrixPlan, MatrixWriter};
    matrix.validate_layout()?;
    let fence = &Fence::never();
    let plan = MatrixPlan::from_labels(
        MatrixKind::Expression,
        &matrix.row_ids,
        &matrix.col_ids,
        annotations,
    )?;
    let mut writer = MatrixWriter::create(path, plan, plan.output_bytes, fence)?;
    for row in &matrix.values {
        writer.push_f64(row, fence)?;
    }
    writer.finish(&matrix.row_ids, &matrix.col_ids, annotations, fence)
}

impl MatrixData {
    fn validate_layout(&self) -> Result<()> {
        let fence = &Fence::never();
        validate_axis_ids(&self.row_ids, "gene", fence)?;
        validate_axis_ids(&self.col_ids, "sample", fence)?;
        ensure!(
            self.row_ids.len() == self.values.len()
                && self
                    .values
                    .iter()
                    .all(|row| row.len() == self.col_ids.len()),
            "fixture matrix values differ from the label dimensions"
        );
        Ok(())
    }
}

pub fn read_matrix_tsv(path: &Path) -> Result<MatrixData> {
    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    read_matrix_from_reader(file)
}

pub fn write_matrix_tsv(path: &Path, matrix: &MatrixData) -> Result<()> {
    matrix.validate_layout()?;
    ensure!(
        matrix
            .values
            .iter()
            .flatten()
            .all(|value| value.is_finite()),
        "fixture matrix values must be finite"
    );
    let mut writer = WriterBuilder::new()
        .delimiter(b'\t')
        .from_path(path)
        .with_context(|| format!("failed to create {}", path.display()))?;
    let mut header = vec!["gene_id".to_string()];
    header.extend(matrix.col_ids.iter().cloned());
    writer.write_record(header)?;

    for (row_id, values) in matrix.row_ids.iter().zip(&matrix.values) {
        let mut record = vec![row_id.clone()];
        record.extend(values.iter().map(|value| value.to_string()));
        writer.write_record(record)?;
    }
    writer.flush()?;
    Ok(())
}

pub(super) fn read_matrix_from_reader<R: Read>(reader: R) -> Result<MatrixData> {
    let fence = &Fence::never();
    let (mut reader, col_ids) = matrix_tsv(reader, fence)?;
    let mut row_ids = Vec::new();
    let mut values = Vec::new();
    let mut record = csv::StringRecord::new();
    while reader.read_record(&mut record).map_err(matrix_csv_error)? {
        let mut row_values = Vec::with_capacity(col_ids.len());
        row_ids.push(append_matrix_row(&record, col_ids.len(), &mut row_values, fence)?.into());
        values.push(row_values);
    }
    validate_axis_ids(&row_ids, "gene", fence)?;
    Ok(MatrixData {
        row_ids,
        col_ids,
        values,
    })
}
