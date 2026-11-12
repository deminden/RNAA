//! Inspect canonical native results through the actual text projection boundary.
#![allow(dead_code)]
use std::{io::Cursor, path::Path};
pub fn de_table(path: &Path) -> csv::Reader<Cursor<Vec<u8>>> {
    let source = rnaa_core::ManifestArtifact::snapshot("DE_TABLE", path).unwrap();
    let mut bytes = Vec::new();
    rnaa_stages::analysis_tables::export_hdf5(&source, &mut bytes, b'\t', false, &|| Ok(()))
        .unwrap();
    csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(Cursor::new(bytes))
}

pub fn matrix(path: &Path) -> anyhow::Result<rnaa_formats::matrix::MatrixData> {
    if path.extension().is_none_or(|ext| ext != "h5") {
        return rnaa_formats::matrix::read_matrix_tsv(path);
    }
    let source = rnaa_core::ManifestArtifact::snapshot("MATRIX", path)?;
    let reader = rnaa_stages::matrix_io::open_hdf5(&source, &|| Ok(()))?;
    Ok(rnaa_formats::matrix::MatrixData {
        row_ids: (0..reader.shape().rows)
            .map(|row| reader.row_id(row, &|| Ok(())))
            .collect::<anyhow::Result<_>>()?,
        col_ids: reader.columns(&|| Ok(()))?,
        values: (0..reader.shape().rows)
            .map(|row| reader.row_values(row, &|| Ok(())))
            .collect::<anyhow::Result<_>>()?,
    })
}
pub fn export_matrix(input: impl AsRef<Path>, output: impl AsRef<Path>) -> anyhow::Result<()> {
    let matrix = matrix(input.as_ref())?;
    rnaa_formats::matrix::write_matrix_tsv(output.as_ref(), &matrix)
}
pub fn write_native_matrix(
    path: &Path,
    matrix: &rnaa_formats::matrix::MatrixData,
) -> anyhow::Result<()> {
    use rnaa_formats::matrix_h5::{MatrixKind, MatrixPlan, MatrixWriter};
    let plan = MatrixPlan::new(
        matrix.row_ids.len() as u64,
        matrix.col_ids.len() as u64,
        MatrixKind::Expression,
        false,
        MatrixPlan::labels_size(&matrix.row_ids, &matrix.col_ids, None)?,
    )?;
    let mut writer = MatrixWriter::create(path, plan, plan.output_bytes, &|| Ok(()))?;
    for row in &matrix.values {
        writer.push_f64(row, &|| Ok(()))?;
    }
    writer.finish(&matrix.row_ids, &matrix.col_ids, None, &|| Ok(()))
}
