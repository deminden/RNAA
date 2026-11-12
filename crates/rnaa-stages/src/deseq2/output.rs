//! Serialize borrowed native buffers without materializing another matrix.
#[cfg(test)]
use anyhow::bail;
use anyhow::{Context, Result};
use csv::ReaderBuilder;
#[cfg(test)]
use csv::WriterBuilder;
use std::{collections::HashMap, path::Path};

pub(super) type Annotation = HashMap<String, (String, String)>;

#[cfg(test)]
use std::{collections::BTreeSet, fmt::Display};

#[cfg(test)]
pub(super) trait Value: Display {
    fn valid(&self) -> bool;
}
#[cfg(test)]
impl Value for f64 {
    fn valid(&self) -> bool {
        self.is_finite()
    }
}
#[cfg(test)]
impl Value for u32 {
    fn valid(&self) -> bool {
        true
    }
}

#[cfg(test)]
pub(super) fn write_matrices<T: Value>(
    plain: &Path,
    annotated: &Path,
    genes: &[String],
    samples: &[String],
    values: &[T],
    annotation: &Annotation,
) -> Result<()> {
    if genes.is_empty()
        || samples.is_empty()
        || genes.len().checked_mul(samples.len()) != Some(values.len())
    {
        bail!("matrix must have nonempty rows/columns and match sample dimensions");
    }
    for (label, ids) in [("gene", genes), ("sample", samples)] {
        if ids.iter().any(|id| id.trim().is_empty())
            || ids.iter().collect::<BTreeSet<_>>().len() != ids.len()
        {
            bail!("matrix contains duplicate or empty {label} IDs");
        }
    }
    if values.iter().any(|value| !value.valid()) {
        bail!("matrix values must be finite");
    }
    let mut plain = WriterBuilder::new().delimiter(b'\t').from_path(plain)?;
    let mut annotated = WriterBuilder::new().delimiter(b'\t').from_path(annotated)?;
    plain.write_record(std::iter::once("gene_id").chain(samples.iter().map(String::as_str)))?;
    annotated.write_record(
        ["gene_id", "gene_symbol", "gene_biotype"]
            .into_iter()
            .chain(samples.iter().map(String::as_str)),
    )?;
    // Only one row of decimal strings exists, shared by both writers. The native
    // numeric buffer and identifier slices remain borrowed throughout.
    let mut row = Vec::with_capacity(samples.len());
    for (gene, values) in genes.iter().zip(values.chunks_exact(samples.len())) {
        row.clear();
        row.extend(values.iter().map(ToString::to_string));
        plain.write_record(std::iter::once(gene.as_str()).chain(row.iter().map(String::as_str)))?;
        let (symbol, biotype) = annotation
            .get(gene)
            .map(|(symbol, biotype)| (symbol.as_str(), biotype.as_str()))
            .unwrap_or(("", ""));
        annotated.write_record(
            [gene.as_str(), symbol, biotype]
                .into_iter()
                .chain(row.iter().map(String::as_str)),
        )?;
    }
    plain.flush()?;
    annotated.flush()?;
    Ok(())
}

pub(super) fn read_annotation(path: &Path) -> Result<Annotation> {
    let mut reader = ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(path)
        .with_context(|| format!("failed to open {}", path.display()))?;
    let headers = reader.headers()?;
    let gene = headers
        .iter()
        .position(|header| header == "gene_id")
        .context("gene annotation is missing gene_id")?;
    let symbol = headers.iter().position(|header| header == "gene_name");
    let biotype = headers.iter().position(|header| header == "gene_biotype");
    let mut annotation = Annotation::new();
    for row in reader.records() {
        let row = row?;
        annotation.insert(
            row.get(gene).unwrap_or_default().into(),
            (
                symbol
                    .and_then(|index| row.get(index))
                    .unwrap_or_default()
                    .into(),
                biotype
                    .and_then(|index| row.get(index))
                    .unwrap_or_default()
                    .into(),
            ),
        );
    }
    Ok(annotation)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn borrowed_float_output_matches_matrix_writer_and_quotes_annotation() -> Result<()> {
        let root = tempfile::tempdir()?;
        let plain = root.path().join("plain.tsv");
        let annotated = root.path().join("annotated.tsv");
        let expected = root.path().join("expected.tsv");
        let genes: Vec<String> = vec!["gene\t1".into(), "gene2".into()];
        let samples = vec!["sample\"1".into(), "sample2".into()];
        let values = [0.0, -0.0, 1e-300, f64::MAX];
        let annotation =
            Annotation::from([(genes[0].clone(), ("name\nline".into(), "type\t1".into()))]);
        write_matrices(&plain, &annotated, &genes, &samples, &values, &annotation)?;
        rnaa_formats::matrix::write_matrix_tsv(
            &expected,
            &rnaa_formats::matrix::MatrixData {
                row_ids: genes.clone(),
                col_ids: samples.clone(),
                values: values.chunks(2).map(<[f64]>::to_vec).collect(),
            },
        )?;
        assert_eq!(fs::read(plain)?, fs::read(expected)?);
        let mut reader = ReaderBuilder::new().delimiter(b'\t').from_path(annotated)?;
        let rows = reader
            .records()
            .collect::<std::result::Result<Vec<_>, _>>()?;
        assert_eq!(&rows[0][0], "gene\t1");
        assert_eq!(&rows[0][1], "name\nline");
        assert_eq!(&rows[0][2], "type\t1");
        assert_eq!(&rows[1][1], "");
        Ok(())
    }

    #[test]
    fn integer_output_preserves_prior_float_count_serialization() -> Result<()> {
        let root = tempfile::tempdir()?;
        let genes = vec!["g".into()];
        let samples = vec!["a".into(), "b".into()];
        let plain = root.path().join("plain.tsv");
        let expected = root.path().join("expected.tsv");
        write_matrices(
            &plain,
            &root.path().join("annotated.tsv"),
            &genes,
            &samples,
            &[0_u32, u32::MAX],
            &Annotation::new(),
        )?;
        rnaa_formats::matrix::write_matrix_tsv(
            &expected,
            &rnaa_formats::matrix::MatrixData {
                row_ids: genes,
                col_ids: samples,
                values: vec![vec![0.0, u32::MAX as f64]],
            },
        )?;
        assert_eq!(fs::read(plain)?, fs::read(expected)?);
        Ok(())
    }

    #[test]
    fn invalid_values_dimensions_and_ids_fail_before_output_creation() -> Result<()> {
        let root = tempfile::tempdir()?;
        let plain = root.path().join("plain.tsv");
        let annotated = root.path().join("annotated.tsv");
        for (genes, samples, values) in [
            (vec!["g".into()], vec!["s".into()], vec![f64::NAN]),
            (vec!["g".into()], vec!["s".into()], vec![f64::INFINITY]),
            (vec!["g".into()], vec!["s".into()], vec![]),
            (vec!["g".into()], vec!["s".into(), "s".into()], vec![1., 2.]),
            (vec![" ".into()], vec!["s".into()], vec![1.]),
        ] {
            assert!(
                write_matrices(
                    &plain,
                    &annotated,
                    &genes,
                    &samples,
                    &values,
                    &Annotation::new()
                )
                .is_err()
            );
            assert!(!plain.exists());
            assert!(!annotated.exists());
        }
        Ok(())
    }

    #[test]
    fn annotation_retains_selected_fields_optional_columns_and_last_duplicate() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("annotation.tsv");
        fs::write(
            &path,
            "extra\tgene_id\tgene_name\ngarbage\tg\told\ngarbage\tg\tnew\n",
        )?;
        assert_eq!(read_annotation(&path)?["g"], ("new".into(), "".into()));
        fs::write(&path, "other\nvalue\n")?;
        assert!(read_annotation(&path).is_err());
        Ok(())
    }
}
