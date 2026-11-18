//! AnnData (`.h5ad`) projection of a native counts or expression matrix.
//!
//! Samples become observations and genes become variables, as AnnData
//! expects: `X` is samples x genes (counts as uint32, expression as float64),
//! `obs/_index` holds sample names, `var/_index` gene identifiers and, when the
//! matrix is annotated, `var/symbol` and `var/biotype`. The encoding follows
//! the AnnData on-disk specification (anndata 0.8 and later): dataframe,
//! string-array, array and dict elements with their encoding attributes.
//!
//! The file is assembled in memory before it is written, so the caller must
//! admit about three times `genes x samples x 8` bytes plus the labels.
use crate::matrix_h5::{MatrixKind, MatrixReader};
use anyhow::{Context, Result, bail};
use hdf5_pure::{AttrValue, FileBuilder};
use std::io::Write;

fn text(value: &str) -> AttrValue {
    AttrValue::VarLenString(value.into())
}

fn encoding(kind: &str, version: &str) -> [(&'static str, AttrValue); 2] {
    [
        ("encoding-type", text(kind)),
        ("encoding-version", text(version)),
    ]
}

/// Write `reader` as an AnnData file to `output`; returns (genes, samples).
pub fn write_h5ad(
    reader: &MatrixReader,
    mut output: impl Write,
    check: &impl Fn() -> Result<()>,
) -> Result<(u64, u64)> {
    let shape = reader.shape();
    if shape.kind == MatrixKind::DenseCorrelation {
        bail!(
            "a gene-by-gene correlation matrix has no AnnData projection; export it as tsv or csv"
        );
    }
    let genes = usize::try_from(shape.rows).context("matrix rows exceed memory addressing")?;
    let samples =
        usize::try_from(shape.columns).context("matrix columns exceed memory addressing")?;
    let cells = genes
        .checked_mul(samples)
        .context("matrix cells exceed memory addressing")?;
    let sample_ids = reader.columns(check)?;
    let mut gene_ids = Vec::with_capacity(genes);
    let mut symbols = Vec::new();
    let mut biotypes = Vec::new();
    let mut counts = Vec::new();
    let mut values = Vec::new();
    if shape.kind == MatrixKind::Counts {
        counts = vec![0_u32; cells];
    } else {
        values = vec![0_f64; cells];
    }
    for gene in 0..shape.rows {
        if gene % 1024 == 0 {
            check()?;
        }
        gene_ids.push(reader.row_id(gene, check)?);
        if shape.annotated {
            let (symbol, biotype) = reader.annotation(gene, check)?;
            symbols.push(symbol);
            biotypes.push(biotype);
        }
        let row = reader.row_values(gene, check)?;
        let g = gene as usize;
        for (sample, value) in row.into_iter().enumerate() {
            // Transpose: AnnData rows are observations (samples).
            if shape.kind == MatrixKind::Counts {
                counts[sample * genes + g] = value as u32;
            } else {
                values[sample * genes + g] = value;
            }
        }
    }
    check()?;
    let mut builder = FileBuilder::new();
    for (name, value) in encoding("anndata", "0.1.0") {
        builder.set_attr(name, value);
    }
    let x = builder.create_dataset("X");
    if shape.kind == MatrixKind::Counts {
        x.with_u32_data(&counts);
    } else {
        x.with_f64_data(&values);
    }
    x.with_shape(&[samples as u64, genes as u64]);
    for (name, value) in encoding("array", "0.2.0") {
        x.set_attr(name, value);
    }
    drop((counts, values));
    fn as_str(labels: &[String]) -> Vec<&str> {
        labels.iter().map(String::as_str).collect()
    }
    let mut frame = |name: &str, index: &[String], columns: &[(&str, &[String])]| {
        let mut group = builder.create_group(name);
        for (key, value) in encoding("dataframe", "0.2.0") {
            group.set_attr(key, value);
        }
        group.set_attr("_index", text("_index"));
        group.set_attr(
            "column-order",
            AttrValue::VarLenStringArray(columns.iter().map(|(c, _)| (*c).to_owned()).collect()),
        );
        for (column, labels) in [("_index", index)]
            .into_iter()
            .chain(columns.iter().copied())
        {
            let dataset = group.create_dataset(column);
            dataset.with_vlen_strings(&as_str(labels));
            for (key, value) in encoding("string-array", "0.2.0") {
                dataset.set_attr(key, value);
            }
        }
        builder.add_group(group.finish());
    };
    frame("obs", &sample_ids, &[]);
    if shape.annotated {
        frame(
            "var",
            &gene_ids,
            &[("symbol", &symbols[..]), ("biotype", &biotypes[..])],
        );
    } else {
        frame("var", &gene_ids, &[]);
    }
    for name in ["uns", "obsm", "varm", "layers", "obsp", "varp"] {
        let mut group = builder.create_group(name);
        for (key, value) in encoding("dict", "0.1.0") {
            group.set_attr(key, value);
        }
        builder.add_group(group.finish());
    }
    check()?;
    let bytes = builder
        .finish()
        .map_err(|error| anyhow::anyhow!("AnnData encoding failed: {error}"))?;
    check()?;
    output.write_all(&bytes)?;
    output.flush()?;
    Ok((shape.rows, shape.columns))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::matrix_h5::{MatrixPlan, MatrixWriter};

    fn matrix(kind: MatrixKind, annotated: bool) -> Result<(tempfile::TempDir, MatrixReader)> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("m.h5");
        let rows = vec!["g0".to_owned(), "g1".to_owned()];
        let columns = vec!["s0".to_owned(), "s1".to_owned(), "s2".to_owned()];
        let annotations = [("A", "protein_coding"), ("", "")];
        let annotations = annotated.then_some(&annotations[..]);
        let labels = MatrixPlan::labels_size(&rows, &columns, annotations)?;
        let plan = MatrixPlan::new(2, 3, kind, annotated, labels)?;
        let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &|| Ok(()))?;
        if kind == MatrixKind::Counts {
            writer.push_u32(&[0, 1, 2, 10, 11, 12], &|| Ok(()))?;
        } else {
            writer.push_f64(&[0.5, 1.5, 2.5, 10.5, 11.5, 12.5], &|| Ok(()))?;
        }
        writer.finish(&rows, &columns, annotations, &|| Ok(()))?;
        let reader = MatrixReader::from_frozen_file(std::fs::File::open(&path)?, &|| Ok(()))?;
        Ok((root, reader))
    }

    #[test]
    fn writes_transposed_values_labels_and_encodings() -> Result<()> {
        for (kind, annotated) in [(MatrixKind::Counts, true), (MatrixKind::Expression, false)] {
            let (_root, reader) = matrix(kind, annotated)?;
            let mut bytes = Vec::new();
            assert_eq!(write_h5ad(&reader, &mut bytes, &|| Ok(()))?, (2, 3));
            let file = hdf5_pure::File::from_bytes(bytes)?;
            let x = file.dataset("X")?;
            assert_eq!(x.shape()?, [3, 2]);
            let expected = [0.0, 10.0, 1.0, 11.0, 2.0, 12.0];
            if kind == MatrixKind::Counts {
                let read = x.read_u32()?;
                assert_eq!(read, expected.map(|v| v as u32));
            } else {
                assert_eq!(x.read_f64()?, expected.map(|v| v + 0.5));
            }
            assert_eq!(
                file.dataset("obs/_index")?.read_string()?,
                ["s0", "s1", "s2"]
            );
            assert_eq!(file.dataset("var/_index")?.read_string()?, ["g0", "g1"]);
            assert_eq!(
                file.group("var")?.datasets()?.len(),
                if annotated { 3 } else { 1 }
            );
            if annotated {
                assert_eq!(file.dataset("var/symbol")?.read_string()?, ["A", ""]);
            }
        }
        Ok(())
    }
}
