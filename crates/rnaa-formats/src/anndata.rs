//! AnnData (`.h5ad`) projection of a native counts or expression matrix.
//!
//! Samples become observations and genes become variables, as AnnData
//! expects: `X` is samples x genes (counts as uint32, expression as float64),
//! `obs/_index` holds sample names, `var/_index` gene identifiers and, when the
//! matrix is annotated, `var/symbol` and `var/biotype`. The encoding follows
//! the AnnData on-disk specification (anndata 0.8 and later): dataframe,
//! string-array, array and dict elements with their encoding attributes.
//!
//! The transposed array and compressed chunks are staged in memory. The file
//! encoder sends its output directly to the caller's sink.
use crate::{
    hdf_output,
    hdf_source::{float, integer},
    matrix_h5::{CELL_WINDOW, MatrixKind, MatrixReader},
};
use anyhow::{Context, Result, bail};
use hdf5_pure::{AttrValue, DeflateLevel, FileBuilder};
use rnaa_runtime::Fence;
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
    output: impl Write,
    fence: &Fence<'_>,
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
    let sample_ids = reader.columns(fence)?;
    let mut gene_ids = Vec::with_capacity(genes);
    let mut symbols = Vec::new();
    let mut biotypes = Vec::new();
    let counts = shape.kind == MatrixKind::Counts;
    let width = shape.kind.element_bytes() as usize;
    let encoded_bytes = cells
        .checked_mul(width)
        .context("AnnData array exceeds memory addressing")?;
    let mut values = vec![0_u8; encoded_bytes];
    for gene in 0..shape.rows {
        fence.check()?;
        gene_ids.push(reader.row_id(gene, fence)?);
        if shape.annotated {
            let (symbol, biotype) = reader.annotation(gene, fence)?;
            symbols.push(symbol);
            biotypes.push(biotype);
        }
        let row = reader.row_values(gene, fence)?;
        let g = gene as usize;
        for (sample, value) in row.into_iter().enumerate() {
            // Transpose: AnnData rows are observations (samples).
            let start = (sample * genes + g) * width;
            let cell = &mut values[start..start + width];
            if counts {
                cell.copy_from_slice(&(value as u32).to_le_bytes());
            } else {
                cell.copy_from_slice(&value.to_le_bytes());
            }
        }
    }
    fence.poll()?;
    reader.verify_input()?;
    let mut builder = FileBuilder::new();
    for (name, value) in encoding("anndata", "0.1.0") {
        builder.set_attr(name, value);
    }
    let x = builder.create_dataset("X");
    let genes_per_chunk = shape.rows.min(CELL_WINDOW);
    let samples_per_chunk = shape.columns.min(CELL_WINDOW / genes_per_chunk);
    x.with_raw_data(
        if counts { integer(4) } else { float() },
        values,
        cells as u64,
    )
    .with_shape(&[shape.columns, shape.rows])
    .with_chunks(&[samples_per_chunk, genes_per_chunk])
    .with_deflate(DeflateLevel::One);
    for (name, value) in encoding("array", "0.2.0") {
        x.set_attr(name, value);
    }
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
    hdf_output::finish(builder, output, None, fence).context("AnnData encoding failed")?;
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
        let plan = MatrixPlan::from_labels(kind, &rows, &columns, annotations)?;
        let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &Fence::never())?;
        if kind == MatrixKind::Counts {
            writer.push_u32(&[0, 1, 2, 10, 11, 12], &Fence::never())?;
        } else {
            writer.push_f64(&[0.5, 1.5, 2.5, 10.5, 11.5, 12.5], &Fence::never())?;
        }
        writer.finish(&rows, &columns, annotations, &Fence::never())?;
        let reader = MatrixReader::open(std::fs::File::open(&path)?, None, &Fence::never())?;
        Ok((root, reader))
    }

    #[test]
    fn writes_transposed_values_labels_and_encodings() -> Result<()> {
        for (kind, annotated) in [(MatrixKind::Counts, true), (MatrixKind::Expression, false)] {
            let (_root, reader) = matrix(kind, annotated)?;
            let mut bytes = Vec::new();
            assert_eq!(write_h5ad(&reader, &mut bytes, &Fence::never())?, (2, 3));
            let file = hdf5_pure::File::from_bytes(bytes)?;
            let x = file.dataset("X")?;
            assert_eq!(x.shape()?, [3, 2]);
            assert_eq!(x.chunk_shape()?, Some(vec![3, 2]));
            assert_eq!(x.filters()?, [hdf5_pure::FilterId::Deflate]);
            let expected = [0.0, 10.0, 1.0, 11.0, 2.0, 12.0];
            if kind == MatrixKind::Counts {
                let read = x.read::<u32>()?;
                assert_eq!(read, expected.map(|v| v as u32));
            } else {
                assert_eq!(x.read::<f64>()?, expected.map(|v| v + 0.5));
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

    #[test]
    fn compressed_count_chunks_preserve_partial_gene_windows_and_uint32_values() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("wide.h5");
        let genes = CELL_WINDOW + 1;
        let rows = (0..genes)
            .map(|gene| format!("g{gene}"))
            .collect::<Vec<_>>();
        let columns = ["s0".to_owned(), "s1".to_owned()];
        let plan = MatrixPlan::from_labels(MatrixKind::Counts, &rows, &columns, None)?;
        let fence = Fence::never();
        let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &fence)?;
        for gene in 0..genes {
            let counts = match gene {
                0 => [u32::MAX, 0],
                CELL_WINDOW => [0, u32::MAX - 1],
                _ => [1, 11],
            };
            writer.push_u32(&counts, &fence)?;
        }
        writer.finish(&rows, &columns, None, &fence)?;
        let reader = MatrixReader::open(std::fs::File::open(&path)?, None, &fence)?;
        let mut bytes = Vec::new();
        write_h5ad(&reader, &mut bytes, &fence)?;
        let x = hdf5_pure::File::from_bytes(bytes)?.dataset("X")?;
        let chunks = x.chunks()?;
        assert_eq!(chunks.len(), 4);
        assert!(chunks.iter().map(|chunk| chunk.storage_size()).sum::<u64>() < genes * 8);
        let counts = x.read::<u32>()?;
        let (first_sample, second_sample) = counts.split_at(genes as usize);
        assert_eq!(first_sample.first(), Some(&u32::MAX));
        assert_eq!(first_sample.last(), Some(&0));
        assert_eq!(second_sample.first(), Some(&0));
        assert_eq!(second_sample.last(), Some(&(u32::MAX - 1)));
        assert!(
            first_sample[1..genes as usize - 1]
                .iter()
                .all(|count| *count == 1)
        );
        assert!(
            second_sample[1..genes as usize - 1]
                .iter()
                .all(|count| *count == 11)
        );
        Ok(())
    }
}
