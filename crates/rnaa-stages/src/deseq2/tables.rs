//! Canonical numerical DE tables; human-readable projections belong to export.
use super::output::Annotation;
use anyhow::{Result, bail};
use rnaa_formats::table_h5::{self, TableKind, TableValues};
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

pub(super) fn write_size_factors(
    path: &Path,
    samples: &[String],
    values: &[f64],
    check: &impl Fn() -> Result<()>,
) -> Result<()> {
    if samples.len() != values.len() {
        bail!("size-factor count differs from sample count");
    }
    let ids = samples.iter().map(String::as_str).collect::<Vec<_>>();
    let mut output = BufWriter::new(File::create(path)?);
    table_h5::write(
        &mut output,
        TableValues {
            kind: TableKind::SizeFactors,
            ids: &ids,
            annotations: None,
            value: &|row, _| Some(values[row]),
        },
        check,
    )?;
    output.flush()?;
    Ok(())
}

pub(super) fn write_results(
    path: &Path,
    rows: &[rsdeseq2::prelude::DeseqResultRow],
    annotation: &Annotation,
    check: &impl Fn() -> Result<()>,
) -> Result<()> {
    let ids = rows
        .iter()
        .map(|row| row.gene.as_deref().unwrap_or(""))
        .collect::<Vec<_>>();
    let annotations = ids
        .iter()
        .map(|id| {
            annotation
                .get(*id)
                .map(|a| (a.0.as_str(), a.1.as_str()))
                .unwrap_or(("", ""))
        })
        .collect::<Vec<_>>();
    let mut output = BufWriter::new(File::create(path)?);
    table_h5::write(
        &mut output,
        TableValues {
            kind: TableKind::DeResults,
            ids: &ids,
            annotations: Some(&annotations),
            value: &|row, column| {
                let row = &rows[row];
                match column {
                    0 => Some(row.base_mean),
                    1 => row.log2_fold_change,
                    2 => row.lfc_se,
                    3 => row.stat,
                    4 => row.pvalue,
                    5 => row.padj,
                    _ => unreachable!("fixed DE table schema"),
                }
            },
        },
        check,
    )?;
    output.flush()?;
    Ok(())
}
