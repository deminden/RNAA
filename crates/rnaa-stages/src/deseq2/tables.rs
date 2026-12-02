//! Canonical numerical DE tables; human-readable projections belong to export.
use super::output::Annotation;
use anyhow::{Result, bail};
use rnaa_formats::table_h5::{self, TableKind, TableValues};
use rnaa_storage::Fence;
use std::{fs::File, path::Path};

pub(super) fn write_size_factors(
    path: &Path,
    samples: &[String],
    values: &[f64],
    fence: &Fence<'_>,
) -> Result<()> {
    if samples.len() != values.len() {
        bail!("size-factor count differs from sample count");
    }
    let mut ids = Vec::with_capacity(samples.len());
    for sample in samples {
        fence.check()?;
        ids.push(sample.as_str());
    }
    fence.poll()?;
    table_h5::write(
        File::create(path)?,
        TableValues {
            kind: TableKind::SizeFactors,
            ids: &ids,
            annotations: None,
            value: &|row, _| Some(values[row]),
        },
        fence,
    )
}

pub(super) fn write_results(
    path: &Path,
    rows: &[rsdeseq2::results::DeseqResultRow],
    annotation: &Annotation,
    fence: &Fence<'_>,
) -> Result<()> {
    let mut ids = Vec::with_capacity(rows.len());
    let mut annotations = Vec::with_capacity(rows.len());
    for row in rows {
        fence.check()?;
        let id = row.gene.as_deref().unwrap_or("");
        ids.push(id);
        annotations.push(
            annotation
                .get(id)
                .map(|a| (a.0.as_str(), a.1.as_str()))
                .unwrap_or(("", "")),
        );
    }
    fence.poll()?;
    table_h5::write(
        File::create(path)?,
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
        fence,
    )
}
