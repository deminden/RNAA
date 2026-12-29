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
            estimability: None,
            stagewise: false,
            value: &|row, _| Some(values[row]),
        },
        fence,
    )
}

pub(super) fn write_results(
    path: &Path,
    rows: &[rsdeseq2::results::DeseqResultRow],
    annotation: &Annotation,
    estimability: Option<&str>,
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
            estimability,
            stagewise: false,
            value: &|row, column| result_value(&rows[row], column),
        },
        fence,
    )
}

/// Values of a transcript table, all in the same row order.
pub(super) struct Isoforms<'a> {
    pub results: &'a [rsdeseq2::results::DeseqResultRow],
    pub overdispersion: &'a [f64],
    pub usage: &'a rsdeseq2::transcript::UsageResults,
    /// Adjusted after a selection of genes, for the change and for the share.
    pub stagewise: Option<&'a [Vec<Option<f64>>; 2]>,
}

pub(super) fn write_isoforms(
    path: &Path,
    values: Isoforms<'_>,
    annotation: &Annotation,
    estimability: &str,
    fence: &Fence<'_>,
) -> Result<()> {
    let Isoforms {
        results,
        overdispersion,
        usage,
        stagewise,
    } = values;
    let ids: Vec<_> = results
        .iter()
        .map(|row| row.gene.as_deref().unwrap_or(""))
        .collect();
    let annotations: Vec<_> = ids
        .iter()
        .map(|id| {
            annotation
                .get(*id)
                .map_or(("", ""), |(gene, symbol)| (gene.as_str(), symbol.as_str()))
        })
        .collect();
    fence.poll()?;
    table_h5::write(
        File::create(path)?,
        TableValues {
            kind: TableKind::TranscriptResults,
            ids: &ids,
            annotations: Some(&annotations),
            estimability: Some(estimability),
            stagewise: stagewise.is_some(),
            value: &|index, column| {
                let row = &results[index];
                let transcript = &usage.transcripts[index];
                match column {
                    0..=5 => result_value(row, column),
                    6 => Some(overdispersion[index]),
                    7 => transcript.log2_fold_change,
                    8 => transcript.pvalue,
                    9 => transcript.padj,
                    10 => transcript.gene.and_then(|gene| usage.genes[gene].padj),
                    11 | 12 => stagewise.and_then(|values| values[column - 11][index]),
                    _ => unreachable!("fixed isoform table schema"),
                }
            },
        },
        fence,
    )
}

fn result_value(row: &rsdeseq2::results::DeseqResultRow, column: usize) -> Option<f64> {
    match column {
        0 => Some(row.base_mean),
        1 => row.log2_fold_change,
        2 => row.lfc_se,
        3 => row.stat,
        4 => row.pvalue,
        5 => row.padj,
        _ => unreachable!("fixed DE table schema"),
    }
}
