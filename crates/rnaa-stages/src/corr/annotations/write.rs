//! One-record TSV formatting borrows annotation strings and publishes atomically.
use super::super::tsv_writer;
use super::{plan::Target, read::AnnotationMap};
use anyhow::{Context, Result};
use rnaa_formats::edge_h5::EdgeWriter;
use rnaa_storage::{
    Fence,
    util::{OutputBudget, publish_file},
};
use std::io::{Read, Write};

fn fields<'a>(map: &'a AnnotationMap, gene: &str) -> (&'a str, &'a str) {
    map.get(gene)
        .map(|(symbol, biotype)| (symbol.as_str(), biotype.as_str()))
        .unwrap_or(("", ""))
}
pub(super) fn annotate(
    target: &Target,
    map: &AnnotationMap,
    budget: &OutputBudget,
    fence: &Fence<'_>,
) -> Result<()> {
    publish_file(
        &target.output,
        |staged| {
            let mut reader = target.input.reader(fence)?;
            if let Some(plan) = target.edge_plan {
                let mut output = EdgeWriter::create(staged.path(), plan, fence)?;
                write_rows(&mut reader, &mut output, map, true, fence)?;
                output.finish()?;
            } else {
                let mut output = budget.writer_fenced(staged.as_file_mut(), fence);
                write_rows(&mut reader, &mut output, map, false, fence)?;
            }
            reader.into_inner().into_inner().finish()
        },
        fence,
    )
    .with_context(|| format!("failed to annotate {}", target.input.source.path))
}

fn write_rows(
    reader: &mut csv::Reader<impl Read>,
    output: &mut dyn Write,
    map: &AnnotationMap,
    edges: bool,
    fence: &Fence<'_>,
) -> Result<()> {
    let header = reader.headers()?;
    let gene = if edges {
        None
    } else {
        Some(
            header
                .iter()
                .position(|name| name == "gene")
                .context("correlation annotation table missing gene column")?,
        )
    };
    let mut writer = tsv_writer(output);
    let mut write = |row: &csv::StringRecord, header| -> Result<()> {
        if let Some(gene) = gene {
            let annotation = if header {
                ("gene_symbol", "gene_biotype")
            } else {
                fields(map, row.get(gene).unwrap_or_default())
            };
            for (index, field) in row.iter().enumerate() {
                if !header {
                    fence.check()?;
                }
                writer.write_field(field)?;
                if index == gene {
                    writer.write_field(annotation.0)?;
                    writer.write_field(annotation.1)?;
                }
            }
            writer.write_record(std::iter::empty::<&str>())?;
        } else {
            let prefix = if header {
                [
                    "gene_a_id",
                    "gene_a_symbol",
                    "gene_a_biotype",
                    "gene_b_id",
                    "gene_b_symbol",
                    "gene_b_biotype",
                ]
            } else {
                let a = row.get(0).unwrap_or_default();
                let b = row.get(1).unwrap_or_default();
                let (a_symbol, a_biotype) = fields(map, a);
                let (b_symbol, b_biotype) = fields(map, b);
                [a, a_symbol, a_biotype, b, b_symbol, b_biotype]
            };
            writer.write_record(prefix.into_iter().chain(row.iter().skip(2)))?;
        }
        Ok(())
    };
    write(header, true)?;
    let mut row = csv::StringRecord::new();
    while reader.read_record(&mut row)? {
        fence.check()?;
        write(&row, false)?;
    }
    writer.into_inner().map_err(|error| error.into_error())?;
    Ok(())
}
