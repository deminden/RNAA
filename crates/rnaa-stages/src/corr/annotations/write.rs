//! One-record TSV formatting borrows annotation strings and publishes atomically.
use super::super::io_budget::OutputBudget;
use super::{
    plan::{TableKind, Target},
    read::AnnotationMap,
};
use anyhow::{Context, Result};
use std::fs::File;

fn fields<'a>(map: &'a AnnotationMap, gene: &str) -> (&'a str, &'a str) {
    map.get(gene)
        .map(|(symbol, biotype)| (symbol.as_str(), biotype.as_str()))
        .unwrap_or(("", ""))
}
pub(super) fn annotate(
    target: &Target,
    map: &AnnotationMap,
    budget: &OutputBudget,
    check: &(impl Fn() -> Result<()> + Sync),
) -> Result<()> {
    rnaa_core::util::publish_file(&target.output, |staged| {
        let mut reader = target.input.reader(check)?;
        let headers = reader.headers()?.clone();
        let gene = if target.kind == TableKind::Genes {
            Some(
                headers
                    .iter()
                    .position(|name| name == "gene")
                    .context("correlation annotation table missing gene column")?,
            )
        } else {
            None
        };
        let mut writer = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(budget.writer(File::create(staged)?, check));
        if target.kind == TableKind::Edges {
            // The coefficient and any statistics columns follow the genes.
            for field in [
                "gene_a_id",
                "gene_a_symbol",
                "gene_a_biotype",
                "gene_b_id",
                "gene_b_symbol",
                "gene_b_biotype",
            ]
            .into_iter()
            .chain(headers.iter().skip(2))
            {
                writer.write_field(field)?;
            }
            writer.write_record(std::iter::empty::<&str>())?;
        } else {
            for (index, field) in headers.iter().enumerate() {
                writer.write_field(field)?;
                if Some(index) == gene {
                    writer.write_field("gene_symbol")?;
                    writer.write_field("gene_biotype")?;
                }
            }
            writer.write_record(std::iter::empty::<&str>())?;
        }
        for (index, row) in reader.records().enumerate() {
            if index % 1024 == 0 {
                check()?;
            }
            let row = row?;
            if target.kind == TableKind::Edges {
                let a = row.get(0).unwrap_or_default();
                let b = row.get(1).unwrap_or_default();
                let (a_symbol, a_biotype) = fields(map, a);
                let (b_symbol, b_biotype) = fields(map, b);
                for field in [a, a_symbol, a_biotype, b, b_symbol, b_biotype]
                    .into_iter()
                    .chain(row.iter().skip(2))
                {
                    writer.write_field(field)?;
                }
                writer.write_record(std::iter::empty::<&str>())?;
            } else {
                let (symbol, biotype) = fields(map, row.get(gene.unwrap()).unwrap_or_default());
                for (index, field) in row.iter().enumerate() {
                    if index % 1024 == 0 {
                        check()?;
                    }
                    writer.write_field(field)?;
                    if Some(index) == gene {
                        writer.write_field(symbol)?;
                        writer.write_field(biotype)?;
                    }
                }
                writer.write_record(std::iter::empty::<&str>())?;
            }
        }
        writer.flush()?;
        reader.into_inner().into_inner().finish()?;
        check()
    })
    .with_context(|| format!("failed to annotate {}", target.input.source.path))
}
