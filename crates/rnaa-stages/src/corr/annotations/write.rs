//! One-record TSV formatting borrows annotation strings and publishes atomically.
use super::super::io_budget::{OutputBudget, finish_tsv, open_tsv};
use super::{
    plan::{TableKind, Target},
    read::AnnotationMap,
};
use anyhow::{Context, Result};
use rnaa_storage::{Fence, util::publish_file};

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
            let mut row = reader.headers()?.clone();
            let gene = match target.kind {
                TableKind::Edges => None,
                TableKind::Genes => Some(
                    row.iter()
                        .position(|name| name == "gene")
                        .context("correlation annotation table missing gene column")?,
                ),
            };
            let mut writer = open_tsv(staged, target.edge_plan, budget, fence)?;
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
            write(&row, true)?;
            while reader.read_record(&mut row)? {
                fence.check()?;
                write(&row, false)?;
            }
            finish_tsv(writer)?;
            reader.into_inner().into_inner().finish()?;
            Ok(())
        },
        fence,
    )
    .with_context(|| format!("failed to annotate {}", target.input.source.path))
}
