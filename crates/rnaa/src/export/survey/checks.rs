//! Whether the tables of a survey belong together.
use super::*;

pub(super) fn check_sample_header(
    table: &mut SurveyTable<'_>,
    row_label: &str,
    name: &str,
    samples: &[String],
) -> Result<()> {
    let header = table.headers()?;
    if header.get(0) != Some(row_label)
        || !header.iter().skip(1).eq(samples.iter().map(String::as_str))
    {
        return Err(Condition::InputChanged.with_message(format_args!(
            "{name} sample IDs differ from frozen sample metadata"
        )));
    }
    Ok(())
}

pub(super) fn check_de_tables(
    root: &Path,
    entries: &[Entry],
    genes: &BTreeSet<Vec<u8>>,
    fence: &Fence<'_>,
) -> Result<()> {
    for entry in entries
        .iter()
        .filter(|entry| entry.source.kind == "DE_TABLE")
    {
        let mut result = reader(&root.join(&entry.output), fence)?;
        let gene_column = result
            .headers()?
            .iter()
            .position(|name| name == "gene_id")
            .context("DE result lacks gene_id")?;
        gene_subset(&mut result, gene_column, "DE result", genes, fence)?;
    }
    Ok(())
}

pub(super) fn check_network_tables(
    root: &Path,
    entries: &[Entry],
    correlation_genes: &BTreeSet<&[u8]>,
    fence: &Fence<'_>,
) -> Result<()> {
    for entry in entries {
        let output = &entry.output;
        match entry.source.kind.as_str() {
            "CORR_EDGES" => {
                let mut edges = reader(&root.join(output), fence)?;
                let columns = edges.headers()?;
                let first = columns
                    .iter()
                    .position(|name| matches!(name, "gene_a" | "gene_a_id"))
                    .context("correlation edges lack gene_a")?;
                let second = columns
                    .iter()
                    .position(|name| matches!(name, "gene_b" | "gene_b_id"))
                    .context("correlation edges lack gene_b")?;
                check_gene_references(
                    &mut edges,
                    [first, second],
                    correlation_genes,
                    "correlation edges reference genes absent from the selected matrix",
                    fence,
                )?;
            }
            "CORR_DENSE" => check_dense(
                &mut reader(&root.join(output), fence)?,
                correlation_genes,
                fence,
            )?,
            _ if module_gene_table(output) => {
                let mut table = reader(&root.join(output), fence)?;
                let gene = table
                    .headers()?
                    .iter()
                    .position(|name| name == "gene")
                    .context("module table lacks gene column")?;
                check_gene_references(
                    &mut table,
                    [gene],
                    correlation_genes,
                    "module table references genes absent from the selected matrix",
                    fence,
                )?;
            }
            _ => {}
        }
    }
    Ok(())
}

pub(super) fn check_dense(
    dense: &mut SurveyTable<'_>,
    correlation_genes: &BTreeSet<&[u8]>,
    fence: &Fence<'_>,
) -> Result<()> {
    let header = dense.byte_headers()?.clone();
    if header.get(0) != Some(b"gene_id".as_slice()) {
        bail!("dense correlation lacks a gene_id header");
    }
    let mut columns = header.iter().skip(1);
    let ids: BTreeSet<&[u8]> = columns.clone().collect();
    if ids.len() + 1 != header.len() || ids != *correlation_genes {
        return Err(Condition::InputChanged
            .with_message("dense correlation columns differ from selected genes"));
    }
    let mut row = csv::ByteRecord::new();
    while dense.read_byte_record(&mut row)? {
        fence.check()?;
        let expected = columns.next().ok_or_else(|| {
            Condition::InputChanged.with_message("dense correlation has too many rows")
        })?;
        if row.get(0) != Some(expected) {
            return Err(Condition::InputChanged
                .with_message("dense correlation row IDs differ from its columns"));
        }
    }
    if columns.next().is_some() {
        return Err(Condition::InputChanged.with_message("dense correlation has too few rows"));
    }
    Ok(())
}

pub(super) fn check_gene_references<const N: usize>(
    table: &mut SurveyTable<'_>,
    columns: [usize; N],
    genes: &BTreeSet<&[u8]>,
    missing: &str,
    fence: &Fence<'_>,
) -> Result<()> {
    let mut row = csv::ByteRecord::new();
    while table.read_byte_record(&mut row)? {
        fence.check()?;
        if !columns
            .iter()
            .all(|&index| row.get(index).is_some_and(|id| genes.contains(id)))
        {
            return Err(Condition::InputChanged.with_message(missing));
        }
    }
    Ok(())
}

pub(super) fn check_module_scores(
    root: &Path,
    entries: &[Entry],
    samples: &[String],
    fence: &Fence<'_>,
) -> Result<()> {
    for entry in entries
        .iter()
        .filter(|entry| entry.output == "corr/module_eigengenes.tsv")
    {
        let mut scores = reader(&root.join(&entry.output), fence)?;
        check_sample_header(&mut scores, "module_id", "module score", samples)?;
        let mut modules = BTreeSet::new();
        let mut row = csv::ByteRecord::new();
        while scores.read_byte_record(&mut row)? {
            fence.check()?;
            let id = row.get(0).context("module score row lacks module ID")?;
            if id.is_empty() || !modules.insert(id.to_vec()) {
                bail!("module score IDs must be nonempty and unique");
            }
        }
    }
    Ok(())
}
