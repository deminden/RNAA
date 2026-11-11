//! Bounded selection preserves stable ranking and verifies consumed row values.
mod plan;
mod read;
mod selector;
use super::io_budget::OutputBudget;
use super::limits::BoundedMatrixReader;
use anyhow::{Context, Result, bail};
pub use plan::{GeneSelectionPlan, preflight_gene_selection_checked};
use rnaa_core::util::publish_file_checked;
use selector::Selector;
use sha2::{Digest, Sha256};
use std::{
    cmp::Ordering,
    collections::{BTreeSet, BinaryHeap},
    fs::File,
    io::{Cursor, Read, Seek, SeekFrom},
    path::{Path, PathBuf},
};

/// Revision 1 preserves data-row BOM characters when selecting by seek position.
pub const GENE_SELECTION_ALGORITHM_VERSION: u32 = 1;

struct SelectedRow {
    position: csv::Position,
    digest: [u8; 32],
}
struct RankedRow {
    variance: f64,
    index: usize,
    row: SelectedRow,
}
impl PartialEq for RankedRow {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for RankedRow {}
impl PartialOrd for RankedRow {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for RankedRow {
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .variance
            .total_cmp(&self.variance)
            .then_with(|| self.index.cmp(&other.index))
    }
}

fn row_digest(record: &csv::StringRecord, check: &impl Fn() -> Result<()>) -> Result<[u8; 32]> {
    let mut hash = Sha256::new();
    let mut unchecked = 0;
    for field in record {
        hash.update((field.len() as u64).to_be_bytes());
        for bytes in field.as_bytes().chunks(64 * 1024) {
            unchecked += bytes.len();
            if unchecked >= 64 * 1024 {
                check()?;
                unchecked = 0;
            }
            hash.update(bytes);
        }
    }
    Ok(hash.finalize().into())
}

fn parse_values(record: &csv::StringRecord, samples: usize) -> Result<Vec<f64>> {
    let values = record
        .iter()
        .skip(1)
        .map(|field| {
            field
                .parse::<f64>()
                .with_context(|| format!("failed to parse float '{field}'"))
        })
        .collect::<Result<Vec<_>>>()?;
    if values.len() != samples || values.iter().any(|value| !value.is_finite()) {
        bail!("matrix values must be finite and match the sample dimensions");
    }
    Ok(values)
}

fn verify_current(plan: &GeneSelectionPlan, check: &impl Fn() -> Result<()>) -> Result<()> {
    for input in std::iter::once(&plan.matrix).chain(plan.genes.iter()) {
        if !input.matches_file_checked(check)? {
            bail!(
                "gene selection input changed before publication: {}",
                input.path
            );
        }
    }
    Ok(())
}

/// Use an unpublished output location, or rely on the atomic file replacement.
/// The caller owns shared memory/disk admission using the supplied plan.
pub fn select_genes_with_plan_checked(
    plan: &GeneSelectionPlan,
    spec: &str,
    output: &Path,
    check: &impl Fn() -> Result<()>,
) -> Result<PathBuf> {
    check()?;
    let destination = match std::fs::canonicalize(output) {
        Ok(path) => path,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => std::fs::canonicalize(
            output
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .unwrap_or(Path::new(".")),
        )?
        .join(
            output
                .file_name()
                .context("selection output has no file name")?,
        ),
        Err(error) => return Err(error.into()),
    };
    for input in std::iter::once(&plan.matrix).chain(plan.genes.iter()) {
        if std::fs::canonicalize(&input.path)? == destination {
            bail!("gene selection output cannot replace an input file");
        }
    }
    let selection = Selector::load(plan, spec, check)?;
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .buffer_capacity(64 * 1024)
        .from_reader(BoundedMatrixReader::for_selection(
            plan.matrix.reader_checked(check)?,
            plan.shape,
        ));
    let header = reader.headers()?.clone();
    let samples = header.iter().skip(1).collect::<Vec<_>>();
    if samples.is_empty()
        || samples.iter().any(|id| id.trim().is_empty())
        || samples.iter().collect::<BTreeSet<_>>().len() != samples.len()
    {
        bail!("matrix contains duplicate or empty sample IDs");
    }
    let mut seen = BTreeSet::new();
    let mut selected = Vec::new();
    let mut ranked = BinaryHeap::new();
    let mut record = csv::StringRecord::new();
    let mut rows = 0usize;
    while reader.read_record(&mut record)? {
        if rows.is_multiple_of(256) {
            check()?;
        }
        if record.is_empty() {
            continue;
        }
        let gene = record.get(0).unwrap_or_default();
        if gene.trim().is_empty() || !seen.insert(gene.to_owned()) {
            bail!("matrix contains duplicate or empty gene IDs");
        }
        let values = parse_values(&record, samples.len())?;
        let row = SelectedRow {
            position: record
                .position()
                .context("matrix record has no position")?
                .clone(),
            digest: row_digest(&record, check)?,
        };
        match &selection {
            Selector::TopVariance(limit) => {
                let mean = values.iter().copied().sum::<f64>() / values.len() as f64;
                let variance = values
                    .iter()
                    .map(|value| {
                        let d = *value - mean;
                        d * d
                    })
                    .sum::<f64>()
                    / values.len() as f64;
                let candidate = RankedRow {
                    variance,
                    index: rows,
                    row,
                };
                if ranked.len() < *limit {
                    ranked.push(candidate);
                } else if ranked.peek().is_some_and(|worst| candidate < *worst) {
                    ranked.pop();
                    ranked.push(candidate);
                }
            }
            Selector::MeanGreater(threshold) => {
                if values.iter().copied().sum::<f64>() / values.len() as f64 > *threshold {
                    selected.push(row);
                }
            }
            Selector::Genes(genes) if genes.contains(gene) => selected.push(row),
            Selector::Pattern(pattern) if pattern.is_match(gene) => selected.push(row),
            _ => {}
        }
        rows += 1;
    }
    reader.into_inner().into_inner().finish()?;
    if rows == 0 {
        bail!("matrix must have nonempty rows/columns and one value row per gene ID");
    }
    if rows < 2 {
        verify_current(plan, check)?;
        return Ok(PathBuf::from(&plan.matrix.path));
    }
    if matches!(selection, Selector::TopVariance(_)) {
        selected = ranked
            .into_sorted_vec()
            .into_iter()
            .map(|row| row.row)
            .collect();
    }
    if selected.len() < 2 {
        bail!(
            "geneset '{spec}' selected fewer than 2 genes ({})",
            selected.len()
        );
    }
    if selected.len() == rows {
        verify_current(plan, check)?;
        return Ok(PathBuf::from(&plan.matrix.path));
    }
    // Gene IDs and a decoded gene list are no longer needed while writing.
    drop(seen);
    drop(selection);
    publish_file_checked(
        output,
        |staged| {
            check()?;
            let budget = OutputBudget::new(plan.output_bytes, "gene selection");
            let mut writer = csv::WriterBuilder::new()
                .delimiter(b'\t')
                .from_writer(budget.writer(File::create(staged)?, check));
            writer.write_record(std::iter::once("gene_id").chain(samples.iter().copied()))?;
            let mut input = File::open(&plan.matrix.path)?;
            for (index, row) in selected.into_iter().enumerate() {
                if index.is_multiple_of(256) {
                    check()?;
                }
                input.seek(SeekFrom::Start(row.position.byte()))?;
                let record_input = read::SelectedRecord::new(&mut input, plan.shape, check);
                // Prime the CSV reader before the data row, preserving a gene's BOM.
                let mut row_reader = csv::ReaderBuilder::new()
                    .delimiter(b'\t')
                    .has_headers(false)
                    .from_reader(Cursor::new(b"\n").chain(record_input));
                if !row_reader.read_record(&mut record)?
                    || row_digest(&record, check)? != row.digest
                {
                    bail!("selected row changed after its verified matrix scan");
                }
                let values = parse_values(&record, samples.len())?;
                let mut output = Vec::with_capacity(values.len() + 1);
                output.push(record.get(0).unwrap_or_default().to_owned());
                output.extend(values.iter().map(|value| value.to_string()));
                writer.write_record(&output)?;
            }
            writer.flush()?;
            verify_current(plan, check)
        },
        check,
    )?;
    Ok(output.to_path_buf())
}

#[cfg(test)]
mod tests;
