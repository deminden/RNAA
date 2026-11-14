//! Bounded selection preserves stable ranking and verifies consumed row values.
mod biotype;
mod collect;
mod native;
mod plan;
mod read;
mod selector;
use super::io_budget::OutputBudget;
use super::limits::BoundedMatrixReader;
use anyhow::{Context, Result, bail};
pub use plan::{
    GeneSelectionPlan, preflight_gene_selection_annotated_checked,
    preflight_gene_selection_checked, preflight_gene_selection_read_source_checked,
    preflight_gene_selection_source_checked,
};
use rnaa_core::util::publish_file_checked;
use selector::Selector;
use sha2::{Digest, Sha256};
use std::{
    cmp::Ordering,
    collections::BTreeSet,
    fs::File,
    path::{Path, PathBuf},
};

/// Revision 1 preserves data-row BOM characters when selecting by seek position.
pub const GENE_SELECTION_ALGORITHM_VERSION: u32 = 1;

enum Position {
    Text(csv::Position),
    Native(u64),
}
struct SelectedRow {
    position: Position,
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
    for input in std::iter::once(&plan.matrix)
        .chain(plan.genes.iter())
        .chain(plan.annotations.iter().map(|table| &table.source))
    {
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
    select_genes_read_source_with_plan_checked(
        plan,
        crate::matrix_source::MatrixSource::Original(&plan.matrix),
        spec,
        output,
        check,
    )
}

pub fn select_genes_read_source_with_plan_checked(
    plan: &GeneSelectionPlan,
    source: crate::matrix_source::MatrixSource<'_>,
    spec: &str,
    output: &Path,
    check: &impl Fn() -> Result<()>,
) -> Result<PathBuf> {
    check()?;
    plan.verify_read_source(source)?;
    source.validate_work(plan.execution_request(source, output)?)?;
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
    for input in std::iter::once(&plan.matrix)
        .chain(plan.genes.iter())
        .chain(plan.annotations.iter().map(|table| &table.source))
    {
        if std::fs::canonicalize(&input.path)? == destination {
            bail!("gene selection output cannot replace an input file");
        }
    }
    if let Some(representation) = source.representation()
        && std::fs::canonicalize(&representation.physical().path)? == destination
    {
        bail!("gene selection output cannot replace a converted input file");
    }
    if source.is_hdf5() {
        return native::select(plan, source, spec, output, check);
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
    let mut selected = collect::Collector::new(selection);
    let mut record = csv::StringRecord::new();
    while reader.read_record(&mut record)? {
        if selected.count().is_multiple_of(256) {
            check()?;
        }
        if record.is_empty() {
            continue;
        }
        let gene = record.get(0).unwrap_or_default();
        let values = parse_values(&record, samples.len())?;
        let row = SelectedRow {
            position: Position::Text(
                record
                    .position()
                    .context("matrix record has no position")?
                    .clone(),
            ),
            digest: row_digest(&record, check)?,
        };
        selected.offer(gene, &values, row)?;
    }
    reader.into_inner().into_inner().finish()?;
    let Some(selected) = selected.finish(spec)? else {
        verify_current(plan, check)?;
        return Ok(PathBuf::from(&plan.matrix.path));
    };

    publish_file_checked(
        output,
        |staged| {
            check()?;
            if crate::matrix_io::is_hdf5(output) {
                let columns = samples.iter().map(|s| (*s).to_owned()).collect::<Vec<_>>();
                let output_plan = plan.matrix_plan(selected.len())?;
                let mut writer = rnaa_formats::matrix_h5::MatrixWriter::create(
                    staged,
                    output_plan,
                    plan.output_bytes,
                    check,
                )?;
                let mut genes = Vec::with_capacity(selected.len());
                read::visit(plan, &selected, samples.len(), check, |gene, values| {
                    writer.push_f64(values, check)?;
                    genes.push(gene.to_owned());
                    Ok(())
                })?;
                writer.finish(&genes, &columns, None, check)?;
            } else {
                let budget = OutputBudget::new(plan.output_bytes, "gene selection");
                let mut writer = csv::WriterBuilder::new()
                    .delimiter(b'\t')
                    .from_writer(budget.writer(File::create(staged)?, check));
                writer.write_record(std::iter::once("gene_id").chain(samples.iter().copied()))?;
                read::visit(plan, &selected, samples.len(), check, |gene, values| {
                    let mut fields = Vec::with_capacity(values.len() + 1);
                    fields.push(gene.to_owned());
                    fields.extend(values.iter().map(ToString::to_string));
                    writer.write_record(fields)?;
                    Ok(())
                })?;
                writer.flush()?;
            }
            verify_current(plan, check)
        },
        check,
    )?;
    Ok(output.to_path_buf())
}

#[cfg(test)]
mod tests;

#[cfg(test)]
mod native_tests;

#[cfg(test)]
mod biotype_tests;
