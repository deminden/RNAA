//! Bounded selection preserves stable ranking and verifies consumed row values.
mod biotype;
mod plan;
mod read;
mod selector;
use super::matrix_input::{RowLocation, Rows, native_shape};
use anyhow::{Context, Result};
pub use plan::{GeneSelectionPlan, preflight_gene_selection};
use rnaa_analysis::selection::Collector;
use rnaa_formats::matrix_h5::MatrixReader;
use rnaa_storage::Fence;
use rnaa_storage::error::Condition;
use rnaa_storage::util::publish_file;
use std::path::{Path, PathBuf};

/// Revision 1 preserves data-row BOM characters when selecting by seek position.
pub const GENE_SELECTION_ALGORITHM_VERSION: u32 = 1;

struct SelectedRow {
    position: u64,
    digest: [u8; 32],
}
fn verify_current(
    plan: &GeneSelectionPlan,
    native: Option<&MatrixReader>,
    fence: &Fence<'_>,
) -> Result<()> {
    if let Some(reader) = native {
        reader.verify_input()?;
    }
    for input in plan.inputs() {
        input.require_current(
            fence,
            format_args!(
                "gene selection input changed before publication: {}",
                input.path
            ),
        )?;
    }
    Ok(())
}

/// Write selected rows to native HDF5, or return the original path for passthrough.
pub fn select_genes(plan: &GeneSelectionPlan, output: &Path, fence: &Fence<'_>) -> Result<PathBuf> {
    fence.poll()?;
    super::matrix_input::check_destination(output, plan.inputs(), "gene selection")?;
    if !crate::matrix_io::is_hdf5(output) {
        return Err(Condition::InvalidInput.with_message(
            "gene selection requires an .h5 destination; use export for text tables",
        ));
    }
    let rows = Rows::open(&plan.matrix, plan.shape, false, fence)?;
    let (selected, samples, native) = rank_rows(rows, plan, fence)?;
    let Some(selected) = selected else {
        verify_current(plan, native.as_ref(), fence)?;
        return Ok(PathBuf::from(&plan.matrix.path));
    };

    publish_file(
        output,
        |staged| {
            fence.poll()?;
            let output_plan = plan.matrix_plan(selected.len())?;
            let mut writer = rnaa_formats::matrix_h5::MatrixWriter::create(
                staged,
                output_plan,
                plan.output_bytes,
                fence,
            )?;
            let mut genes = Vec::with_capacity(selected.len());
            let write_row = |gene: &str, values: &[f64]| {
                writer.push_f64(values, fence)?;
                genes.push(gene.to_owned());
                Ok(())
            };
            if let Some(reader) = &native {
                read::visit_native(reader, &selected, fence, write_row)?;
            } else {
                read::visit_text(plan, &selected, samples.len(), fence, write_row)?;
            }
            writer.finish(&genes, &samples, None, fence)?;
            verify_current(plan, native.as_ref(), fence)
        },
        fence,
    )?;
    Ok(output.to_path_buf())
}

type RankedRows = (Option<Vec<SelectedRow>>, Vec<String>, Option<MatrixReader>);

fn rank_rows(
    mut rows: Rows<'_>,
    plan: &GeneSelectionPlan,
    fence: &Fence<'_>,
) -> Result<RankedRows> {
    if let Some(reader) = rows.native() {
        if native_shape(reader.shape())? != plan.shape {
            return Err(Condition::InputChanged
                .with_message("matrix shape changed after gene-selection admission"));
        }
        if let Some(bound) = plan.biotype_max_bytes
            && reader.biotype_max_bytes().is_none_or(|bytes| bytes > bound)
        {
            return Err(Condition::ResourceRefused
                .with_message("embedded biotypes exceed their admitted bounds"));
        }
    }
    let mut collector = Collector::new(selector::load(plan, fence)?);
    let mut values = Vec::with_capacity(rows.samples().len());
    while let Some((gene, location)) = rows.next_row(&mut values)? {
        let (position, digest, biotype) = match location {
            RowLocation::Text(record) => (
                record
                    .position()
                    .context("matrix record has no position")?
                    .byte(),
                read::text_digest(record, fence)?,
                None,
            ),
            RowLocation::Native(index, reader) => (
                index,
                read::native_digest(&gene, &values, fence)?,
                plan.biotype_max_bytes
                    .map(|_| reader.biotype(index, fence))
                    .transpose()?,
            ),
        };
        collector.offer_with_biotype(
            &gene,
            &values,
            SelectedRow { position, digest },
            biotype.as_deref(),
        )?;
        values.clear();
    }
    let (samples, native) = rows.into_parts()?;
    Ok((collector.finish(plan.spec.as_str())?, samples, native))
}

#[cfg(test)]
mod tests;

#[cfg(test)]
mod native_tests;

#[cfg(test)]
mod biotype_tests;
