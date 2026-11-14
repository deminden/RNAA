//! HDF5 selection reuses the same ranking policy without decimal intermediates.
use super::{
    Position, SelectedRow, collect::Collector, plan::GeneSelectionPlan, selector::Selector,
    verify_current,
};
use crate::matrix_source::{MatrixSource, ScientificMatrixReader};
use anyhow::{Result, bail};
use rnaa_core::util::publish_file_checked;
use rnaa_formats::matrix_h5::MatrixWriter;
use sha2::{Digest, Sha256};
use std::{
    collections::BTreeSet,
    path::{Path, PathBuf},
};

fn digest(gene: &str, values: &[f64], check: &impl Fn() -> Result<()>) -> Result<[u8; 32]> {
    let mut hash = Sha256::new();
    hash.update(b"rnaa-matrix-row-v1");
    hash.update((gene.len() as u64).to_be_bytes());
    for bytes in gene.as_bytes().chunks(64 * 1024) {
        if gene.len() >= 64 * 1024 {
            check()?;
        }
        hash.update(bytes);
    }
    hash.update((values.len() as u64).to_be_bytes());
    for frame in values.chunks(8192) {
        if frame.len() == 8192 {
            check()?;
        }
        for value in frame {
            hash.update(value.to_bits().to_le_bytes());
        }
    }
    Ok(hash.finalize().into())
}
pub(super) fn select(
    plan: &GeneSelectionPlan,
    input: MatrixSource<'_>,
    spec: &str,
    output: &Path,
    check: &impl Fn() -> Result<()>,
) -> Result<PathBuf> {
    if !crate::matrix_io::is_hdf5(output) {
        bail!("native HDF5 selection requires an .h5 destination; use export for text tables");
    }
    let source = ScientificMatrixReader::open(input, check)?;
    if super::super::matrix_input::native_shape(source.shape())? != plan.shape {
        bail!("matrix shape changed after gene-selection admission");
    }
    let embedded_biotype = plan.kind == super::plan::Kind::Biotype && plan.annotations.is_none();
    if embedded_biotype
        && source
            .biotype_max_bytes()
            .is_none_or(|bytes| bytes > plan.biotype_max_bytes)
    {
        bail!("embedded biotypes exceed their admitted bounds");
    }
    let columns = source.columns(check)?;
    if columns.iter().any(|id| id.trim().is_empty())
        || columns.iter().collect::<BTreeSet<_>>().len() != columns.len()
    {
        bail!("matrix contains duplicate or empty sample IDs");
    }
    let mut selected = Collector::new(Selector::load(plan, spec, check)?);
    for row in 0..source.shape().rows {
        if row.is_multiple_of(256) {
            check()?;
        }
        let gene = source.row_id(row, check)?;
        let values = source.row_values(row, check)?;
        let biotype = if embedded_biotype {
            Some(source.biotype(row, check)?)
        } else {
            None
        };
        selected.offer_with_biotype(
            &gene,
            &values,
            SelectedRow {
                position: Position::Native(row),
                digest: digest(&gene, &values, check)?,
            },
            biotype.as_deref(),
        )?;
    }
    let Some(selected) = selected.finish(spec)? else {
        source.finish(check)?;
        verify_current(plan, check)?;
        return Ok(PathBuf::from(&plan.matrix.path));
    };
    publish_file_checked(
        output,
        |staged| {
            let output_plan = plan.matrix_plan(selected.len())?;
            let mut writer = MatrixWriter::create(staged, output_plan, plan.output_bytes, check)?;
            let mut genes = Vec::with_capacity(selected.len());
            for row in selected {
                let Position::Native(index) = row.position else {
                    bail!("invalid native selection row witness");
                };
                let gene = source.row_id(index, check)?;
                let values = source.row_values(index, check)?;
                if digest(&gene, &values, check)? != row.digest {
                    bail!("selected native row differs from its verified scan");
                }
                writer.push_f64(&values, check)?;
                genes.push(gene);
            }
            writer.finish(&genes, &columns, None, check)?;
            source.finish(check)?;
            verify_current(plan, check)
        },
        check,
    )?;
    Ok(output.into())
}
