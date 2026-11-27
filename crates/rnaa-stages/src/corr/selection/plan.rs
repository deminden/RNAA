//! Fixed-buffer selection planning without decoded genes, records or regexes.
use super::super::{
    annotations::InputTable,
    limits::Shape,
    matrix_input::{expression_plan, transform_memory},
};
use crate::matrix_io::{finish_hdf5, is_hdf5, open_hdf5};
use anyhow::{Context, Result};
use rnaa_storage::{Fence, ManifestArtifact, config::ParsedSpec, error::Condition, model::GeneSet};
use std::path::Path;

#[derive(Debug, Clone)]
pub struct GeneSelectionPlan<'a> {
    pub(super) matrix: ManifestArtifact,
    pub(super) genes: Option<ManifestArtifact>,
    pub(super) annotations: Option<InputTable>,
    pub(super) biotype_max_bytes: Option<u64>,
    pub(super) shape: Shape,
    pub(super) spec: &'a ParsedSpec<GeneSet>,
    memory_bytes: u64,
    pub(super) output_bytes: u64,
}
impl GeneSelectionPlan<'_> {
    pub(super) fn matrix_plan(&self, rows: usize) -> Result<rnaa_formats::matrix_h5::MatrixPlan> {
        expression_plan(self.shape, rows as u128)
    }
    pub fn memory_bytes(&self) -> u64 {
        self.memory_bytes
    }
    pub fn output_bytes(&self) -> u64 {
        self.output_bytes
    }
    pub(super) fn inputs(&self) -> impl Iterator<Item = &ManifestArtifact> {
        std::iter::once(&self.matrix)
            .chain(self.genes.iter())
            .chain(self.annotations.iter().map(|table| &table.source))
    }

    pub fn verify_input_witnesses(&self, inputs: &[ManifestArtifact]) -> Result<()> {
        for input in self.inputs() {
            if !inputs.contains(input) {
                return Err(Condition::InputChanged.with_message(
                    "gene selection inputs differ from the frozen analysis request",
                ));
            }
        }
        Ok(())
    }
}

pub fn preflight_gene_selection<'a>(
    matrix: &ManifestArtifact,
    annotation: Option<&ManifestArtifact>,
    spec: &'a ParsedSpec<GeneSet>,
    fence: &Fence<'_>,
) -> Result<Option<GeneSelectionPlan<'a>>> {
    let selection = spec.value();
    if matches!(selection, GeneSet::All) {
        return Ok(None);
    }
    let biotype = matches!(selection, GeneSet::Biotype(_));
    let annotations = if biotype {
        annotation
            .map(|source| InputTable::inspect_source(source, fence))
            .transpose()?
    } else {
        None
    };
    let mut biotype_max_bytes = None;
    let shape = if biotype && annotations.is_none() {
        if !is_hdf5(Path::new(&matrix.path)) {
            return Err(Condition::InvalidInput.with_message(
                "biotype selection needs a witnessed gene annotation table or an annotated native HDF5 matrix"
            ));
        }
        let reader = open_hdf5(matrix, fence)?;
        biotype_max_bytes = Some(reader.biotype_max_bytes().ok_or_else(|| {
            Condition::InvalidInput.with_message(
                "biotype selection needs embedded gene annotations or a witnessed annotation table",
            )
        })?);
        let shape = super::super::matrix_input::native_shape(reader.shape())?;
        finish_hdf5(reader, matrix, fence)?;
        shape
    } else {
        super::super::matrix_input::inspect(matrix, fence)?
    };
    let gene_list = match selection {
        GeneSet::Genes(path) => Some(inspect_gene_list(path, fence)?),
        _ => None,
    };
    let (memory, output) = estimate_selection(
        shape,
        spec,
        matrix.bytes,
        gene_list.as_ref(),
        annotations.as_ref(),
        biotype_max_bytes.unwrap_or(0),
    )?;
    Ok(Some(GeneSelectionPlan {
        matrix: matrix.clone(),
        genes: gene_list.map(|(source, _)| source),
        annotations,
        biotype_max_bytes,
        shape,
        spec,
        memory_bytes: memory
            .try_into()
            .context("gene selection memory exceeds resource accounting")?,
        output_bytes: output,
    }))
}

fn inspect_gene_list(path: &Path, fence: &Fence<'_>) -> Result<(ManifestArtifact, u128)> {
    ManifestArtifact::snapshot_parsed_checked("GENE_SELECTION", path, None, fence, |input| {
        let mut lines = 1_u128;
        let mut buffer = [0; 64 * 1024];
        loop {
            let count = input.read(&mut buffer)?;
            if count == 0 {
                return Ok(lines);
            }
            lines += buffer[..count]
                .iter()
                .filter(|&&byte| byte == b'\n')
                .count() as u128;
        }
    })
}

fn estimate_selection(
    shape: Shape,
    spec: &ParsedSpec<GeneSet>,
    matrix_bytes: u64,
    gene_list: Option<&(ManifestArtifact, u128)>,
    annotations: Option<&InputTable>,
    biotype_max_bytes: u64,
) -> Result<(u128, u64)> {
    let rows = shape.genes as u128;
    let retained = match spec.value() {
        GeneSet::TopVariance(k) => rows.min(*k as u128),
        _ => rows,
    };
    let binary = expression_plan(shape, retained.max(1))?;
    let base = transform_memory(shape, 256, binary, matrix_bytes)?;
    let calc = || -> Option<u128> {
        let mut memory = base;
        for term in [
            retained.checked_mul(256)?,
            (spec.as_str().len() as u128).checked_mul(64)?,
            gene_list
                .map_or(0, |(g, _)| g.bytes as u128)
                .checked_mul(4)?,
            gene_list.map_or(0, |(_, lines)| *lines).checked_mul(192)?,
        ] {
            memory = memory.checked_add(term)?;
        }
        memory = memory.checked_add((biotype_max_bytes as u128).checked_mul(2)?)?;
        if let Some(table) = annotations {
            for term in [
                (table.source.bytes as u128).checked_mul(8)?,
                (table.shape.genes as u128).checked_mul(512)?,
                table.shape.header_bytes.checked_mul(8)?,
                table.shape.max_record_bytes.checked_mul(16)?,
                (table.shape.samples as u128 + 1).checked_mul(256)?,
            ] {
                memory = memory.checked_add(term)?;
            }
        }
        if matches!(spec.value(), GeneSet::Pattern(_)) {
            memory = memory
                .checked_add((GeneSet::REGEX_BYTES as u128).checked_mul(4)?)?
                .checked_add((GeneSet::REGEX_CACHE_BYTES as u128).checked_mul(2)?)?;
        }
        Some(memory)
    };
    let memory = calc().context("gene selection resource estimate overflow")?;
    let passthrough =
        shape.genes < 2 || matches!(spec.value(), GeneSet::TopVariance(k) if *k >= shape.genes);
    let output = if passthrough { 0 } else { binary.output_bytes };
    Ok((memory, output))
}
