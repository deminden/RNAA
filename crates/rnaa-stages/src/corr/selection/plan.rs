//! Fixed-buffer selection planning without decoded genes, records or regexes.
use super::super::{annotations::InputTable, limits::Shape};
use crate::matrix_source::{MatrixSource, ScientificMatrixReader};
use anyhow::{Context, Result, bail};
use rnaa_core::ManifestArtifact;
use rnaa_core::{
    generations::representations::RepresentationReadPlan,
    resources::{DiskRequest, ResourceRequest},
};
use sha2::{Digest, Sha256};
use std::{io::Read, path::Path};

pub(super) const REGEX_BYTES: usize = 10 * 1024 * 1024;
pub(super) const REGEX_CACHE_BYTES: usize = 2 * 1024 * 1024;

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
pub(super) enum Kind {
    TopVariance(usize),
    MeanGreater(u64),
    Genes,
    Pattern,
    Biotype,
}

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct GeneSelectionPlan {
    pub(super) matrix: ManifestArtifact,
    pub(super) representation: Option<RepresentationReadPlan>,
    pub(super) genes: Option<ManifestArtifact>,
    pub(super) annotations: Option<InputTable>,
    pub(super) biotype_max_bytes: u64,
    pub(super) shape: Shape,
    pub(super) kind: Kind,
    pub(super) spec_digest: [u8; 32],
    memory_bytes: u64,
    pub(super) output_bytes: u64,
}
impl GeneSelectionPlan {
    pub fn verify_read_source(&self, source: MatrixSource<'_>) -> Result<()> {
        source.verify_identity(&self.matrix, self.representation.as_ref())
    }
    pub fn execution_request(
        &self,
        source: MatrixSource<'_>,
        output: &Path,
    ) -> Result<ResourceRequest> {
        self.verify_read_source(source)?;
        let mut request = source.inspection_request()?;
        request.memory_bytes = request
            .memory_bytes
            .checked_add(self.memory_bytes)
            .context("selection and decoder memory overflow")?;
        if self.output_bytes > 0 {
            request.disks.push(DiskRequest {
                path: output
                    .parent()
                    .filter(|p| !p.as_os_str().is_empty())
                    .unwrap_or(Path::new("."))
                    .into(),
                bytes: self.output_bytes,
            });
        }
        Ok(request)
    }
    pub(super) fn matrix_plan(&self, rows: usize) -> Result<rnaa_formats::matrix_h5::MatrixPlan> {
        binary_plan(self.shape, rows as u128)
    }
    pub fn needed(spec: &str) -> bool {
        !spec.trim().is_empty() && !spec.trim().eq_ignore_ascii_case("all")
    }
    pub fn matrix_input(&self) -> &ManifestArtifact {
        &self.matrix
    }
    pub fn memory_bytes(&self) -> u64 {
        self.memory_bytes
    }
    pub fn output_bytes(&self) -> u64 {
        self.output_bytes
    }
    pub fn verify_input_witnesses(&self, inputs: &[ManifestArtifact]) -> Result<()> {
        for input in std::iter::once(&self.matrix)
            .chain(self.genes.iter())
            .chain(self.annotations.iter().map(|table| &table.source))
        {
            if !inputs.contains(input) {
                bail!("gene selection inputs differ from the frozen analysis request");
            }
        }
        Ok(())
    }
    pub(super) fn verify_spec(&self, spec: &str, check: &impl Fn() -> Result<()>) -> Result<()> {
        if spec_digest(spec, check)? != self.spec_digest {
            bail!("gene selection spec changed after admission");
        }
        Ok(())
    }
}

fn spec_digest(spec: &str, check: &impl Fn() -> Result<()>) -> Result<[u8; 32]> {
    let mut hash = Sha256::new();
    for chunk in spec.as_bytes().chunks(64 * 1024) {
        check()?;
        hash.update(chunk);
    }
    check()?;
    Ok(hash.finalize().into())
}

pub fn preflight_gene_selection_checked(
    matrix: &Path,
    spec: &str,
    check: &impl Fn() -> Result<()>,
) -> Result<Option<GeneSelectionPlan>> {
    if !GeneSelectionPlan::needed(spec) {
        return Ok(None);
    }
    let matrix = ManifestArtifact::snapshot_checked("MATRIX", matrix, check)?;
    preflight_gene_selection_source_checked(&matrix, spec, check)
}

pub fn preflight_gene_selection_source_checked(
    matrix: &ManifestArtifact,
    spec: &str,
    check: &impl Fn() -> Result<()>,
) -> Result<Option<GeneSelectionPlan>> {
    preflight_gene_selection_annotated_checked(matrix, None, spec, check)
}

/// Explicit witnessed annotations take precedence over embedded native metadata.
/// Callers admit inspection first, then plan.memory_bytes() before decoding rows.
pub fn preflight_gene_selection_annotated_checked(
    matrix: &ManifestArtifact,
    annotation: Option<&ManifestArtifact>,
    spec: &str,
    check: &impl Fn() -> Result<()>,
) -> Result<Option<GeneSelectionPlan>> {
    preflight_gene_selection_read_source_checked(
        MatrixSource::Original(matrix),
        annotation,
        spec,
        check,
    )
}

pub fn preflight_gene_selection_read_source_checked(
    source: MatrixSource<'_>,
    annotation: Option<&ManifestArtifact>,
    spec: &str,
    check: &impl Fn() -> Result<()>,
) -> Result<Option<GeneSelectionPlan>> {
    if !GeneSelectionPlan::needed(spec) {
        return Ok(None);
    }
    source.validate_work(source.inspection_request()?)?;
    let normalized = spec.trim();
    let (kind, genes_path) = if let Some(n) = normalized.strip_prefix("topvar:") {
        (
            Kind::TopVariance(
                n.trim()
                    .parse()
                    .with_context(|| format!("invalid topvar geneset: '{spec}'"))?,
            ),
            None,
        )
    } else if let Some(value) = normalized.strip_prefix("mean_gt:") {
        let threshold: f64 = value
            .trim()
            .parse()
            .with_context(|| format!("invalid mean_gt geneset: '{spec}'"))?;
        (Kind::MeanGreater(threshold.to_bits()), None)
    } else if let Some(path) = normalized.strip_prefix("genes:") {
        (Kind::Genes, Some(Path::new(path.trim())))
    } else if normalized.starts_with("regex:") {
        (Kind::Pattern, None)
    } else if let Some(biotype) = normalized.strip_prefix("biotype:") {
        if biotype.trim().is_empty() {
            bail!("biotype selection requires a nonempty gene biotype");
        }
        (Kind::Biotype, None)
    } else {
        bail!("unsupported geneset spec '{spec}'");
    };
    let matrix = source.identity();
    let annotations = if kind == Kind::Biotype {
        annotation
            .map(|source| InputTable::inspect_source(source, check))
            .transpose()?
    } else {
        None
    };
    let mut biotype_max_bytes = 0;
    let shape = if kind == Kind::Biotype && annotations.is_none() {
        if !source.is_hdf5() {
            bail!(
                "biotype selection needs a witnessed gene annotation table or an annotated native HDF5 matrix"
            );
        }
        let reader = ScientificMatrixReader::open(source, check)?;
        biotype_max_bytes = reader.biotype_max_bytes().context(
            "biotype selection needs embedded gene annotations or a witnessed annotation table",
        )?;
        let shape = super::super::matrix_input::native_shape(reader.shape())?;
        reader.finish(check)?;
        shape
    } else {
        super::super::matrix_input::inspect_source(source, check)?
    };
    let mut gene_lines = 0_u128;
    let genes = genes_path
        .map(|path| -> Result<_> {
            let source = ManifestArtifact::snapshot_checked("GENE_SELECTION", path, check)?;
            let mut input = source.reader_checked(check)?;
            let mut buffer = [0; 64 * 1024];
            gene_lines = 1;
            loop {
                let count = input.read(&mut buffer)?;
                if count == 0 {
                    break;
                }
                gene_lines = gene_lines
                    .checked_add(buffer[..count].iter().filter(|&&b| b == b'\n').count() as u128)
                    .context("geneset line count overflow")?;
            }
            input.finish()?;
            Ok(source)
        })
        .transpose()?;
    let rows = shape.genes as u128;
    let samples = shape.samples as u128;
    let retained = match kind {
        Kind::TopVariance(k) => rows.min(k as u128),
        _ => rows,
    };
    let calc = || -> Option<(u128, u128)> {
        let mut memory = 64_u128 * 1024 * 1024;
        for term in [
            shape.id_bytes.checked_mul(8)?,
            rows.checked_mul(256)?,
            shape.header_bytes.checked_mul(8)?,
            shape.max_record_bytes.checked_mul(8)?,
            samples.checked_mul(1024)?,
            retained.checked_mul(256)?,
            (spec.len() as u128).checked_mul(64)?,
            genes
                .as_ref()
                .map_or(0, |g| g.bytes as u128)
                .checked_mul(4)?,
            gene_lines.checked_mul(192)?,
        ] {
            memory = memory.checked_add(term)?;
        }
        memory = memory.checked_add((biotype_max_bytes as u128).checked_mul(2)?)?;
        if let Some(table) = &annotations {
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
        if kind == Kind::Pattern {
            memory = memory
                .checked_add((REGEX_BYTES as u128).checked_mul(4)?)?
                .checked_add((REGEX_CACHE_BYTES as u128).checked_mul(2)?)?;
        }
        let output = retained
            .checked_mul(
                samples
                    .checked_mul(330)?
                    .checked_add(samples.checked_mul(3)?)?
                    .checked_add(8)?,
            )?
            .checked_add(shape.id_bytes.checked_mul(2)?)?
            .checked_add(shape.header_bytes.checked_mul(2)?)?
            .checked_add(samples.checked_mul(4)?)?
            .checked_add(1024)?;
        Some((memory, output))
    };
    let (mut memory, mut output) = calc().context("gene selection resource estimate overflow")?;
    output = output.max(binary_plan(shape, retained.max(1))?.output_bytes as u128);
    let binary = binary_plan(shape, retained.max(1))?;
    memory = memory
        .checked_add((binary.working_bytes()? - 64 * 1024 * 1024) as u128)
        .and_then(|n| n.checked_add((matrix.bytes / 64) as u128))
        .context("selection native matrix memory overflow")?;
    if shape.genes < 2 || matches!(kind, Kind::TopVariance(k) if k >= shape.genes) {
        output = 0;
    }
    Ok(Some(GeneSelectionPlan {
        matrix,
        representation: source.representation().cloned(),
        genes,
        annotations,
        biotype_max_bytes,
        shape,
        kind,
        spec_digest: spec_digest(spec, check)?,
        memory_bytes: memory
            .try_into()
            .context("gene selection memory exceeds resource accounting")?,
        output_bytes: output
            .try_into()
            .context("gene selection output exceeds resource accounting")?,
    }))
}

fn binary_plan(shape: Shape, rows: u128) -> Result<rnaa_formats::matrix_h5::MatrixPlan> {
    use rnaa_formats::matrix_h5::{MatrixKind, MatrixPlan};
    let labels = rows
        .checked_mul(shape.max_id as u128)
        .map(|n| n.min(shape.id_bytes))
        .and_then(|n| n.checked_add(shape.header_bytes))
        .and_then(|n| n.checked_add((rows + shape.samples as u128 + 2).checked_mul(8)?))
        .context("selected HDF5 matrix label size overflow")?;
    MatrixPlan::new(
        rows.try_into()?,
        shape.samples.max(1) as u64,
        MatrixKind::Expression,
        false,
        labels.try_into()?,
    )
}
