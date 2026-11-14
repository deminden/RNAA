//! Fixed-buffer input inspection and an exact borrowed model-output witness.
use super::super::limits::{AdjustmentEstimate, Shape};
use crate::design::{Purpose, ScientificDesign};
use crate::matrix_source::MatrixSource;
use anyhow::{Context, Result, bail};
use rnaa_core::{
    ManifestArtifact,
    generations::representations::RepresentationReadPlan,
    metadata::MetadataConfig,
    resources::{DiskRequest, ResourceRequest},
    util::{JsonEncoding, json_pretty_encoding_checked},
};
use std::path::Path;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AdjustmentPlan {
    pub(crate) matrix: ManifestArtifact,
    representation: Option<RepresentationReadPlan>,
    pub(super) metadata: Option<ManifestArtifact>,
    pub(crate) shape: Shape,
    pub(super) model: Option<JsonEncoding>,
    pub(crate) estimate: AdjustmentEstimate,
    pub(crate) matrix_output_bytes: u64,
}
impl AdjustmentPlan {
    pub fn genes(&self) -> usize {
        self.shape.genes
    }
    pub fn matrix_input(&self) -> &ManifestArtifact {
        &self.matrix
    }
    pub fn representation_input(&self) -> Option<&RepresentationReadPlan> {
        self.representation.as_ref()
    }
    /// Bind every inspected input, shape, model and bound before releasing the
    /// decoded plan across a resource wait. This digest grants no read authority.
    pub fn fingerprint_checked(&self, check: &impl Fn() -> Result<()>) -> Result<String> {
        Ok(json_pretty_encoding_checked(
            &(
                &self.matrix,
                &self.representation,
                &self.metadata,
                (
                    self.shape.genes,
                    self.shape.samples,
                    self.shape.max_id,
                    self.shape.id_bytes,
                    self.shape.header_bytes,
                    self.shape.max_record_bytes,
                ),
                self.model
                    .as_ref()
                    .map(|model| (model.bytes, &model.sha256)),
                &self.estimate,
                self.matrix_output_bytes,
            ),
            check,
        )?
        .sha256)
    }
    /// The complete live decoder, private copy and adjustment allowance. A
    /// converted source's session also owns its separately admitted metadata.
    pub fn execution_request(&self, paths: &rnaa_core::ProjectPaths) -> Result<ResourceRequest> {
        let mut request = if let Some(plan) = &self.representation {
            crate::format_conversion::projection::request(plan)?
        } else {
            ResourceRequest {
                cpu_threads: 1,
                disks: crate::matrix_io::scratch_disks(&self.matrix),
                ..Default::default()
            }
        };
        request.memory_bytes = request
            .memory_bytes
            .checked_add(self.memory_bytes())
            .context("converted adjustment memory overflow")?;
        request.disks.push(DiskRequest {
            path: paths.corr_dir.clone(),
            bytes: self.output_bytes(),
        });
        Ok(request)
    }
    pub(super) fn verify_read_source(&self, source: MatrixSource<'_>) -> Result<()> {
        if self.matrix != source.identity()
            || self.representation.as_ref() != source.representation()
        {
            bail!("adjustment read format or authority changed after admission");
        }
        Ok(())
    }
    pub fn memory_bytes(&self) -> u64 {
        self.estimate.memory_bytes
    }
    pub fn output_bytes(&self) -> u64 {
        self.estimate.output_bytes
    }
    pub fn model_output_bytes(&self) -> u64 {
        self.model.as_ref().map_or(0, |model| model.bytes)
    }
    pub fn matrix_output_bytes(&self) -> u64 {
        self.matrix_output_bytes
    }
    pub fn verify_metadata_witness(&self, inputs: &[ManifestArtifact]) -> Result<()> {
        if let Some(metadata) = &self.metadata
            && !inputs.contains(metadata)
        {
            bail!("adjustment metadata differs from its frozen analysis request");
        }
        Ok(())
    }
    pub fn verify_matrix_witness(&self, expected: &ManifestArtifact) -> Result<()> {
        if &self.matrix != expected {
            bail!("adjustment matrix differs from its frozen analysis request");
        }
        Ok(())
    }
    pub(super) fn verify_model(
        &self,
        model: Option<&ScientificDesign>,
        schema: &MetadataConfig,
        check: &impl Fn() -> Result<()>,
    ) -> Result<()> {
        if model_encoding(model, schema, self.shape.samples, check)? != self.model {
            bail!("adjustment model changed after admission");
        }
        Ok(())
    }
    pub(super) fn verify_sources(&self, check: &impl Fn() -> Result<()>) -> Result<()> {
        for input in std::iter::once(&self.matrix).chain(self.metadata.iter()) {
            if !input.matches_file_checked(check)? {
                bail!(
                    "adjustment input changed before publication: {}",
                    input.path
                );
            }
        }
        Ok(())
    }
}

fn model_encoding(
    model: Option<&ScientificDesign>,
    schema: &MetadataConfig,
    samples: usize,
    check: &impl Fn() -> Result<()>,
) -> Result<Option<JsonEncoding>> {
    model
        .map(|model| {
            let columns = model.coefficient_names.len();
            if model.schema_version != 1
                || model.purpose != Purpose::Correlation
                || model.samples.len() != samples
                || model.matrix.len()
                    != samples
                        .checked_mul(columns)
                        .context("adjustment model shape overflow")?
                || model.rank != columns
                || samples.saturating_sub(columns) < 2
                || model.residual_degrees_of_freedom != samples.saturating_sub(columns)
                || (!model.offsets.is_empty() && model.offsets.len() != samples)
                || !model.contrasts.is_empty()
            {
                bail!("invalid frozen correlation adjustment model dimensions/rank");
            }
            for chunk in model.matrix.chunks(8192) {
                check()?;
                if chunk.iter().any(|value| !value.is_finite()) {
                    bail!("adjustment design requires finite values");
                }
            }
            for chunk in model.offsets.chunks(8192) {
                check()?;
                if chunk.iter().any(|value| *value != 0.0) {
                    bail!("offset terms are not supported for linear residualization");
                }
            }
            json_pretty_encoding_checked(&model.contract_view(schema), check)
        })
        .transpose()
}

/// The model has already passed scientific preparation. This phase verifies its
/// borrowed shape/encoding, rather than allocating another metadata/model frame.
pub fn preflight_adjustment_checked(
    matrix: &Path,
    samplesheet: &Path,
    model: Option<&ScientificDesign>,
    schema: &MetadataConfig,
    check: &impl Fn() -> Result<()>,
) -> Result<AdjustmentPlan> {
    check()?;
    let source = ManifestArtifact::snapshot_checked("MATRIX", matrix, check)?;
    preflight_adjustment_source_checked(&source, samplesheet, model, schema, check)
}

pub fn preflight_adjustment_source_checked(
    matrix: &ManifestArtifact,
    samplesheet: &Path,
    model: Option<&ScientificDesign>,
    schema: &MetadataConfig,
    check: &impl Fn() -> Result<()>,
) -> Result<AdjustmentPlan> {
    preflight_adjustment_read_source_checked(
        MatrixSource::Original(matrix),
        samplesheet,
        model,
        schema,
        check,
    )
}

/// Inspect a genuine converted view under its complete decoder allowance while
/// retaining the original logical witness in the scientific adjustment plan.
pub fn preflight_adjustment_read_source_checked(
    source: MatrixSource<'_>,
    samplesheet: &Path,
    model: Option<&ScientificDesign>,
    schema: &MetadataConfig,
    check: &impl Fn() -> Result<()>,
) -> Result<AdjustmentPlan> {
    check()?;
    source.validate_work(source.inspection_request()?)?;
    let matrix = source.identity();
    let representation = source.representation().cloned();
    let shape = super::super::matrix_input::inspect_source(source, check)?;
    if shape.genes == 0 || shape.samples < 2 {
        bail!("adjustment requires nonempty genes and at least two samples");
    }
    let encoding = model_encoding(model, schema, shape.samples, check)?;
    let metadata = model
        .map(|_| ManifestArtifact::snapshot_checked("METADATA", samplesheet, check))
        .transpose()?;
    let binary = super::super::matrix_input::expression_plan(shape)?;
    let n = shape.genes as u128;
    let s = shape.samples as u128;
    let c = model.map_or(0, |model| model.coefficient_names.len()) as u128;
    let calculate = || -> Option<(u128, u128, u128)> {
        let mut memory = 64_u128 * 1024 * 1024;
        // No full numeric matrix or second decoded samplesheet is loaded. Shape
        // guards bound CSV allocations before bytes reach the parser.
        for term in [
            shape.id_bytes.checked_mul(8)?,
            n.checked_mul(512)?,
            shape.max_record_bytes.checked_mul(8)?,
            shape.header_bytes.checked_mul(8)?,
            s.checked_mul(1024)?,
            s.checked_mul(c)?.checked_mul(512)?,
            c.checked_mul(c)?.checked_mul(512)?,
            (encoding.as_ref().map_or(0, |e| e.bytes) as u128).checked_mul(32)?,
        ] {
            memory = memory.checked_add(term)?;
        }
        let matrix_output = binary.output_bytes as u128;
        let total_output =
            matrix_output.checked_add(encoding.as_ref().map_or(0, |e| e.bytes) as u128)?;
        Some((memory, matrix_output, total_output))
    };
    let (mut memory, matrix_output, total_output) =
        calculate().context("adjustment resource estimate overflow")?;
    memory = memory
        .checked_add((binary.working_bytes()? - 64 * 1024 * 1024) as u128)
        .and_then(|n| n.checked_add((matrix.bytes / 64) as u128))
        .context("adjustment native matrix memory overflow")?;
    Ok(AdjustmentPlan {
        estimate: AdjustmentEstimate {
            genes: shape.genes,
            samples: shape.samples,
            input_bytes: matrix.bytes,
            gene_id_bytes: shape
                .id_bytes
                .try_into()
                .context("adjustment ID size exceeds byte accounting")?,
            memory_bytes: memory
                .try_into()
                .context("adjustment memory exceeds byte accounting")?,
            output_bytes: total_output
                .try_into()
                .context("adjustment output exceeds byte accounting")?,
        },
        matrix,
        representation,
        metadata,
        shape,
        model: encoding,
        matrix_output_bytes: matrix_output
            .try_into()
            .context("adjustment matrix output exceeds byte accounting")?,
    })
}
