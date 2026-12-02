//! Scalar plans precede annotation-map decoding and sidecar writes.
use super::super::limits::{
    BoundedMatrixReader, Shape, capture_table_shape, inspect_table_shape_reader,
};
use crate::analysis_tables::TextTableReader;
use anyhow::{Context, Result, bail};
use rnaa_formats::edge_h5::EdgePlan;
use rnaa_storage::{
    Fence, ManifestArtifact,
    model::{ArtifactKind, StageOutput},
    resources::DiskRequest,
};
use std::{
    collections::BTreeSet,
    fs,
    path::{Path, PathBuf},
};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CorrelationAnnotationPlan {
    pub(super) annotation: InputTable,
    pub(super) targets: Vec<Target>,
    memory_bytes: u64,
    pub(super) output_bytes: u64,
}
impl CorrelationAnnotationPlan {
    pub fn needed(outputs: &[StageOutput]) -> bool {
        outputs.iter().any(|output| sidecar_name(output).is_some())
    }
    pub fn memory_bytes(&self) -> u64 {
        self.memory_bytes
    }
    pub fn output_bytes(&self) -> u64 {
        self.output_bytes
    }
    pub fn disk_requests(&self) -> Vec<DiskRequest> {
        self.targets
            .iter()
            .map(|target| DiskRequest::new(target.output.clone(), target.output_bytes))
            .collect()
    }
}
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub(in crate::corr) struct InputTable {
    pub source: ManifestArtifact,
    pub shape: Shape,
    #[serde(skip)]
    decoded_bytes: u64,
}
type TableReader<'a> = csv::Reader<BoundedMatrixReader<TextTableReader<'a>>>;
impl InputTable {
    fn inspect(path: &Path, kind: &str, fence: &Fence<'_>) -> Result<Self> {
        let path = fs::canonicalize(path)?;
        if kind == ArtifactKind::CorrEdges.as_str() {
            let source = ManifestArtifact::snapshot_checked(kind, &path, fence)?;
            return Self::inspect_source(&source, fence);
        }
        let (source, shape) = capture_table_shape(kind, &path, None, fence)?;
        Ok(Self {
            decoded_bytes: source.bytes,
            source,
            shape,
        })
    }
    pub(in crate::corr) fn inspect_source(
        source: &ManifestArtifact,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let mut input = TextTableReader::open(source, fence)?;
        let decoded_bytes = match &input {
            TextTableReader::Plain(_) => source.bytes,
            TextTableReader::Edges(reader) => reader.decoded_bytes(),
        };
        let shape = inspect_table_shape_reader(&mut input, fence)?;
        input.finish()?;
        Ok(Self {
            source: source.clone(),
            shape,
            decoded_bytes,
        })
    }
    pub fn reader<'a>(&self, fence: &'a Fence<'a>) -> Result<TableReader<'a>> {
        Ok(csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .from_reader(BoundedMatrixReader::new(
                TextTableReader::open(&self.source, fence)?,
                self.shape,
                "correlation annotation input",
            )))
    }
}
fn sidecar_name((kind, path): &StageOutput) -> Option<&'static str> {
    correlation_annotation_output((*kind, path.file_name()?.to_str()?)).map(|(_, name)| name)
}

pub fn correlation_annotation_output(
    (kind, name): (ArtifactKind, &str),
) -> Option<(ArtifactKind, &'static str)> {
    use ArtifactKind::{CorrEdges, CorrModules, EnrichmentTable};
    let annotated = match (kind, name) {
        (CorrEdges, "edges_topk.h5") => "edges_topk_annotated.h5",
        (CorrEdges, "edges_threshold.h5") => "edges_threshold_annotated.h5",
        (CorrModules, "modules_top_genes.tsv") => "modules_top_genes_annotated.tsv",
        (EnrichmentTable, "module_t_values.tsv") => "module_t_values_annotated.tsv",
        _ => return None,
    };
    Some((kind, annotated))
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct Target {
    pub input: InputTable,
    pub output: PathBuf,
    pub output_bytes: u64,
    pub edge_plan: Option<EdgePlan>,
    pub artifact_kind: ArtifactKind,
}

pub fn preflight_correlation_annotations(
    outputs: &[StageOutput],
    annotation: &Path,
    fence: &Fence<'_>,
) -> Result<Option<CorrelationAnnotationPlan>> {
    if !CorrelationAnnotationPlan::needed(outputs) {
        return Ok(None);
    }
    let annotation = InputTable::inspect(annotation, "GENE_ANNOTATION", fence)?;
    let mut targets = Vec::new();
    let mut destinations = BTreeSet::new();
    for output @ (artifact_kind, path) in outputs {
        let Some(name) = sidecar_name(output) else {
            continue;
        };
        fence.poll()?;
        let edges = *artifact_kind == ArtifactKind::CorrEdges;
        let parent = path
            .parent()
            .filter(|path| !path.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let output = fs::canonicalize(parent)?.join(name);
        if !destinations.insert(output.clone()) {
            bail!("duplicate correlation annotation destination");
        }
        let input = InputTable::inspect(path, artifact_kind.as_str(), fence)?;
        // Annotation adds two fields per gene. Quoting can double their bytes;
        // original table text is also allowed a conservative re-encoding margin.
        let genes = if edges { 2 } else { 1 };
        let extra = annotation
            .shape
            .max_record_bytes
            .checked_mul(genes * 2)
            .and_then(|n| n.checked_add(16))
            .context("annotation row estimate overflow")?;
        let quote_marks = (input.shape.samples as u128 + 1)
            .checked_mul(2)
            .and_then(|n| n.checked_mul(input.shape.genes as u128 + 1))
            .context("annotation quoting estimate overflow")?;
        let decoded_output_bytes = u128::from(input.decoded_bytes)
            .checked_mul(2)
            .and_then(|n| n.checked_add(quote_marks))
            .and_then(|n| {
                extra
                    .checked_mul(input.shape.genes as u128)
                    .and_then(|extra| n.checked_add(extra))
            })
            .and_then(|n| n.checked_add(64 * 1024))
            .context("annotation output estimate overflow")?
            .try_into()
            .context("annotation output exceeds resource accounting")?;
        let edge_plan = edges
            .then(|| EdgePlan::new(decoded_output_bytes))
            .transpose()?;
        let output_bytes = edge_plan.map_or(decoded_output_bytes, EdgePlan::output_bytes);
        targets.push(Target {
            input,
            output,
            output_bytes,
            edge_plan,
            artifact_kind: *artifact_kind,
        });
    }
    for source in std::iter::once(&annotation).chain(targets.iter().map(|target| &target.input)) {
        if destinations.contains(Path::new(&source.source.path)) {
            bail!("correlation annotation destination would replace an input");
        }
    }
    let max_record = std::iter::once(&annotation)
        .chain(targets.iter().map(|target| &target.input))
        .map(|input| input.shape.max_record_bytes)
        .max()
        .unwrap();
    let max_columns = std::iter::once(&annotation)
        .chain(targets.iter().map(|target| &target.input))
        .map(|input| input.shape.samples as u128 + 1)
        .max()
        .unwrap();
    let edge_working_bytes = targets
        .iter()
        .filter_map(|target| target.edge_plan.map(EdgePlan::working_bytes))
        .max()
        .unwrap_or_default();
    // The map retains a shortened ID and at most two fields from each row.
    // Allow slack for string allocations and charge map buckets and growth
    // separately, including while the old table is being replaced.
    let memory = 64_u128 * 1024 * 1024
        + u128::from(annotation.decoded_bytes) * 3
        + annotation.shape.genes as u128 * 512
        + max_record * 16
        + max_columns * 128
        + u128::from(edge_working_bytes);
    let output_bytes = targets.iter().try_fold(0_u64, |sum, target| {
        sum.checked_add(target.output_bytes)
            .context("annotation output total overflow")
    })?;
    Ok(Some(CorrelationAnnotationPlan {
        annotation,
        targets,
        memory_bytes: memory
            .try_into()
            .context("annotation memory exceeds resource accounting")?,
        output_bytes,
    }))
}
