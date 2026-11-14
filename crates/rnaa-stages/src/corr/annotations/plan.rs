//! Scalar plans precede annotation-map decoding and sidecar writes.
use super::super::limits::{BoundedMatrixReader, Shape, inspect_table_shape_reader};
use anyhow::{Context, Result, bail};
use rnaa_core::{ManifestArtifact, manifest::VerifiedArtifactReader, resources::DiskRequest};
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
    pub fn needed(outputs: &[PathBuf]) -> bool {
        outputs
            .iter()
            .any(|path| TableKind::from_path(path).is_some())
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
            .map(|target| DiskRequest {
                path: target.output.clone(),
                bytes: target.output_bytes,
            })
            .collect()
    }
}
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub(in crate::corr) struct InputTable {
    pub source: ManifestArtifact,
    pub shape: Shape,
}
pub(super) type TableReader<'a, F> =
    csv::Reader<BoundedMatrixReader<VerifiedArtifactReader<&'a F>>>;
impl InputTable {
    fn inspect(path: &Path, kind: &str, check: &impl Fn() -> Result<()>) -> Result<Self> {
        let path = fs::canonicalize(path)?;
        let source = ManifestArtifact::snapshot_checked(kind, &path, check)?;
        Self::inspect_source(&source, check)
    }
    pub(in crate::corr) fn inspect_source(
        source: &ManifestArtifact,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        let mut input = source.reader_checked(check)?;
        let shape = inspect_table_shape_reader(&mut input, check)?;
        input.finish()?;
        Ok(Self {
            source: source.clone(),
            shape,
        })
    }
    pub fn reader<'a, F: Fn() -> Result<()>>(&self, check: &'a F) -> Result<TableReader<'a, F>> {
        Ok(csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .from_reader(BoundedMatrixReader::for_table(
                self.source.reader_checked(check)?,
                self.shape,
            )))
    }
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum TableKind {
    Edges,
    Genes,
}
impl TableKind {
    fn from_path(path: &Path) -> Option<Self> {
        match path.file_name()?.to_str()? {
            "edges_topk.tsv" | "edges_threshold.tsv" => Some(Self::Edges),
            "modules_top_genes.tsv" | "module_t_values.tsv" => Some(Self::Genes),
            _ => None,
        }
    }
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct Target {
    pub input: InputTable,
    pub output: PathBuf,
    pub output_bytes: u64,
    pub kind: TableKind,
}

pub fn preflight_correlation_annotations_checked(
    outputs: &[PathBuf],
    annotation: &Path,
    check: &impl Fn() -> Result<()>,
) -> Result<Option<CorrelationAnnotationPlan>> {
    if !CorrelationAnnotationPlan::needed(outputs) {
        return Ok(None);
    }
    let annotation = InputTable::inspect(annotation, "GENE_ANNOTATION", check)?;
    let mut targets = Vec::new();
    let mut destinations = BTreeSet::new();
    for path in outputs {
        let Some(kind) = TableKind::from_path(path) else {
            continue;
        };
        check()?;
        let name = path
            .file_name()
            .unwrap()
            .to_str()
            .context("annotation output is not UTF-8")?
            .replace(".tsv", "_annotated.tsv");
        let parent = path
            .parent()
            .filter(|path| !path.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let output = fs::canonicalize(parent)?.join(name);
        if !destinations.insert(output.clone()) {
            bail!("duplicate correlation annotation destination");
        }
        let input = InputTable::inspect(path, "CORRELATION_TABLE", check)?;
        // Annotation adds two fields per gene. Quoting can double their bytes;
        // original table text is also allowed a conservative re-encoding margin.
        let genes = if kind == TableKind::Edges { 2 } else { 1 };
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
        let output_bytes = (input.source.bytes as u128)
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
        targets.push(Target {
            input,
            output,
            output_bytes,
            kind,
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
    let memory = 64_u128 * 1024 * 1024
        + annotation.source.bytes as u128 * 8
        + annotation.shape.genes as u128 * 512
        + max_record * 16
        + max_columns * 128;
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
