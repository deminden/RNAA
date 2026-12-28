//! Inspect selected generations and plan resource claims without retaining state while waiting.
use super::{
    MIB, Mode, Request, Validation, cohort, design::ExternalInputs, publication::Projection, survey,
};
use crate::context::ProjectCtx;
use anyhow::{Context, Result, bail};
use rnaa_formats::{
    edge_h5,
    matrix_h5::{MatrixProjection, MatrixReader},
};
use rnaa_stages::analysis_tables::{self, TableFormat};
use rnaa_stages::{
    corr::{CorrelationHeaderPlan, CorrelationInput, MetadataInputPlan},
    matrix_io::MatrixReadAdmission,
};
use rnaa_storage::{
    Database, Fence, ManifestArtifact, ProjectConfig, ProjectPaths,
    error::Condition,
    generations::{GenerationHead, GenerationMetadataPlan, OutputGroup},
    resources::{DiskRequest, ResourceRequest},
    util::json_compact_encoding_checked,
};
use std::{collections::HashMap, fs, path::Path};

// Header and string offsets are inspected in fixed windows. No numerical
// chunk index or decoded labels are retained under this allowance.
pub(super) const FORMAT_INSPECTION_MEMORY: u64 = MatrixProjection::INSPECTION_MEMORY;

#[derive(PartialEq, Eq, Hash)]
struct NativeProjection {
    checksum: String,
    bytes: u64,
    format: TableFormat,
    h5ad: bool,
    summarize: bool,
}

#[derive(Clone, Copy)]
struct OutputBounds {
    memory: u64,
    limit: u64,
    summary: u64,
}

/// Keep only scalar size estimates across the write wait. Cached bounds apply
/// to the same digests and formats, and the admitted plan verifies the payloads.
pub(super) struct ProjectionEstimates {
    largest_edge: u64,
    pub edge_inspection_memory: u64,
    bounds: HashMap<NativeProjection, OutputBounds>,
}

impl ProjectionEstimates {
    pub fn new(largest_edge: u64) -> Self {
        let edge_inspection_memory = if largest_edge == 0 {
            0
        } else {
            edge_h5::inspection_memory(largest_edge)
        };
        Self {
            largest_edge,
            edge_inspection_memory,
            bounds: HashMap::new(),
        }
    }

    fn file_bounds(
        &mut self,
        file: &Selected,
        summarize: bool,
        fence: &Fence<'_>,
    ) -> Result<OutputBounds> {
        let input = &file.source;
        let format = file.format;
        let h5ad = matches!(file.projection, Projection::H5ad);
        if file.is_provenance() {
            return Ok(OutputBounds {
                memory: 0,
                limit: input.bytes,
                summary: 0,
            });
        }
        if matches!(format, TableFormat::Edges) && input.bytes > self.largest_edge {
            return Err(Condition::InputChanged
                .with_message("selected sparse edge file grew before export inspection; retry"));
        }
        let key = matches!(
            format,
            TableFormat::Matrix { .. } | TableFormat::Table(_) | TableFormat::Edges
        )
        .then(|| NativeProjection {
            checksum: input.checksum.clone(),
            bytes: input.bytes,
            format,
            h5ad,
            summarize,
        });
        if let Some(bounds) = key.as_ref().and_then(|key| self.bounds.get(key)) {
            return Ok(*bounds);
        }
        let output_limit = |bytes| super::publication::output_limit(format, bytes);
        let (memory, limit, summary) = match format {
            TableFormat::Matrix { .. } => {
                let matrix = rnaa_stages::matrix_io::inspect_projection(input, h5ad, fence)?;
                let memory = MatrixReader::inspection_memory(input.bytes)
                    .checked_add(matrix.memory_bytes)
                    .context("export matrix memory estimate overflow")?;
                let summary = if summarize {
                    matrix_summary_memory(&matrix)?
                } else {
                    0
                };
                (memory, matrix.output_bytes, summary)
            }
            TableFormat::Table(_) => (
                analysis_tables::table_export_memory(input, fence)?,
                output_limit(input.bytes)?,
                0,
            ),
            TableFormat::Edges => {
                let edge = analysis_tables::inspect_edge_projection(input, fence)?;
                let memory = self
                    .edge_inspection_memory
                    .checked_add(edge.record_memory)
                    .context("export sparse edge memory estimate overflow")?;
                (
                    memory,
                    output_limit(edge.decoded_bytes.max(input.bytes))?,
                    0,
                )
            }
            TableFormat::Abundance => (
                rnaa_formats::quant_h5::QuantReader::EXPORT_MEMORY_BYTES,
                output_limit(input.bytes)?,
                0,
            ),
            TableFormat::Text => (
                // Text metadata and module tables can have many small fields.
                input
                    .bytes
                    .checked_mul(32)
                    .context("export table memory estimate overflow")?,
                output_limit(input.bytes)?,
                0,
            ),
        };
        let bounds = OutputBounds {
            memory,
            limit,
            summary,
        };
        if let Some(key) = key {
            self.bounds.insert(key, bounds);
        }
        Ok(bounds)
    }
}

pub(super) struct Plan {
    pub selected: SelectedArtifacts,
    pub validation_heads: Vec<GenerationHead>,
    pub cohort_guard: Option<cohort::Guard>,
    pub survey_proof: Option<survey::SurveyProof>,
    pub manifest_limit: u64,
    pub summary_limit: Option<u64>,
    pub external: Option<ExternalInputs>,
    pub samplesheet_bytes: Option<u64>,
    pub resources: ResourceRequest,
}
impl Plan {
    pub fn fingerprint(&self, fence: &Fence<'_>) -> Result<String> {
        Ok(json_compact_encoding_checked(
            &(&self.selected, &self.validation_heads, &self.external),
            None,
            fence,
        )?
        .sha256)
    }
}

pub(super) fn capture(
    project: ProjectCtx<'_>,
    request: &Request<'_>,
    metadata_memory: u64,
    fence: &Fence<'_>,
    estimates: &mut ProjectionEstimates,
    external_matrix: Option<&MatrixReadAdmission>,
    verify_payloads: bool,
) -> Result<Plan> {
    let ProjectCtx { paths, db, config } = project;
    let (mut selected, matrix_bytes) = select(db, request, fence, verify_payloads)?;
    let heads = &selected.heads;
    let (validation_heads, upstream_matrix_bytes) =
        validation_heads(db, config, request, heads, fence, verify_payloads)?;
    let cohort_guard = (request.validation >= Validation::Cohort)
        .then(|| {
            cohort::Guard::capture(
                project,
                &validation_heads,
                request.validation >= Validation::Admission,
                fence,
            )
        })
        .transpose()?;
    let survey_proof = survey_proof(db, request, &selected)?;
    let files = &mut selected.files;
    let Projections {
        memory_bytes,
        mut disk_bytes,
        manifest_limit,
        summary_memory,
    } = plan_projections(request, files, fence, estimates)?;
    let mut memory = memory_bytes
        .max(request.selection.format_inspection_memory())
        .max(estimates.edge_inspection_memory)
        .checked_add(metadata_memory)
        .and_then(|v| {
            (files.len() as u64)
                .checked_mul(64 * 1024)
                .and_then(|metadata| v.checked_add(metadata))
        })
        .context("export memory estimate overflow")?;
    let design = if request.validation >= Validation::Design {
        let design = design_estimate(
            project,
            &validation_heads,
            external_matrix,
            metadata_memory,
            fence,
        )?;
        let validation_matrix = matrix_bytes
            .max(upstream_matrix_bytes)
            .max(external_matrix.and_then(MatrixReadAdmission::native_bytes));
        if let Some(bytes) = validation_matrix {
            // Input validation and output projection open native readers in
            // sequence. The catalog claim already covers process memory.
            memory = memory.max(
                metadata_memory
                    .checked_add(MatrixReader::inspection_memory(bytes))
                    .context("HDF5 validation memory estimate overflow")?,
            );
        }
        Some(design)
    } else {
        None
    };
    let scratch_disk = 4 * MIB + design.as_ref().map_or(0, |d| d.scratch_disk);
    if let Some(design) = &design {
        memory = memory
            .checked_add(design.memory)
            .context("design memory estimate overflow")?;
    }
    let samplesheet_bytes = design.as_ref().map(|d| d.samplesheet_bytes);
    let summary_limit = if matches!(request.mode, Mode::Survey { .. }) {
        Some(survey_summary(
            files,
            summary_memory,
            &mut memory,
            &mut disk_bytes,
        )?)
    } else {
        None
    };
    let disks = disks(paths, scratch_disk, disk_bytes);
    memory = memory
        .checked_add(super::JOB_QUERY_MEMORY)
        .context("export job-query memory estimate overflow")?;
    Ok(Plan {
        selected,
        validation_heads,
        cohort_guard,
        survey_proof,
        manifest_limit,
        summary_limit,
        external: design.and_then(|d| d.external),
        samplesheet_bytes,
        resources: ResourceRequest::new(1, memory, disks),
    })
}

#[derive(serde::Serialize)]
pub(super) struct SelectedArtifacts {
    pub heads: Vec<GenerationHead>,
    pub files: Vec<Selected>,
}

#[derive(serde::Serialize)]
pub(super) struct Selected {
    pub owner: usize,
    pub source: ManifestArtifact,
    pub projection: Projection,
    pub limit: u64,
    #[serde(skip)]
    pub format: TableFormat,
}

impl Selected {
    fn new(
        owner: usize,
        source: ManifestArtifact,
        format: TableFormat,
        projection: Projection,
    ) -> Self {
        Self {
            owner,
            source,
            format,
            projection,
            limit: 0,
        }
    }

    pub fn is_provenance(&self) -> bool {
        matches!(self.projection, Projection::Provenance)
    }
}

struct Projections {
    memory_bytes: u64,
    disk_bytes: u64,
    manifest_limit: u64,
    summary_memory: u64,
}

fn plan_projections(
    request: &Request<'_>,
    files: &mut [Selected],
    fence: &Fence<'_>,
    estimates: &mut ProjectionEstimates,
) -> Result<Projections> {
    let summarize = matches!(request.mode, Mode::Survey { .. });
    let mut summary_memory = 0_u64;
    let mut memory_bytes = 0;
    let mut disk_bytes = 0_u64;
    let mut output_count = 0_u64;
    for file in files {
        fence.poll()?;
        let OutputBounds {
            memory,
            limit,
            summary,
        } = estimates.file_bounds(file, summarize, fence)?;
        summary_memory = summary_memory
            .checked_add(summary)
            .context("survey matrix memory estimate overflow")?;
        memory_bytes = memory_bytes.max(memory);
        file.limit = limit;
        let count = 1 + u64::from(matches!(
            file.projection,
            Projection::Table { annotated: true }
        ));
        output_count = output_count
            .checked_add(count)
            .context("export table count overflow")?;
        disk_bytes = limit
            .checked_mul(count)
            .and_then(|n| disk_bytes.checked_add(n))
            .context("export projection size overflow")?;
    }
    let manifest_limit = output_count
        .checked_mul(64 * 1024)
        .and_then(|v| v.checked_add(4 * MIB))
        .context("export manifest estimate overflow")?;
    let disk_bytes = disk_bytes
        .checked_add(manifest_limit)
        .context("export disk estimate overflow")?;
    Ok(Projections {
        memory_bytes,
        disk_bytes,
        manifest_limit,
        summary_memory,
    })
}

/// Read registered output witnesses for sizing, then verify the complete
/// payload when rebuilding the plan under the write reservation.
fn outputs(
    db: &Database,
    head: &GenerationHead,
    fence: &Fence<'_>,
    verify_payloads: bool,
) -> Result<Vec<ManifestArtifact>> {
    if !verify_payloads {
        fence.poll()?;
        return db.generation_output_artifacts(head);
    }
    db.verified_generation_outputs(head, fence)?.ok_or_else(|| {
        Condition::InputChanged.with_message(format_args!(
            "selected {} generation failed verification",
            head.output_group.as_str()
        ))
    })
}

fn project_outputs(
    db: &Database,
    group: OutputGroup,
    fence: &Fence<'_>,
    verify_payloads: bool,
) -> Result<Option<(GenerationHead, Vec<ManifestArtifact>)>> {
    if !verify_payloads {
        fence.poll()?;
        return db.selected_generation_outputs(group, db.project_id());
    }
    let Some(head) = db.generation_head(group, db.project_id())? else {
        return Ok(None);
    };
    let files = outputs(db, &head, fence, true)?;
    Ok(Some((head, files)))
}

fn select(
    db: &Database,
    request: &Request<'_>,
    fence: &Fence<'_>,
    verify_payloads: bool,
) -> Result<(SelectedArtifacts, Option<u64>)> {
    let mut heads: Vec<GenerationHead> = Vec::new();
    let mut files = Vec::new();
    let mut matrix_bytes: Option<u64> = None;
    for group in request.selection.groups() {
        let (selected_heads, mut planned_outputs) = if *group == OutputGroup::Quant {
            (db.generation_heads_for_group(OutputGroup::Quant)?, None)
        } else {
            let Some((head, files)) = project_outputs(db, *group, fence, verify_payloads)? else {
                continue;
            };
            (vec![head], Some(files))
        };
        for head in selected_heads {
            let outputs = match planned_outputs.take() {
                Some(files) => files,
                None => outputs(db, &head, fence, verify_payloads)?,
            };
            let largest_matrix = largest_validation_matrix(&outputs);
            let owner = heads.len();
            let prior = files.len();
            let mut provenance = Vec::new();
            for source in outputs {
                let format = TableFormat::for_artifact(&source);
                if request.selection.selects_file(&source, format)? {
                    let projection = Projection::for_table(format, request.format);
                    files.push(Selected::new(owner, source, format, projection));
                } else if source.kind == "MANIFEST" && source.path.ends_with(".json") {
                    provenance.push(Selected::new(owner, source, format, Projection::Provenance));
                }
            }
            if files.len() == prior {
                continue;
            }
            matrix_bytes = matrix_bytes.max(largest_matrix);
            if provenance.is_empty() {
                bail!(
                    "selected {} generation has no registered provenance manifest",
                    group.as_str()
                );
            }
            files.extend(provenance);
            heads.push(head);
        }
    }
    if heads.is_empty() {
        bail!(
            "there are no such results yet. `rnaa deseq2` or `rnaa run` makes the tables; `rnaa export --per-run DIR` writes counts without them"
        );
    }
    Ok((SelectedArtifacts { heads, files }, matrix_bytes))
}

/// Extra resources for checking recorded designs against current metadata.
struct DesignEstimate {
    memory: u64,
    scratch_disk: u64,
    external: Option<ExternalInputs>,
    samplesheet_bytes: u64,
}

fn design_estimate(
    ProjectCtx { paths, db, config }: ProjectCtx<'_>,
    validation_heads: &[GenerationHead],
    external_matrix: Option<&MatrixReadAdmission>,
    metadata_memory: u64,
    fence: &Fence<'_>,
) -> Result<DesignEstimate> {
    let external_header = if validation_heads
        .iter()
        .any(|head| head.output_group == OutputGroup::Corr)
        && let Some(matrix) = &config.corr.matrix
    {
        let admitted = external_matrix.ok_or_else(|| {
            Condition::InputChanged.with_message("external matrix changed during export admission")
        })?;
        Some(CorrelationHeaderPlan::capture_checked(
            CorrelationInput::Path {
                path: matrix,
                admitted_bytes: Some(admitted.bytes()),
            },
            fence,
        )?)
    } else {
        None
    };
    let samplesheet = paths.samplesheet_path();
    let metadata_bytes = fs::metadata(&samplesheet)?.len();
    let runs = db.list_active_runs_for_progress()?;
    let identities = runs.iter().try_fold(0_u64, |total, run| {
        let identity = rnaa_storage::cohorts::BiologicalSample::for_run(run)?;
        total
            .checked_add(run.run_accession.len() as u64)
            .and_then(|v| v.checked_add(identity.id.len() as u64))
            .context("design identity estimate overflow")
    })?;
    let n = (runs.len() as u64).max(
        external_header
            .as_ref()
            .map_or(0, CorrelationHeaderPlan::sample_count),
    );
    let allowance = metadata_bytes
        .checked_add(identities)
        .context("design metadata estimate overflow")?;
    let mut memory = allowance
        .checked_mul(64)
        .and_then(|v| {
            n.checked_mul(n)
                .and_then(|cells| cells.checked_mul(128))
                .and_then(|design| v.checked_add(design))
        })
        .context("design memory estimate overflow")?;
    let mut scratch_disk = allowance
        .checked_mul(16)
        .context("design scratch estimate overflow")?;
    let external = if let Some(header) = external_header {
        let metadata =
            MetadataInputPlan::capture_checked(&samplesheet, Some(metadata_bytes), fence)?;
        let catalog_work =
            metadata_memory.saturating_sub(GenerationMetadataPlan::PROCESS_MEMORY_BYTES);
        let filtered_memory = metadata
            .memory_bytes()
            .checked_add(catalog_work)
            .context("external design metadata estimate overflow")?;
        let filtered_output = metadata
            .output_bytes()
            .checked_add(scratch_disk)
            .context("external design filtered output estimate overflow")?;
        // The body is only hashed. Model validation reads sample labels and
        // metadata, and checks native expansion against this same claim.
        memory = memory
            .checked_add(filtered_memory)
            .and_then(|n| n.checked_add(header.memory_bytes().checked_mul(2)?))
            .context("external design memory estimate overflow")?;
        scratch_disk = scratch_disk
            .checked_add(filtered_output)
            .context("external design scratch estimate overflow")?;
        Some(ExternalInputs {
            header,
            metadata,
            model_memory: memory,
            filtered_memory,
            filtered_output,
        })
    } else {
        None
    };
    Ok(DesignEstimate {
        memory,
        scratch_disk,
        external,
        samplesheet_bytes: metadata_bytes,
    })
}

/// Heads whose current inputs are checked: the selected ones, plus the DE
/// producer when a correlation is checked without its matrix being selected.
fn validation_heads(
    db: &Database,
    config: &ProjectConfig,
    request: &Request<'_>,
    heads: &[GenerationHead],
    fence: &Fence<'_>,
    verify_payloads: bool,
) -> Result<(Vec<GenerationHead>, Option<u64>)> {
    let mut validation_heads = heads.to_vec();
    let mut matrix_bytes = None;
    if request.validation == Validation::Current
        && config.corr.matrix.is_none()
        && heads
            .iter()
            .any(|head| head.output_group == OutputGroup::Corr)
        && !heads
            .iter()
            .any(|head| head.output_group == OutputGroup::De)
    {
        let (de, outputs) = project_outputs(db, OutputGroup::De, fence, verify_payloads)?
            .context("current request verification requires a selected DE matrix")?;
        matrix_bytes = largest_validation_matrix(&outputs);
        validation_heads.push(de);
    }
    Ok((validation_heads, matrix_bytes))
}

fn survey_proof(
    db: &Database,
    request: &Request<'_>,
    selected: &SelectedArtifacts,
) -> Result<Option<survey::SurveyProof>> {
    if !matches!(request.mode, Mode::Survey { .. }) {
        return Ok(None);
    }
    let de = selected
        .heads
        .iter()
        .find(|head| head.output_group == OutputGroup::De)
        .context("survey requires a selected analysis generation")?;
    let corr = selected
        .heads
        .iter()
        .find(|head| head.output_group == OutputGroup::Corr)
        .context("survey requires a selected correlation generation")?;
    if !selected
        .files
        .iter()
        .any(|file| !file.is_provenance() && file.source.kind == "DE_TABLE")
    {
        return Err(Condition::InvalidInput
            .with_message("survey requires differential-expression results; run deseq2 first"));
    }
    Ok(Some(survey::compatibility(db, de, corr, selected)?))
}

/// A correlation check can inspect a complete upstream transform even when
/// the selected export contains only a small correlation matrix.
fn largest_validation_matrix(outputs: &[ManifestArtifact]) -> Option<u64> {
    outputs
        .iter()
        .filter(|input| {
            matches!(input.kind.as_str(), "VST" | "ADJUSTED_MATRIX")
                && rnaa_stages::matrix_io::is_hdf5(Path::new(&input.path))
        })
        .map(|input| input.bytes)
        .max()
}

/// The summary keeps TSV record buffers and identifier sets.
fn matrix_summary_memory(projection: &MatrixProjection) -> Result<u64> {
    let shape = projection.shape;
    let rows = u128::from(shape.rows);
    let columns = u128::from(shape.columns);
    let row_labels = u128::from(shape.row_id_bytes);
    let column_labels = u128::from(shape.column_id_bytes);
    // The projection cap includes the worst numeric width for every row.
    // Add the longest quoted identifier independently of average label size.
    let row_bytes = u128::from(projection.output_bytes / shape.rows.max(1))
        + u128::from(shape.max_row_id_bytes) * 2;
    let header_bytes = column_labels * 2 + columns + 16;
    // Retain the header, current record, parser scratch and field offsets.
    let records = row_bytes.max(header_bytes) * 8 + (columns + 1) * 128 + 64 * 1024;
    let identifiers = (rows + columns) * 128 + (row_labels + column_labels) * 4;
    u64::try_from(records + identifiers).context("survey matrix memory estimate overflow")
}

/// The survey summary's byte limit; adds its memory and disk to the claims.
fn survey_summary(
    files: &[Selected],
    matrix_memory: u64,
    memory: &mut u64,
    disk: &mut u64,
) -> Result<u64> {
    let metadata = files
        .iter()
        .find(|file| {
            !file.is_provenance()
                && file.source.kind == "SAMPLESHEET"
                && Path::new(&file.source.path)
                    .file_name()
                    .is_some_and(|name| name == "sample_metadata.tsv")
        })
        .context("survey requires frozen sample metadata")?
        .source
        .bytes;
    *memory = (*memory)
        .checked_add(matrix_memory)
        .context("survey memory estimate overflow")?
        .checked_add(
            metadata
                .checked_mul(64)
                .context("survey metadata estimate overflow")?,
        )
        .context("survey memory estimate overflow")?;
    let limit = metadata
        .checked_mul(32)
        .and_then(|v| v.checked_add(64 * 1024))
        .context("survey summary estimate overflow")?;
    *disk = (*disk)
        .checked_add(limit)
        .context("survey disk estimate overflow")?;
    Ok(limit)
}

/// Disk claims for project scratch and the exported files.
fn disks(paths: &ProjectPaths, scratch_disk: u64, disk: u64) -> Vec<DiskRequest> {
    let disks = vec![
        DiskRequest::new(paths.root.clone(), scratch_disk),
        DiskRequest::new(paths.exports_dir.clone(), disk),
    ];
    disks.into_iter().filter(|disk| disk.bytes > 0).collect()
}
