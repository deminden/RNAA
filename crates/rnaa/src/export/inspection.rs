//! Inspect selected generations and plan resource claims without retaining state while waiting.
mod validation;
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
use validation::*;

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

/// Disk claims for project scratch and the exported files.
fn disks(paths: &ProjectPaths, scratch_disk: u64, disk: u64) -> Vec<DiskRequest> {
    let disks = vec![
        DiskRequest::new(paths.root.clone(), scratch_disk),
        DiskRequest::new(paths.exports_dir.clone(), disk),
    ];
    disks.into_iter().filter(|disk| disk.bytes > 0).collect()
}
