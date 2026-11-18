//! Inspect selected generations and plan resource claims without retaining state while waiting.
use super::{MIB, Mode, Request, admission, cohort, survey};
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ManifestArtifact, ProjectConfig, ProjectPaths,
    generations::representations::{RepresentationReadPlan, RepresentationReadSession},
    generations::{GenerationHead, OutputGroup},
    resources::{DiskRequest, ResourceRequest},
};
use sha2::{Digest, Sha256};
use std::{
    collections::BTreeMap,
    fs,
    io::Write,
    path::{Path, PathBuf},
};

pub(super) struct Plan {
    pub heads: Vec<GenerationHead>,
    pub validation_heads: Vec<GenerationHead>,
    pub files: Vec<(GenerationHead, ManifestArtifact, bool)>,
    pub representations: BTreeMap<String, RepresentationReadPlan>,
    pub cohort_guard: Option<cohort::Guard>,
    pub admission_guard: Option<admission::Guard>,
    pub survey_proof: Option<survey::SurveyProof>,
    pub manifest_limit: u64,
    pub summary_limit: Option<u64>,
    pub external_matrix_bytes: Option<u64>,
    pub samplesheet_bytes: Option<u64>,
    pub resources: ResourceRequest,
}
impl Plan {
    pub fn fingerprint(&self) -> Result<Vec<u8>> {
        struct HashWriter(Sha256);
        impl Write for HashWriter {
            fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
                self.0.update(bytes);
                Ok(bytes.len())
            }
            fn flush(&mut self) -> std::io::Result<()> {
                Ok(())
            }
        }
        let mut writer = HashWriter(Sha256::new());
        serde_json::to_writer(
            &mut writer,
            &(
                &self.heads,
                &self.validation_heads,
                &self.files,
                &self.representations,
            ),
        )?;
        Ok(writer.0.finalize().to_vec())
    }
}

pub(super) fn capture(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    request: &Request<'_>,
    metadata_memory: u64,
    reader: Option<&RepresentationReadSession>,
) -> Result<Plan> {
    let (heads, files) = select(db, request)?;
    let validation_heads = validation_heads(db, config, request, &heads)?;
    let cohort_guard = if request.require_current_cohort {
        Some(cohort::Guard::capture(
            paths,
            db,
            config,
            &validation_heads,
        )?)
    } else {
        None
    };
    let admission_guard = if request.require_current_admission {
        Some(admission::Guard::capture(db, config, &validation_heads)?)
    } else {
        None
    };
    let survey_proof = survey_proof(db, request, &heads, &files)?;
    // A single TSV record can span the entire source. Field-offset vectors can
    // exceed the input size substantially when a record has many tiny fields.
    // Disk output has a separate fourfold escaping allowance.
    let largest = files
        .iter()
        .map(|(_, file, _)| file.bytes)
        .max()
        .unwrap_or(0);
    let mut memory = largest
        .checked_mul(32)
        .and_then(|v| v.checked_add(metadata_memory))
        .and_then(|v| {
            (files.len() as u64)
                .checked_mul(64 * 1024)
                .and_then(|metadata| v.checked_add(metadata))
        })
        .context("export memory estimate overflow")?;
    // Each table has its own write cap. Reserve a separate, enforced budget for
    // the final manifest so it cannot consume space promised to those tables.
    let (representations, decoding_memory, decoding_disks) =
        plan_representations(db, &files, reader)?;
    memory = memory
        .checked_add(decoding_memory)
        .context("export decoder memory estimate overflow")?;
    let (manifest_limit, mut disk) = output_disk(&files, &representations)?;
    let hdf_scratch = hdf_scratch(
        db,
        config,
        request,
        &validation_heads,
        &files,
        metadata_memory,
        &mut memory,
    )?;
    if hdf_scratch > 0 {
        memory = memory
            .checked_add(64 * MIB)
            .context("HDF5 export memory estimate overflow")?;
    }
    let design = if request.require_current_design {
        Some(design_estimate(paths, db, config, &validation_heads)?)
    } else {
        None
    };
    let scratch_disk = 4 * MIB + design.as_ref().map_or(0, |d| d.scratch_disk);
    if let Some(design) = &design {
        memory = memory
            .checked_add(design.memory)
            .context("design memory estimate overflow")?;
    }
    let external_matrix_bytes = design.as_ref().and_then(|d| d.external_matrix_bytes);
    let samplesheet_bytes = design.as_ref().map(|d| d.samplesheet_bytes);
    let summary_limit = if matches!(request.mode, Mode::Survey { .. }) {
        Some(survey_summary(&files, largest, &mut memory, &mut disk)?)
    } else {
        None
    };
    let disks = disks(paths, scratch_disk, disk, hdf_scratch, decoding_disks);
    memory = memory
        .checked_add(super::JOB_QUERY_MEMORY)
        .context("export job-query memory estimate overflow")?;
    Ok(Plan {
        heads,
        validation_heads,
        files,
        representations,
        cohort_guard,
        admission_guard,
        survey_proof,
        manifest_limit,
        summary_limit,
        external_matrix_bytes,
        samplesheet_bytes,
        resources: ResourceRequest {
            cpu_threads: 1,
            memory_bytes: memory,
            disks,
        },
    })
}

pub(super) type Selected = (GenerationHead, ManifestArtifact, bool);

/// Verified generation heads of the selected groups and their exportable
/// tables (`false`) and provenance manifests (`true`).
fn select(db: &Database, request: &Request<'_>) -> Result<(Vec<GenerationHead>, Vec<Selected>)> {
    let mut heads: Vec<GenerationHead> = Vec::new();
    let mut files = Vec::new();
    for group in request.selection.groups() {
        let selected_heads = if *group == OutputGroup::Quant {
            db.generation_heads_for_group(OutputGroup::Quant)?
        } else {
            db.generation_head(*group, db.project_id())?
                .into_iter()
                .collect()
        };
        for head in selected_heads {
            if !db.verify_generation_head(&head)? {
                bail!("selected {} generation failed verification", group.as_str());
            }
            let outputs = db.generation_output_artifacts(&head)?;
            let selected: Vec<_> = outputs
                .iter()
                .filter(|item| {
                    request.selection.includes(&item.kind)
                        && (item.path.ends_with(".tsv")
                            || item.kind == "ABUNDANCE_H5"
                            || rnaa_stages::analysis_tables::is_hdf5(item))
                })
                // Historical native HDF5 did not contain TPM. Its sealed TSV is the
                // authoritative exchange contract, never silently reconstructed.
                .filter(|item| {
                    item.kind != "ABUNDANCE_H5"
                        || !outputs.iter().any(|output| output.kind == "ABUNDANCE_TSV")
                })
                .cloned()
                .collect();
            if selected.is_empty() {
                continue;
            }
            for file in selected {
                files.push((head.clone(), file, false));
            }
            let provenance: Vec<_> = outputs
                .into_iter()
                .filter(|item| item.kind == "MANIFEST" && item.path.ends_with(".json"))
                .collect();
            if provenance.is_empty() {
                bail!(
                    "selected {} generation has no registered provenance manifest",
                    group.as_str()
                );
            }
            for file in provenance {
                files.push((head.clone(), file, true));
            }
            heads.push(head);
        }
    }
    if heads.is_empty() {
        bail!("no sealed outputs match the requested export");
    }
    Ok((heads, files))
}

type DecodingDisks = BTreeMap<PathBuf, u64>;

/// Converted representations to read instead of originals, with the largest
/// decoder memory and per-destination disk footprint (decodes are sequential).
fn plan_representations(
    db: &Database,
    files: &[Selected],
    reader: Option<&RepresentationReadSession>,
) -> Result<(BTreeMap<String, RepresentationReadPlan>, u64, DecodingDisks)> {
    let mut representations = BTreeMap::new();
    let mut decoding_memory = 0;
    let mut decoding_disks: BTreeMap<PathBuf, u64> = BTreeMap::new();
    if let Some(reader) = reader {
        for (head, file, provenance) in files {
            if *provenance {
                continue;
            }
            if let Some(choice) =
                reader.plan_selection(&head.generation_id, file, &|| db.check_job())?
            {
                let request = rnaa_stages::format_conversion::projection::request(&choice)?;
                decoding_memory = decoding_memory.max(request.memory_bytes);
                // Destinations inside one decode are simultaneous. Different
                // files are decoded sequentially, so their footprints use max.
                let mut phase: BTreeMap<PathBuf, u64> = BTreeMap::new();
                for disk in request.disks {
                    let bytes = phase.entry(disk.path).or_default();
                    *bytes = bytes
                        .checked_add(disk.bytes)
                        .context("representation decoder disk size overflow")?;
                }
                for (path, bytes) in phase {
                    let total = decoding_disks.entry(path).or_default();
                    *total = (*total).max(bytes);
                }
                representations.insert(file.path.clone(), choice);
            }
        }
    }
    Ok((representations, decoding_memory, decoding_disks))
}

/// Extra resources for checking recorded designs against current metadata.
struct DesignEstimate {
    memory: u64,
    scratch_disk: u64,
    external_matrix_bytes: Option<u64>,
    samplesheet_bytes: u64,
}

fn design_estimate(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    validation_heads: &[GenerationHead],
) -> Result<DesignEstimate> {
    let mut memory = 0_u64;
    let mut scratch_disk = 0_u64;
    let mut external_matrix_bytes = None;
    if validation_heads
        .iter()
        .any(|head| head.output_group == OutputGroup::Corr)
        && let Some(matrix) = &config.corr.matrix
    {
        let metadata = fs::metadata(matrix)
            .with_context(|| format!("cannot inspect external matrix {}", matrix.display()))?;
        if !metadata.is_file() {
            bail!(
                "external matrix is not a regular file: {}",
                matrix.display()
            );
        }
        let matrix_bytes = metadata.len();
        external_matrix_bytes = Some(matrix_bytes);
        memory = memory
            .checked_add(
                matrix_bytes
                    .checked_mul(32)
                    .context("external matrix memory estimate overflow")?,
            )
            .context("external matrix memory estimate overflow")?;
    }
    let metadata_bytes = fs::metadata(paths.samplesheet_path())?.len();
    let runs = db.list_active_runs()?;
    let identities = runs.iter().try_fold(0_u64, |total, run| {
        let identity = rnaa_core::cohorts::BiologicalSample::for_run(run)?;
        total
            .checked_add(run.run_accession.len() as u64)
            .and_then(|v| v.checked_add(identity.id.len() as u64))
            .context("design identity estimate overflow")
    })?;
    let n = runs.len() as u64;
    let allowance = metadata_bytes
        .checked_add(identities)
        .context("design metadata estimate overflow")?;
    memory = memory
        .checked_add(
            allowance
                .checked_mul(64)
                .context("design memory estimate overflow")?,
        )
        .and_then(|v| {
            n.checked_mul(n)
                .and_then(|cells| cells.checked_mul(128))
                .and_then(|design| v.checked_add(design))
        })
        .context("design memory estimate overflow")?;
    scratch_disk = scratch_disk
        .checked_add(
            allowance
                .checked_mul(16)
                .context("design scratch estimate overflow")?,
        )
        .context("design scratch estimate overflow")?;
    Ok(DesignEstimate {
        memory,
        scratch_disk,
        external_matrix_bytes,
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
) -> Result<Vec<GenerationHead>> {
    let mut validation_heads = heads.to_vec();
    if request.require_current
        && config.corr.matrix.is_none()
        && heads
            .iter()
            .any(|head| head.output_group == OutputGroup::Corr)
        && !heads
            .iter()
            .any(|head| head.output_group == OutputGroup::De)
    {
        let de = db
            .generation_head(OutputGroup::De, db.project_id())?
            .context("current request verification requires a selected DE matrix")?;
        if !db.verify_generation_head(&de)? {
            bail!("selected DE generation failed verification");
        }
        validation_heads.push(de);
    }
    Ok(validation_heads)
}

fn survey_proof(
    db: &Database,
    request: &Request<'_>,
    heads: &[GenerationHead],
    files: &[Selected],
) -> Result<Option<survey::SurveyProof>> {
    if !matches!(request.mode, Mode::Survey { .. }) {
        return Ok(None);
    }
    let de = heads
        .iter()
        .find(|head| head.output_group == OutputGroup::De)
        .context("survey requires a selected analysis generation")?;
    let corr = heads
        .iter()
        .find(|head| head.output_group == OutputGroup::Corr)
        .context("survey requires a selected correlation generation")?;
    if !files
        .iter()
        .any(|(_, file, provenance)| !provenance && file.kind == "DE_TABLE")
    {
        bail!("survey requires differential-expression results; run deseq2 first");
    }
    Ok(Some(survey::compatibility(db, de, corr, files)?))
}

/// The manifest's byte limit and the export directory's disk claim.
fn output_disk(
    files: &[Selected],
    representations: &BTreeMap<String, RepresentationReadPlan>,
) -> Result<(u64, u64)> {
    let output_count = files
        .iter()
        .map(|(_, file, provenance)| {
            if !provenance && rnaa_stages::analysis_tables::annotated_projection(file) {
                2_u64
            } else {
                1
            }
        })
        .sum::<u64>();
    let manifest_limit = output_count
        .checked_mul(if representations.is_empty() {
            64 * 1024
        } else {
            128 * 1024
        })
        .and_then(|v| v.checked_add(4 * MIB))
        .context("export manifest estimate overflow")?;
    let disk = files.iter().try_fold(manifest_limit, |sum, (_, file, _)| {
        sum.checked_add(
            super::publication::planned_output_limit(file, representations.get(&file.path))?
                .checked_mul(
                    if rnaa_stages::analysis_tables::annotated_projection(file) {
                        2
                    } else {
                        1
                    },
                )
                .context("export projection size overflow")?,
        )
        .context("export disk estimate overflow")
    })?;
    Ok((manifest_limit, disk))
}

/// The largest HDF5 file read (exported, or inspected for current-design
/// checks), raising `memory` for validation reads.
fn hdf_scratch(
    db: &Database,
    config: &ProjectConfig,
    request: &Request<'_>,
    validation_heads: &[GenerationHead],
    files: &[Selected],
    metadata_memory: u64,
    memory: &mut u64,
) -> Result<u64> {
    let mut hdf_scratch = files
        .iter()
        .filter(|(_, file, _)| {
            file.kind == "ABUNDANCE_H5" || rnaa_stages::analysis_tables::is_hdf5(file)
        })
        .map(|(_, file, _)| file.bytes)
        .max()
        .unwrap_or(0);
    // Current-request validation can inspect a complete upstream transform even
    // when only a small selected correlation matrix is exported.
    if request.require_current_design {
        for head in validation_heads {
            for input in db.generation_output_artifacts(head)? {
                if matches!(input.kind.as_str(), "VST" | "ADJUSTED_MATRIX")
                    && rnaa_stages::matrix_io::is_hdf5(Path::new(&input.path))
                {
                    hdf_scratch = hdf_scratch.max(input.bytes);
                    *memory = (*memory).max(
                        metadata_memory
                            .checked_add(input.bytes / 64)
                            .context("HDF5 validation memory estimate overflow")?,
                    );
                }
            }
        }
        if let Some(matrix) = &config.corr.matrix
            && rnaa_stages::matrix_io::is_hdf5(matrix)
        {
            hdf_scratch = hdf_scratch.max(fs::metadata(matrix)?.len());
        }
    }
    Ok(hdf_scratch)
}

/// The survey summary's byte limit; adds its memory and disk to the claims.
fn survey_summary(
    files: &[Selected],
    largest: u64,
    memory: &mut u64,
    disk: &mut u64,
) -> Result<u64> {
    let metadata = files
        .iter()
        .find(|(_, file, provenance)| {
            !provenance
                && file.kind == "SAMPLESHEET"
                && Path::new(&file.path)
                    .file_name()
                    .is_some_and(|name| name == "sample_metadata.tsv")
        })
        .context("survey requires frozen sample metadata")?
        .1
        .bytes;
    *memory = (*memory)
        .checked_add(
            largest
                .checked_mul(32)
                .context("survey matrix estimate overflow")?,
        )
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

/// Disk claims: project scratch, the export itself, HDF5 scratch and decoders.
fn disks(
    paths: &ProjectPaths,
    scratch_disk: u64,
    disk: u64,
    hdf_scratch: u64,
    decoding_disks: DecodingDisks,
) -> Vec<DiskRequest> {
    let mut disks = vec![
        DiskRequest {
            path: paths.root.clone(),
            bytes: scratch_disk,
        },
        DiskRequest {
            path: paths.exports_dir.clone(),
            bytes: disk,
        },
        DiskRequest {
            path: std::env::temp_dir(),
            bytes: hdf_scratch,
        },
    ];
    disks.extend(
        decoding_disks
            .into_iter()
            .map(|(path, bytes)| DiskRequest { path, bytes }),
    );
    disks.into_iter().filter(|disk| disk.bytes > 0).collect()
}
