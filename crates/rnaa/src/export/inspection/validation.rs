//! Memory and evidence for checking matrices and designs before an export.
use super::*;

/// Extra resources for checking recorded designs against current metadata.
pub(super) struct DesignEstimate {
    pub(super) memory: u64,
    pub(super) scratch_disk: u64,
    pub(super) external: Option<ExternalInputs>,
    pub(super) samplesheet_bytes: u64,
}

pub(super) fn design_estimate(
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
pub(super) fn validation_heads(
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

pub(super) fn survey_proof(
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
pub(super) fn largest_validation_matrix(outputs: &[ManifestArtifact]) -> Option<u64> {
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
pub(super) fn matrix_summary_memory(projection: &MatrixProjection) -> Result<u64> {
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
pub(super) fn survey_summary(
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
