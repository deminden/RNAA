//! Current extraction identity, including count-backed pruned outputs/archives.
use super::*;
use crate::download;
use anyhow::bail;
use rnaa_storage::{
    Database, ProjectConfig,
    config::DownloadPreference,
    error::Condition,
    generations::{
        GenerationHead, GenerationInputBinding, GenerationMetadataPlan, GenerationStorePin,
        OutputGroup,
    },
    resources::{ExecutionResources, ReservationOwner},
};
use std::sync::Arc;
mod validation;
pub use validation::ExtractionValidation;

/// Accept a single SRA payload and its optional manifest records.
pub(super) fn archive_output(files: &[ManifestArtifact]) -> Option<&ManifestArtifact> {
    let mut archive = None;
    for file in files {
        match file.kind.as_str() {
            "SRA" if archive.is_none() => archive = Some(file),
            "MANIFEST" => {}
            _ => return None,
        }
    }
    archive
}

/// Select the archive and its producer from one catalog snapshot. Callers
/// verify the payload separately under their own resource and job fences.
pub fn selected_archive(
    db: &Database,
    run: &RunRecord,
    config: &ProjectConfig,
) -> Result<Option<(GenerationHead, ManifestArtifact)>> {
    let Some((head, files)) =
        db.selected_generation_outputs(OutputGroup::Download, &run.run_accession)?
    else {
        return Ok(None);
    };
    if head.request_sha256 != download::source_request_digest(run, config.download.prefer)? {
        return Ok(None);
    }
    Ok(archive_output(&files).map(|file| (head, file.clone())))
}

pub(super) fn download_is_current(
    db: &Database,
    run: &RunRecord,
    expected: DownloadPreference,
    current: DownloadPreference,
    download: &GenerationHead,
) -> Result<bool> {
    let Some(latest) = db.get_run_for_ingest(&run.run_accession)? else {
        return Ok(false);
    };
    Ok(latest.project_id == db.project_id()
        && latest.project_id == run.project_id
        && latest.library_layout == run.library_layout
        && current == expected
        && download.request_sha256 == download::source_request_digest(&latest, current)?
        && db
            .generation_head(OutputGroup::Download, &run.run_accession)?
            .as_ref()
            == Some(download))
}

pub struct ExtractionSource {
    outputs: Vec<ManifestArtifact>,
    download: GenerationHead,
    extract: GenerationHead,
    binding: Option<GenerationInputBinding>,
    streamed: bool,
    /// Absent for a FASTQ file with joined mates, which RNAA splits itself.
    tool: Option<ManifestArtifact>,
    executable: String,
    registered: Vec<ManifestArtifact>,
    inspection_memory: u64,
    resources: ExecutionResources,
    limits: rnaa_storage::generations::GenerationInspectionLimits,
    _pin: Arc<GenerationStorePin>,
    // Return decoded witnesses before returning their allowance.
    _metadata: ResourceReservation,
}
impl ExtractionSource {
    pub fn outputs(&self) -> &[ManifestArtifact] {
        &self.outputs
    }

    /// The reads were handed to trimming and never stored.
    pub fn streamed(&self) -> bool {
        self.streamed
    }

    pub fn head(&self) -> &GenerationHead {
        &self.extract
    }

    /// Missing tools and stale producers are unavailable sources. An owned
    /// extraction attempt reports the actionable error; other ready runs can run.
    pub fn capture(db: &Database, run: &RunRecord, config: &ProjectConfig) -> Result<Option<Self>> {
        let fence = db.job_fence();
        let (resources, plan, metadata) = admit_source_metadata(db, run, config, &fence)?;
        let db = db.with_inspection_limits(plan.limits)?;
        let cpu = resources.reserve("verify", ResourceRequest::compute(1, 0), &fence)?;
        let pin = GenerationStorePin::acquire(db.path(), &fence)?;
        let Some(download) = db.selected_generation(OutputGroup::Download, &run.run_accession)?
        else {
            return Ok(None);
        };
        let Some(selected) = db.selected_generation(OutputGroup::Extract, &run.run_accession)?
        else {
            return Ok(None);
        };
        if download.head().request_sha256
            != download::source_request_digest(run, config.download.prefer)?
        {
            return Ok(None);
        }
        let Some(inputs) = download.verified_output_artifacts(&db, &fence)? else {
            return Ok(None);
        };
        let (download, _) = download.into_head_and_binding();
        let Some(archive) = archive_output(&inputs) else {
            return Ok(None);
        };
        if selected.inputs() != std::slice::from_ref(archive) {
            return Ok(None);
        }
        let options = XsraOptions::from_config(&config.extract)?;
        let tool = if download::joined_fastq_selected(run, config.download.prefer) {
            None
        } else {
            let Ok(tool) = options.snapshot_tool(&fence) else {
                fence.check_now()?;
                return Ok(None);
            };
            Some(tool)
        };
        let request = scientific_request(run, archive, tool.as_ref(), &options);
        let digest = &selected.head().request_sha256;
        if request.digest()? != *digest || db.scientific_request(digest)?.is_none() {
            return Ok(None);
        }
        let Some(files) = selected.verified_output_artifacts(&db, &fence)? else {
            return Ok(None);
        };
        let streamed = selected.is_streamed();
        let (extract, binding) = selected.into_head_and_binding();
        if let Some(binding) = &binding {
            db.verify_input_binding(binding, &fence)?;
        }
        let Some(outputs) = read_outputs(files, run.library_layout) else {
            return Ok(None);
        };
        let registered = registered(&db, &run.run_accession)?;
        if registered.iter().any(|file| !outputs.contains(file)) {
            return Ok(None);
        }
        let mut observed = Self {
            outputs,
            download,
            extract,
            binding,
            streamed,
            tool,
            executable: config.extract.executable.clone(),
            registered,
            inspection_memory: plan.memory_bytes,
            resources: resources.clone(),
            limits: plan.limits,
            _pin: pin,
            _metadata: metadata,
        };
        observed.verify_catalog(&db, run, config)?;
        let resident = crate::payload_publication::control_bytes(
            &(
                &observed.outputs,
                &observed.download,
                &observed.extract,
                &observed.binding,
                &observed.tool,
                &observed.executable,
                &observed.registered,
            ),
            64 * 1024,
            &fence,
        )?;
        if resident > plan.memory_bytes {
            bail!("extraction source witnesses exceed the admitted metadata envelope");
        }
        drop(cpu);
        if observed
            ._metadata
            .try_resize(ResourceRequest::compute(0, resident))?
            .is_some()
        {
            bail!("cannot retain extraction source within the current shared capacity");
        }
        Ok(Some(observed))
    }

    fn verify_catalog(&self, db: &Database, run: &RunRecord, config: &ProjectConfig) -> Result<()> {
        let current: ProjectConfig = db.catalog_config()?;
        if current.extract.executable != self.executable
            || config.extract.executable != self.executable
            || !download_is_current(
                db,
                run,
                config.download.prefer,
                current.download.prefer,
                &self.download,
            )?
            || db
                .selected_generation(OutputGroup::Extract, &run.run_accession)?
                .is_none_or(|selected| {
                    let (head, binding) = selected.into_head_and_binding();
                    head != self.extract || binding != self.binding
                })
            || registered(db, &run.run_accession)? != self.registered
        {
            return Err(Condition::InputChanged.with_message(
                "current extraction producer, source selection or tool setting changed",
            ));
        }
        Ok(())
    }
}

fn admit_source_metadata(
    db: &Database,
    run: &RunRecord,
    config: &ProjectConfig,
    fence: &Fence<'_>,
) -> Result<(
    ExecutionResources,
    GenerationMetadataPlan,
    ResourceReservation,
)> {
    let root = db.canonical_project_root()?;
    let paths = ProjectPaths::new(&root);
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner::new(
            root.clone(),
            "extract-source",
            format!("source-observation-{}", std::process::id()),
            Some(&run.run_accession),
        ),
    )?;
    let inspect = resources.reserve(
        "inspection",
        ResourceRequest::compute(1, 64 * 1024 * 1024),
        fence,
    )?;
    let plan = db
        .extraction_metadata_plan(&run.run_accession, None)?
        .with_additional_metadata(64 * 1024)?
        .with_config_file(&paths.config_path)?;
    drop(inspect);
    let metadata = resources.reserve(
        "metadata",
        ResourceRequest::compute(0, plan.memory_bytes),
        fence,
    )?;
    Ok((resources, plan, metadata))
}

/// A producer has one manifest and exactly one complete read group.
pub(super) fn sealed_read_count<'a>(
    roles: impl Iterator<Item = &'a str> + Clone,
    layout: LibraryLayout,
) -> Option<usize> {
    let count = layout.raw_fastq_roles().len();
    let reads = roles
        .clone()
        .filter(|role| *role != ArtifactKind::Manifest.as_str());
    (roles.count() == count + 1
        && reads.clone().count() == count
        && ArtifactKind::raw_fastq_layout(reads) == Some(layout.of_reads()))
    .then_some(count)
}

fn read_outputs(
    mut files: Vec<ManifestArtifact>,
    layout: LibraryLayout,
) -> Option<Vec<ManifestArtifact>> {
    sealed_read_count(files.iter().map(|file| file.kind.as_str()), layout)?;
    files.retain(ManifestArtifact::is_raw_fastq);
    files.sort_unstable_by(|a, b| a.kind.cmp(&b.kind));
    Some(files)
}

fn registered(db: &Database, run: &str) -> Result<Vec<ManifestArtifact>> {
    Ok(db
        .run_artifacts_by_kind([run], &ArtifactKind::RAW_FASTQS)?
        .into_iter()
        .map(ManifestArtifact::from)
        .collect())
}
