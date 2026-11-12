//! Current extraction identity, including count-backed pruned outputs/archives.
use super::*;
use crate::download::ReqwestDownloader;
use rnaa_core::{
    Database, ProjectConfig,
    generations::{GenerationHead, GenerationInputBinding, GenerationStorePin, OutputGroup},
    resources::ReservationOwner,
};
use std::sync::Arc;

pub struct ExtractionSource {
    outputs: Vec<ManifestArtifact>,
    download: GenerationHead,
    extract: GenerationHead,
    binding: Option<GenerationInputBinding>,
    tool: ManifestArtifact,
    executable: String,
    registered: Vec<ManifestArtifact>,
    inspection_memory: u64,
    resources: ExecutionResources,
    limits: rnaa_core::generations::GenerationInspectionLimits,
    _pin: Arc<GenerationStorePin>,
    // Return decoded witnesses before returning their allowance.
    _metadata: ResourceReservation,
}
impl ExtractionSource {
    pub fn outputs(&self) -> &[ManifestArtifact] {
        &self.outputs
    }

    /// Missing tools and stale producers are unavailable sources. An owned
    /// extraction attempt reports the actionable error; other ready runs can run.
    pub fn capture(db: &Database, run: &RunRecord, config: &ProjectConfig) -> Result<Option<Self>> {
        let root = fs::canonicalize(db.path().parent().context("project has no root")?)?;
        let paths = ProjectPaths::new(&root);
        let resources = ExecutionResources::open(
            &config.resources,
            ReservationOwner {
                project_root: root.clone(),
                attempt_id: format!("source-observation-{}", std::process::id()),
                stage: "extract-source".into(),
                run_accession: Some(run.run_accession.clone()),
            },
        )?;
        let inspect = resources.reserve(
            "inspection",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: 64 * 1024 * 1024,
                ..Default::default()
            },
            &|| db.check_job(),
        )?;
        let plan = db
            .run_generation_metadata_plan(&run.run_accession)?
            .with_additional_metadata(64 * 1024)?
            .with_config_file(&paths.config_path)?;
        drop(inspect);
        let metadata = resources.reserve(
            "metadata",
            ResourceRequest {
                memory_bytes: plan.memory_bytes,
                ..Default::default()
            },
            &|| db.check_job(),
        )?;
        let db = db.with_inspection_limits(plan.limits)?;
        let _cpu = resources.reserve(
            "verify",
            ResourceRequest {
                cpu_threads: 1,
                ..Default::default()
            },
            &|| db.check_job(),
        )?;
        let pin = GenerationStorePin::acquire(db.path(), "extraction source")?;
        let Some(download) = db.generation_head(OutputGroup::Download, &run.run_accession)? else {
            return Ok(None);
        };
        let Some(extract) = db.generation_head(OutputGroup::Extract, &run.run_accession)? else {
            return Ok(None);
        };
        if !db.verify_generation_head(&download)?
            || !db.verify_generation_head(&extract)?
            || !crate::quant::source_binding_current(&db, run, config)?
        {
            return Ok(None);
        }
        let inputs = db.generation_output_artifacts(&download)?;
        let archives = inputs
            .iter()
            .filter(|file| file.kind == "SRA")
            .collect::<Vec<_>>();
        if archives.len() != 1
            || inputs
                .iter()
                .any(|file| !matches!(file.kind.as_str(), "SRA" | "MANIFEST"))
        {
            return Ok(None);
        }
        let archive = archives[0];
        if db
            .generation_inputs(OutputGroup::Extract, &run.run_accession)?
            .as_deref()
            != Some(std::slice::from_ref(archive))
        {
            return Ok(None);
        }
        let options = XsraOptions::from_config(&config.extract)?;
        let Ok(executable) = options.executable_path() else {
            return Ok(None);
        };
        let Ok(size) = fs::metadata(&executable).map(|meta| meta.len()) else {
            return Ok(None);
        };
        if size == 0 || size > 256 * 1024 * 1024 {
            return Ok(None);
        }
        let tool =
            match ManifestArtifact::snapshot_exact_checked("EXTRACTOR", &executable, size, &|| {
                db.check_job()
            }) {
                Ok(tool) => tool,
                Err(_) => {
                    db.check_job()?;
                    return Ok(None);
                }
            };
        let request = scientific_request(run, archive, &tool);
        if request.digest()? != extract.request_sha256
            || db.scientific_request(&extract.request_sha256)?.is_none()
        {
            return Ok(None);
        }
        let binding = db.generation_input_binding(OutputGroup::Extract, &run.run_accession)?;
        if let Some(binding) = &binding {
            db.verify_input_binding(binding)?;
        }
        let files = db.generation_output_artifacts(&extract)?;
        let Some(outputs) = read_outputs(&files, run.library_layout) else {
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
        let resident = rnaa_core::util::json_size_checked(
            &(
                &observed.outputs,
                &observed.download,
                &observed.extract,
                &observed.binding,
                &observed.tool,
                &observed.executable,
                &observed.registered,
            ),
            &|| db.check_job(),
        )?
        .checked_mul(32)
        .and_then(|n| n.checked_add(64 * 1024))
        .context("extraction source envelope overflows")?;
        if resident > plan.memory_bytes {
            bail!("extraction source witnesses exceed the admitted metadata envelope");
        }
        if observed
            ._metadata
            .try_resize(ResourceRequest {
                memory_bytes: resident,
                ..Default::default()
            })?
            .is_some()
        {
            bail!("cannot retain extraction source within the current shared capacity");
        }
        Ok(Some(observed))
    }

    fn verify_catalog(&self, db: &Database, run: &RunRecord, config: &ProjectConfig) -> Result<()> {
        let db = &db.with_inspection_limits(self.limits)?;
        let latest = db
            .get_run(&run.run_accession)?
            .context("extraction source run disappeared")?;
        let current: ProjectConfig = serde_json::from_str(&db.project()?.config_json)?;
        if latest.project_id != db.project_id()
            || latest.project_id != run.project_id
            || latest.library_layout != run.library_layout
            || current.extract.executable != self.executable
            || config.extract.executable != self.executable
            || current.download.prefer != config.download.prefer
            || self.download.request_sha256
                != ReqwestDownloader.source_request_digest(&latest, current.download.prefer)?
            || db
                .generation_head(OutputGroup::Download, &run.run_accession)?
                .as_ref()
                != Some(&self.download)
            || db
                .generation_head(OutputGroup::Extract, &run.run_accession)?
                .as_ref()
                != Some(&self.extract)
            || db.generation_input_binding(OutputGroup::Extract, &run.run_accession)?
                != self.binding
            || registered(db, &run.run_accession)? != self.registered
        {
            bail!("current extraction producer, source selection or tool setting changed");
        }
        Ok(())
    }
    pub fn verify_current(
        &self,
        db: &Database,
        run: &RunRecord,
        config: &ProjectConfig,
    ) -> Result<ExtractionValidation<'_>> {
        let db = &db.with_inspection_limits(self.limits)?;
        let admission = self.resources.reserve(
            "recheck",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: self
                    .inspection_memory
                    .saturating_sub(self._metadata.snapshot().requested.memory_bytes),
                ..Default::default()
            },
            &|| db.check_job(),
        )?;
        self.verify_catalog(db, run, config)?;
        let paths = ProjectPaths::new(db.path().parent().context("project has no root")?);
        if db
            .load_inspection_config(&paths.config_path)?
            .extract
            .executable
            != self.executable
            || !tool_current(
                &XsraOptions::from_config(&config.extract)?,
                &self.tool,
                &|| db.check_job(),
            )?
            || !db.verify_generation_head(&self.download)?
            || !db.verify_generation_head(&self.extract)?
        {
            bail!("current extraction source failed verification");
        }
        if let Some(binding) = &self.binding {
            db.verify_input_binding(binding)?;
        }
        Ok(ExtractionValidation {
            source: self,
            _admission: admission,
        })
    }
}

pub(super) fn read_outputs(
    files: &[ManifestArtifact],
    layout: LibraryLayout,
) -> Option<Vec<ManifestArtifact>> {
    let mut outputs = files
        .iter()
        .filter(|file| matches!(file.kind.as_str(), "FASTQ_SINGLE" | "FASTQ_R1" | "FASTQ_R2"))
        .cloned()
        .collect::<Vec<_>>();
    outputs.sort_by(|a, b| a.kind.cmp(&b.kind));
    let roles = outputs
        .iter()
        .map(|file| file.kind.as_str())
        .collect::<Vec<_>>();
    let valid = match layout {
        LibraryLayout::Single => roles == ["FASTQ_SINGLE"],
        LibraryLayout::Paired => roles == ["FASTQ_R1", "FASTQ_R2"],
        LibraryLayout::Unknown => false,
    };
    (valid
        && files.len() == outputs.len() + 1
        && files.iter().filter(|file| file.kind == "MANIFEST").count() == 1)
        .then_some(outputs)
}

/// Retain the decoded inspection allowance through the final catalog transaction.
#[must_use = "retain extraction validation through publication"]
pub struct ExtractionValidation<'a> {
    source: &'a ExtractionSource,
    _admission: ResourceReservation,
}
impl ExtractionValidation<'_> {
    pub fn database(&self, db: &Database) -> Result<Database> {
        db.with_inspection_limits(self.source.limits)
    }
    pub fn verify_catalog(
        &self,
        db: &Database,
        run: &RunRecord,
        config: &ProjectConfig,
    ) -> Result<()> {
        self.source.verify_catalog(db, run, config)
    }
}
fn registered(db: &Database, run: &str) -> Result<Vec<ManifestArtifact>> {
    let mut values = db
        .list_artifacts_for_run(Some(run))?
        .into_iter()
        .filter(|file| {
            matches!(
                file.kind,
                ArtifactKind::FastqSingle | ArtifactKind::FastqR1 | ArtifactKind::FastqR2
            )
        })
        .map(|file| ManifestArtifact {
            kind: file.kind.as_str().into(),
            path: file.path,
            checksum_type: file.checksum_type,
            checksum: file.checksum,
            bytes: file.bytes,
        })
        .collect::<Vec<_>>();
    values.sort_by(|a, b| (&a.kind, &a.path).cmp(&(&b.kind, &b.path)));
    Ok(values)
}
