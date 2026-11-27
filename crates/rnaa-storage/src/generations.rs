//! Immutable stage output sets. SQLite is the publication boundary; payload
//! paths never change, and readers pin a committed generation before opening files.
use crate::{
    ArtifactKind, ArtifactRecord, Database, Fence, ManifestArtifact, ProjectPaths,
    jobs::JobOutcome,
    util::{now_rfc3339, serialize_json_checked, write_json_pretty_fenced},
};
use anyhow::{Context, Result, bail};
use rusqlite::{OptionalExtension, params};
use serde::{Deserialize, Serialize};
use std::{
    fs,
    path::{Path, PathBuf},
};
mod bindings;
mod cleanup_paths;
pub use cleanup_paths::{
    CleanupReport, CollectionOptions, CollectionOptions as GenerationGcOptions,
};
mod digests;
mod inspection;
mod inventory;
mod lineage;
mod publication;
pub use publication::{PayloadWitnesses, PublicationPayloadPlan};
pub(crate) mod pins;
mod registry;
pub(crate) mod retained_views;
pub use retained_views::{AdmittedViewMigration, RetainedViewEntry, RetainedViewReport};
mod requests;
mod reuse;
mod verification;
pub(crate) use crate::filesystem::canonical_missing_path;
pub use bindings::{GenerationInputBinding, SelectedGeneration};
pub(crate) use inspection::CatalogReadBudget;
pub use inspection::{GenerationInspectionLimits, GenerationMetadataPlan};
pub use lineage::{GenerationDependency, GenerationLineage};
pub use pins::GenerationStorePin;
mod gc;
pub use gc::{GenerationGcEntry, GenerationGcReport};
pub use gc::{UnpublishedCleanupEntry, UnpublishedCleanupReport};
mod fastq_retention;
mod file_trash;
pub use file_trash::{CleanupPolicy, FileCleanupEntry, FileCleanupOptions, FileCleanupReport};
pub use reuse::{ReuseCandidate, VerifiedGenerationReuse};

crate::catalog_enum::catalog_enum! {
    #[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, clap::ValueEnum)]
    #[serde(rename_all = "lowercase")]
    pub enum OutputGroup {
        Refs => "refs",
        Download => "download",
        Extract => "extract",
        Preprocess => "preprocess",
        Quant => "quant",
        De => "de",
        Corr => "corr",
    }
    invalid = "unknown output group: "
}
impl OutputGroup {
    fn run_scoped(self) -> bool {
        matches!(
            self,
            Self::Download | Self::Extract | Self::Preprocess | Self::Quant
        )
    }

    pub(crate) fn allows_pruned_inputs(self) -> bool {
        matches!(self, Self::Download | Self::Extract | Self::Preprocess)
    }

    fn attempt_subject<'a>(
        self,
        project: &'a str,
        run: Option<&'a str>,
        resource: &'a str,
    ) -> Result<&'a str> {
        match self {
            Self::Refs => {
                anyhow::ensure!(run.is_none(), "reference generation cannot belong to a run");
                resource
                    .strip_prefix("reference:")
                    .context("reference job requires a reference resource")
            }
            Self::De | Self::Corr => {
                anyhow::ensure!(
                    run.is_none(),
                    "analysis generation requires a project subject"
                );
                Ok(project)
            }
            _ => run.context("ingest generation requires a run subject"),
        }
    }

    /// Registered artifact kinds eligible for shared payload views.
    /// Callers still verify the producer contract and ownership of each file.
    pub fn shared_payload_kinds(self) -> &'static [crate::ArtifactKind] {
        use crate::ArtifactKind::*;
        match self {
            Self::Refs => &[
                ReferenceCdna,
                ReferenceGtf,
                ReferenceIndex,
                ReferenceTx2Gene,
                ReferenceGeneAnnotation,
            ],
            Self::Download => &[FastqR1, FastqR2, FastqSingle, Sra],
            Self::Extract => &[FastqR1, FastqR2, FastqSingle],
            Self::Preprocess => &[FastqTrimmedR1, FastqTrimmedR2, FastqTrimmedSingle],
            Self::Quant => &[QuantAbundanceH5],
            Self::De => &[Counts, NormalizedCounts, SizeFactors, Vst, DeTable],
            Self::Corr => &[
                CorrEdges,
                CorrDense,
                CorrModules,
                EnrichmentTable,
                AdjustedMatrix,
                SelectedMatrix,
            ],
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct GenerationHead {
    pub generation_id: String,
    pub output_group: OutputGroup,
    pub stage: String,
    pub subject: String,
    pub attempt_id: String,
    pub payload_path: PathBuf,
    pub request_sha256: String,
}

impl GenerationHead {
    pub fn preprocess_dir(&self) -> PathBuf {
        self.payload_path
            .join("preprocess")
            .join(&self.subject)
            .join("fasterp")
    }

    pub fn run_accession(&self) -> Option<&str> {
        self.output_group
            .run_scoped()
            .then_some(self.subject.as_str())
    }

    pub fn paths(&self, base: &ProjectPaths) -> Result<ProjectPaths> {
        base.for_generation(self)
    }

    /// Match the owning attempt and its stage or a named phase of that stage.
    pub fn owns_reservation(
        &self,
        owner: &crate::resources::ReservationOwner,
        project: &Path,
    ) -> bool {
        owner.attempt_id == self.attempt_id
            && owner.project_root == project
            && (owner.stage == self.stage
                || owner
                    .stage
                    .strip_prefix(&self.stage)
                    .is_some_and(|phase| phase.starts_with('.')))
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Seal {
    schema_version: u32,
    pub(crate) head: GenerationHead,
    files: Vec<ManifestArtifact>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    inputs: Vec<ManifestArtifact>,
    #[serde(default)]
    lineage_version: u32,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    dependencies: Vec<GenerationDependency>,
}

pub struct Generation {
    db: Database,
    head: GenerationHead,
    payload_directory: inventory::PayloadDirectory,
    seal: Option<Seal>,
    committed: bool,
    scientific_request: Option<requests::SealedRequest>,
    // Drop decoded seal/request data before returning the shared allowance.
    publication_reservation: Option<std::sync::Arc<crate::resources::ResourceReservation>>,
}

impl Generation {
    /// Resolve the writable preprocessing directory for this run's live attempt.
    pub fn writable_preprocess_dir(&self, run: &str, fence: &Fence<'_>) -> Result<PathBuf> {
        let head = &self.head;
        if self.seal.is_some()
            || self.committed
            || head.payload_path.with_file_name("seal.json").try_exists()?
        {
            bail!("preprocessing requires an unsealed generation");
        }
        if head.output_group != OutputGroup::Preprocess || head.subject != run {
            bail!("preprocessing requires a generation for {run}");
        }
        self.db.ownership_fence(Some(fence)).check_now()?;
        self.payload_directory.verify(&head.payload_path)?;
        let output = head.preprocess_dir();
        for path in output.ancestors().take(3) {
            match path.symlink_metadata() {
                Ok(metadata) if metadata.is_dir() => {}
                Err(error) if error.kind() == std::io::ErrorKind::NotFound => {}
                Err(error) => return Err(error.into()),
                Ok(_) => {
                    return Err(
                        crate::error::Condition::InputChanged.with_message(format_args!(
                            "preprocessing output directory was replaced: {}",
                            path.display()
                        )),
                    );
                }
            }
        }
        Ok(output)
    }

    /// Protect finished output files before a producer captures their digests.
    /// Publication still checks the complete payload inventory before commit.
    pub fn protect_payload_files<'a>(
        &self,
        files: impl IntoIterator<Item = &'a Path>,
        fence: &Fence<'_>,
    ) -> Result<()> {
        if self.seal.is_some() || self.committed {
            bail!("protecting producer outputs requires an unsealed generation");
        }
        let checks = self.db.ownership_fence(Some(fence));
        checks.check_now()?;
        for path in files {
            checks.poll()?;
            self.payload_directory
                .protect_file(&self.head.payload_path, path, &checks)?;
        }
        Ok(())
    }

    pub fn begin(db: &Database, group: OutputGroup) -> Result<Self> {
        let identity = db
            .job
            .as_ref()
            .context("generation creation requires an owned job")?;
        let (stage, run, resource): (String, Option<String>, String) = db.read_row(
            "SELECT stage, run_accession, resource FROM job_attempts WHERE attempt_id = ?1",
            [&identity.attempt_id],
            |row| Ok((row.get(0)?, row.get(1)?, row.get(2)?)),
        )?;
        if !matches!(
            (group, stage.as_str()),
            (OutputGroup::Refs, "refs")
                | (OutputGroup::Download, "download")
                | (OutputGroup::Extract, "extract")
                | (OutputGroup::Preprocess, "preprocess")
                | (OutputGroup::Quant, "quant")
                | (OutputGroup::De, "normalize" | "deseq2")
                | (OutputGroup::Corr, "corr")
        ) {
            bail!(
                "stage {stage} cannot publish the {} output group",
                group.as_str()
            );
        }
        let subject = group
            .attempt_subject(db.project_id(), run.as_deref(), &resource)?
            .to_owned();
        if matches!(
            group,
            OutputGroup::Refs
                | OutputGroup::Download
                | OutputGroup::Preprocess
                | OutputGroup::Quant
        ) && (Path::new(&subject).components().count() != 1
            || !matches!(
                Path::new(&subject).components().next(),
                Some(std::path::Component::Normal(_))
            ))
        {
            bail!("run subject must be a single path component");
        }
        let id = uuid::Uuid::new_v4().to_string();
        let root = fs::canonicalize(db.path().parent().context("database has no project root")?)?;
        let payload = root.join(".rnaa_generations").join(&id).join("payload");
        fs::create_dir_all(&payload)?;
        fs::create_dir_all(payload.join(group.as_str()))?;
        if matches!(
            group,
            OutputGroup::Refs | OutputGroup::Download | OutputGroup::Corr
        ) {
            fs::create_dir_all(payload.join("manifests").join(group.as_str()))?;
        }
        let payload_directory = inventory::PayloadDirectory::open(&payload)?;
        let head = GenerationHead {
            generation_id: id,
            output_group: group,
            stage,
            subject,
            attempt_id: identity.attempt_id.clone(),
            payload_path: payload,
            request_sha256: String::new(),
        };
        db.write(|connection| {
            connection.execute("INSERT INTO artifact_generations(generation_id, project_id, output_group, stage,
                subject, attempt_id, payload_path, state, created_at) VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, 'BUILDING', ?8)",
                params![head.generation_id, db.project_id(), group.as_str(), head.stage, head.subject, head.attempt_id, head.payload_path.to_string_lossy(), now_rfc3339()])?;
            Ok(())
        })?;
        Ok(Self {
            db: db.clone(),
            head,
            payload_directory,
            seal: None,
            committed: false,
            scientific_request: None,
            publication_reservation: None,
        })
    }

    pub fn head(&self) -> &GenerationHead {
        &self.head
    }

    pub fn paths(&self, base: &ProjectPaths) -> Result<ProjectPaths> {
        self.head.paths(base)
    }

    /// Verify complete required output coverage, then flush every payload file and
    /// directory before recording the sealed inventory. The seal is outside payload
    /// so it never includes a digest of itself.
    pub fn seal(&mut self, required: &[PathBuf], request: &str) -> Result<()> {
        self.seal_with_inputs(required, request, &[])
    }

    /// Verify prepared digests while sealing the complete payload inventory.
    /// The default requires every registered output to be nonempty.
    pub fn seal_prepared_request<P: Serialize>(
        &mut self,
        request: &crate::fingerprint::StageRequest<P>,
        inputs: &[ManifestArtifact],
        records: &[ArtifactRecord],
        required: Option<&[PathBuf]>,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let paths;
        let required = match required {
            Some(paths) => paths,
            None => {
                paths = records
                    .iter()
                    .map(|record| PathBuf::from(&record.path))
                    .collect::<Vec<_>>();
                &paths
            }
        };
        let expected: Vec<_> = records.iter().map(ManifestArtifact::from).collect();
        fence.poll()?;
        self.db.check_job()?;
        if request.stage != self.head.stage {
            bail!("scientific request stage differs from its generation");
        }
        let request = requests::SealedRequest::prepare(
            request,
            self.db
                .inspection_limits
                .map(|limits| limits.max_json_bytes),
            &self.db.ownership_fence(Some(fence)),
        )?;
        self.seal_expected_checked(required, &request.digest, inputs, &expected, fence)?;
        self.scientific_request = Some(request);
        Ok(())
    }

    pub fn seal_with_inputs(
        &mut self,
        required: &[PathBuf],
        request: &str,
        inputs: &[ManifestArtifact],
    ) -> Result<()> {
        self.seal_expected_checked(required, request, inputs, &[], &Fence::never())
    }

    fn seal_expected_checked(
        &mut self,
        required: &[PathBuf],
        request: &str,
        inputs: &[ManifestArtifact],
        expected: &[ManifestArtifact],
        fence: &Fence<'_>,
    ) -> Result<()> {
        let db = self.db.clone();
        let checks = db.ownership_fence(Some(fence));
        self.scientific_request = None;
        checks.poll()?;
        for input in inputs {
            if !input.matches_file_checked(&checks)? {
                bail!("generation input changed before sealing: {}", input.path);
            }
        }
        let files = inventory::collect_payload(
            &self.head.payload_path,
            inventory::InventoryMode::Seal(&self.payload_directory),
            db.inspection_limits,
            expected,
            &checks,
        )?;
        if files.is_empty() || required.is_empty() {
            bail!("cannot publish an empty generation");
        }
        for required in required {
            if !files
                .iter()
                .any(|file| Path::new(&file.path) == required && file.bytes > 0)
            {
                bail!(
                    "required output missing from generation: {}",
                    required.display()
                );
            }
        }
        self.head.request_sha256 = request.into();
        let seal = Seal {
            schema_version: 1,
            head: self.head.clone(),
            files,
            inputs: inputs.to_vec(),
            lineage_version: 1,
            dependencies: self
                .db
                .resolve_generation_dependencies(inputs, &self.head.payload_path)?,
        };
        let root = self
            .head
            .payload_path
            .parent()
            .context("generation has no directory")?;
        let maximum = db.inspection_limits.map(|limits| limits.max_json_bytes);
        write_json_pretty_fenced(&root.join("seal.json"), &seal, maximum, &checks)?;
        fs::File::open(root)?.sync_all()?;
        fs::File::open(root.parent().context("generation store has no root")?)?.sync_all()?;
        fs::File::open(
            root.parent()
                .and_then(Path::parent)
                .context("generation store has no project root")?,
        )?
        .sync_all()?;
        let inventory_json = serialize_json_checked(&seal, maximum, &checks)?;
        checks.check_now()?;
        self.db.write(|connection| {
            let expected: Option<String> = connection.query_row("SELECT request_sha256 FROM job_attempts WHERE attempt_id = ?1", params![self.head.attempt_id], |row| row.get(0))?;
            if expected.as_deref() != Some(request) { bail!("generation does not match the attempt's frozen request"); }
            let changed = connection.execute("UPDATE artifact_generations SET state = 'SEALED', request_sha256 = ?1, inventory_json = ?2
                WHERE generation_id = ?3 AND state = 'BUILDING'", params![request, inventory_json, self.head.generation_id])?;
            if changed != 1 { bail!("generation is no longer building"); }
            Ok(())
        })?;
        self.seal = Some(seal);
        Ok(())
    }

    /// Hash and validate before beginning the short publication transaction. The
    /// callback performs only state/event changes; artifact registration and attempt
    /// success belong to the same commit as the authoritative generation pointer.
    pub fn commit<T>(
        &mut self,
        records: &[ArtifactRecord],
        complete: impl FnOnce(&Database) -> Result<T>,
    ) -> Result<T> {
        self.commit_outcome_checked(
            records,
            complete,
            JobOutcome::Succeeded,
            None,
            &Fence::never(),
        )
    }

    /// Register dependency edges and record the outcome in the publication transaction.
    pub fn commit_outcome_checked<T>(
        &mut self,
        records: &[ArtifactRecord],
        complete: impl FnOnce(&Database) -> Result<T>,
        outcome: JobOutcome,
        message: Option<&str>,
        fence: &Fence<'_>,
    ) -> Result<T> {
        fence.check_now()?;
        let checks = self.db.ownership_fence(Some(fence));
        checks.poll()?;
        if matches!(outcome, JobOutcome::Interrupted) {
            bail!("interrupted work cannot publish a generation");
        }
        if records.is_empty() {
            bail!("generation must register its output artifacts");
        }
        let seal = self
            .seal
            .as_ref()
            .context("generation must be sealed before publication")?;
        if inventory::collect_payload(
            &self.head.payload_path,
            inventory::InventoryMode::Commit(&self.payload_directory),
            self.db.inspection_limits,
            &seal.files,
            &checks,
        )? != seal.files
        {
            bail!("generation changed after sealing");
        }
        for input in &seal.inputs {
            if !input.matches_file_checked(&checks)? {
                bail!("generation input changed after sealing: {}", input.path);
            }
        }
        if let Some(record) = self.db.mismatched_output(seal, records, &checks)? {
            return Err(
                crate::error::Condition::InputChanged.with_message(format_args!(
                    "artifact registration does not match the sealed payload: {}",
                    record.path
                )),
            );
        }
        let maximum = self
            .db
            .inspection_limits
            .map(|limits| limits.max_json_bytes);
        let artifacts_json = serialize_json_checked(records, maximum, &checks)?;
        let inventory_json = serialize_json_checked(seal, maximum, &checks)?;
        checks.check_now()?;
        let result = self.db.atomic(|db| {
            if let Some(request) = &self.scientific_request {
                if request.digest != self.head.request_sha256 {
                    bail!("scientific request changed after sealing");
                }
                db.store_scientific_request(request)?;
            }
            db.verify_dependency_catalog(&seal.dependencies)?;
            db.write(|connection| {
                let changed = connection.execute("UPDATE artifact_generations SET state = 'COMMITTED', artifacts_json = ?1, committed_at = ?2
                    WHERE generation_id = ?3 AND state = 'SEALED' AND inventory_json = ?4", params![artifacts_json, now_rfc3339(), self.head.generation_id, inventory_json])?;
                if changed != 1 { bail!("sealed generation no longer matches its inventory"); }
                for file in &seal.files {
                    connection.execute_cached("INSERT INTO generation_files(generation_id,path,sha256,bytes) VALUES (?1,?2,?3,?4)", params![self.head.generation_id,file.path,file.checksum,i64::try_from(file.bytes)?])?;
                }
                for dependency in &seal.dependencies {
                    connection.execute_cached("INSERT INTO generation_dependencies(consumer_generation_id,producer_generation_id,producer_seal_sha256,role,path,artifact_json) VALUES (?1,?2,?3,?4,?5,?6)",
                        params![self.head.generation_id,dependency.producer_generation_id,dependency.producer_seal_sha256,dependency.input.kind,dependency.input.path,serde_json::to_string(&dependency.input)?])?;
                }
                Ok(())
            })?;
            db.install_generation_selection(&self.head, records, None)?;
            let value = complete(db)?;
            db.complete_owned_job(outcome, message)?;
            Ok(value)
        })?;
        self.committed = true;
        Ok(result)
    }
}

impl Drop for Generation {
    fn drop(&mut self) {
        if !self.committed {
            let _ = self.db.write(|connection| {
                connection.execute("UPDATE artifact_generations SET state = 'ABANDONED' WHERE generation_id = ?1 AND state IN ('BUILDING','SEALED')", params![self.head.generation_id])?;
                Ok(())
            });
        }
    }
}

fn valid_sha256(value: &str) -> bool {
    value.len() == 64 && value.bytes().all(|byte| byte.is_ascii_hexdigit())
}

fn prunable_fastq(group: OutputGroup, kind: &str) -> bool {
    match group {
        OutputGroup::Download | OutputGroup::Extract => ArtifactKind::is_raw_fastq_name(kind),
        OutputGroup::Preprocess => ArtifactKind::is_trimmed_fastq_name(kind),
        _ => false,
    }
}

fn quant_manifest_digest(seal: &Seal) -> Option<&str> {
    seal.files
        .iter()
        .find(|file| {
            Path::new(&file.path)
                .file_name()
                .is_some_and(|name| name == "rnaa_quant_manifest.json")
        })
        .map(|file| file.checksum.as_str())
}

#[cfg(test)]
mod tests;
#[cfg(test)]
pub(crate) use tests::{make_payload_writable, publish_counts_fixture};
