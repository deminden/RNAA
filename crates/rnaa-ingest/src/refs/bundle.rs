//! Prepared references as directories that other projects import.
//! The format and its reasons are in `docs/shared-references.md`.
use super::{build::ComputedReference, *};
use rnaa_storage::{
    config::RefsConfig,
    error::Condition,
    generations::GenerationMetadataPlan,
    jobs::lifecycle::{OwnedStage, Stage, Step},
    resources::{ExecutionResources, ReservationOwner, ResourceRequest},
};
use serde::{Deserialize, Serialize};
use std::path::Path;

const DOCUMENT: &str = "reference.json";
const MANIFEST: &str = "manifest.json";
const MAX_DOCUMENT: u64 = 16 * 1024 * 1024;

#[derive(Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Document {
    schema_version: u32,
    rnaa_version: String,
    kallistors_version: String,
    reference_id: String,
    /// Sources, index options and engine of the reference.
    request_sha256: String,
    organism: String,
    release: String,
    index_k: usize,
    include_alt: bool,
    /// Prepared from the user's own transcripts and annotation.
    custom: bool,
    files: Vec<ExportedFile>,
}

#[derive(Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct ExportedFile {
    kind: String,
    name: String,
    bytes: u64,
    sha256: String,
}

/// A reference directory whose files match its description.
pub struct ExportedReference {
    directory: PathBuf,
    document: Document,
    files: Vec<ManifestArtifact>,
}

/// Copy the selected reference of a project into a new directory. Files that nobody
/// can write to are shared instead, where the file system allows it.
pub fn export_reference(db: &Database, config: &ProjectConfig, directory: &Path) -> Result<String> {
    let fence = &db.job_fence();
    let (document, outputs) = describe(db, config, fence)?;
    if fs::read_dir(directory).is_ok_and(|mut entries| entries.next().is_some()) {
        return Err(Condition::InvalidInput.with_message(format_args!(
            "{} is not empty; export to a new directory",
            directory.display()
        )));
    }
    fs::create_dir_all(directory)?;
    for (entry, file) in document.files.iter().zip(&outputs) {
        let name = &entry.name;
        let target = directory.join(name);
        if share_file(file.path(), &target)? {
            continue;
        }
        // A new file gets the user's default permissions, so others can read it.
        fs::File::create_new(&target)
            .map_err(anyhow::Error::from)
            .and_then(|mut copy| {
                file.copy_into(&mut copy, fence)?;
                // Others can then share it instead of making another copy.
                let mut permissions = copy.metadata()?.permissions();
                permissions.set_readonly(true);
                Ok(copy.set_permissions(permissions)?)
            })
            .with_context(|| format!("cannot export {name}"))?;
    }
    ManifestArtifact::write_json_checked(
        DOCUMENT,
        &directory.join(DOCUMENT),
        &document,
        None,
        fence,
    )?;
    #[cfg(unix)]
    fs::set_permissions(directory.join(DOCUMENT), usual_permissions(directory)?)?;
    Ok(document.reference_id)
}

/// The selected reference of a project and its files, which were checked.
fn describe(
    db: &Database,
    config: &ProjectConfig,
    fence: &Fence<'_>,
) -> Result<(Document, Vec<ManifestArtifact>)> {
    let selected = db
        .selected_reference()?
        .context("this project has no prepared reference; run `rnaa refs prepare` first")?;
    let outputs = db
        .verified_generation_outputs(&selected.generation, fence)?
        .context("the prepared reference failed verification; run `rnaa refs prepare`")?;
    let mut files = Vec::new();
    for file in &outputs {
        let name = if file.kind == ArtifactKind::Manifest.as_str() {
            MANIFEST
        } else {
            let name = file.path().file_name().and_then(|name| name.to_str());
            name.context("reference file has no name")?
        };
        files.push(ExportedFile {
            kind: file.kind.clone(),
            name: name.into(),
            bytes: file.bytes,
            sha256: file.checksum.clone(),
        });
    }
    let manifest: StageManifest = outputs
        .iter()
        .find(|file| file.kind == ArtifactKind::Manifest.as_str())
        .context("the prepared reference has no manifest")?
        .read_json_checked(fence)?
        .context("the manifest of the prepared reference is invalid")?;
    let release = manifest.parameters["request"]["parameters"]["release"]
        .as_str()
        .context("the manifest of the prepared reference has no release")?;
    let document = Document {
        schema_version: 1,
        rnaa_version: env!("CARGO_PKG_VERSION").into(),
        kallistors_version: rnaa_storage::engines::KALLISTORS.into(),
        reference_id: selected.reference_id.clone(),
        request_sha256: selected.generation.request_sha256.clone(),
        organism: config.refs.organism.clone(),
        release: release.into(),
        index_k: config.refs.index_k,
        include_alt: config.refs.include_alt,
        custom: !config.refs.custom_cdna.is_empty(),
        files,
    };
    Ok((document, outputs))
}

impl ExportedReference {
    /// The reference that another project prepared, laid beside those of this one.
    /// Projects on one file system then share its files.
    pub fn of_project(root: &Path, paths: &ProjectPaths, fence: &Fence<'_>) -> Result<Self> {
        let config = ProjectConfig::load(&ProjectPaths::new(root).config_path)?;
        let db = Database::open(root)?;
        let selected = db
            .selected_reference()?
            .with_context(|| format!("{} has no prepared reference", root.display()))?;
        let request = &selected.generation.request_sha256;
        let name = format!("{}-{}", selected.reference_id, &request[..12]);
        let directory = paths.root.join("refs/imported").join(name);
        if !directory.join(DOCUMENT).exists() {
            if directory.exists() {
                fs::remove_dir_all(&directory)?;
            }
            export_reference(&db, &config, &directory)?;
        }
        Self::open(&directory, fence)
    }

    /// Read a directory and check each file against its size and SHA-256.
    pub fn open(directory: &Path, fence: &Fence<'_>) -> Result<Self> {
        let invalid = |message: String| Condition::InvalidInput.with_message(message);
        let directory = fs::canonicalize(directory)
            .with_context(|| format!("cannot open {}", directory.display()))?;
        let path = directory.join(DOCUMENT);
        let text = fs::read(&path).map_err(|error| {
            invalid(format!(
                "{} is not a complete reference from `rnaa refs export`: {error}",
                directory.display()
            ))
        })?;
        let document: Document = serde_json::from_slice(&text)
            .map_err(|error| invalid(format!("cannot read {}: {error}", path.display())))?;
        if document.schema_version != 1 {
            return Err(invalid(format!(
                "{} was written by RNAA {}, which this version cannot read",
                path.display(),
                document.rnaa_version
            )));
        }
        let mut files = Vec::new();
        for file in &document.files {
            if Path::new(&file.name).file_name() != Some(file.name.as_ref()) {
                return Err(invalid(format!("invalid file name {}", file.name)));
            }
            let path = directory.join(&file.name);
            let witness =
                ManifestArtifact::from_sha256(&file.kind, &path, file.sha256.clone(), file.bytes);
            if !path.is_file() || !witness.matches_file_checked(fence)? {
                return Err(invalid(format!(
                    "{} is missing or differs from the exported file",
                    path.display()
                )));
            }
            files.push(witness);
        }
        Ok(Self {
            directory,
            document,
            files,
        })
    }

    pub fn reference_id(&self) -> &str {
        &self.document.reference_id
    }

    fn file(&self, kind: ArtifactKind) -> Result<&ManifestArtifact> {
        self.files
            .iter()
            .find(|file| file.kind == kind.as_str())
            .with_context(|| format!("the exported reference has no {}", kind.as_str()))
    }

    /// The settings that describe this reference in a project.
    pub fn apply(&self, refs: &mut RefsConfig) -> Result<()> {
        let document = &self.document;
        refs.organism = document.organism.clone();
        refs.index_k = document.index_k;
        refs.include_alt = document.include_alt;
        if document.custom {
            refs.custom_cdna = self.file(ArtifactKind::ReferenceCdna)?.path.clone();
            refs.custom_gtf = self.file(ArtifactKind::ReferenceGtf)?.path.clone();
        } else {
            refs.ensembl = document.release.clone();
            refs.custom_cdna.clear();
            refs.custom_gtf.clear();
        }
        Ok(())
    }

    fn manifest(&self, fence: &Fence<'_>) -> Result<StageManifest> {
        let file = self.file(ArtifactKind::Manifest)?;
        anyhow::ensure!(
            file.bytes <= MAX_DOCUMENT,
            "the exported manifest is too large"
        );
        file.read_json_checked(fence)?
            .context("the exported manifest is invalid")
    }

    pub(super) fn spec(&self, config: &ProjectConfig, fence: &Fence<'_>) -> Result<ReferenceSpec> {
        if self.document.custom {
            return resolve_reference_spec(config, fence);
        }
        reuse::recorded_spec(
            self.manifest(fence)?.parameters,
            self.document.reference_id.clone(),
            source::preset_transcripts(&config.refs),
        )
        .context("the exported manifest does not describe its sources")
    }
}

/// Those that a new file of this user gets.
#[cfg(unix)]
fn usual_permissions(directory: &Path) -> Result<fs::Permissions> {
    use std::os::unix::fs::PermissionsExt;
    let file = tempfile::Builder::new()
        .permissions(fs::Permissions::from_mode(0o666))
        .tempfile_in(directory)?;
    Ok(file.as_file().metadata()?.permissions())
}

/// Use the same file at a second place, which takes no space. A file that somebody
/// could change is only cloned.
fn share_file(source: &Path, target: &Path) -> Result<bool> {
    if clone_file(source, target)? {
        return Ok(true);
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let mode = fs::metadata(source)?.permissions().mode();
        let directory = target.parent().context("file has no directory")?;
        let usual = usual_permissions(directory)?.mode();
        // It must be as readable as a new file would be.
        let readable = usual & 0o444 & !mode == 0;
        Ok(mode & 0o222 == 0 && readable && fs::hard_link(source, target).is_ok())
    }
    #[cfg(not(unix))]
    Ok(false)
}

/// Clone a file where the file system can, which takes no space. Sealing checks
/// the content.
fn clone_file(source: &Path, target: &Path) -> Result<bool> {
    let source = fs::File::open(source)?;
    #[cfg(target_os = "linux")]
    {
        let output = fs::File::create_new(target)?;
        let cloned = rnaa_storage::filesystem::try_reflink(&source, &output)?;
        if !cloned {
            fs::remove_file(target)?;
        }
        Ok(cloned)
    }
    #[cfg(target_os = "macos")]
    {
        let directory = fs::File::open(target.parent().context("file has no directory")?)?;
        let name = target.file_name().context("file has no name")?;
        Ok(rnaa_storage::filesystem::try_clone_file(
            &source, &directory, name,
        )?)
    }
    #[cfg(not(any(target_os = "linux", target_os = "macos")))]
    {
        let _ = (source, target);
        Ok(false)
    }
}

/// Make the reference of an exported directory the reference of the project.
/// The settings of `exported` must already be in `config` and `rnaa.toml`.
pub fn import_reference(
    paths: &ProjectPaths,
    parent: &Database,
    config: &ProjectConfig,
    exported: &ExportedReference,
) -> Result<ReferenceBundle> {
    prepare_with(paths, parent, config, Some(exported))
}

#[derive(Clone, Copy)]
pub(super) struct Import<'a> {
    pub preparation: &'a Preparation<'a>,
    pub exported: &'a ExportedReference,
}

pub(super) struct ImportWork<'a> {
    import: Import<'a>,
    started: String,
    measurement: rnaa_runtime::metrics::Measurement,
    admission: ExecutionResources,
    generation: Generation,
    result: ReferenceBundle,
}

impl<'a> Stage for Import<'a> {
    type Ready = ImportWork<'a>;
    type Computed = ComputedReference<'a>;
    type Output = ReferenceBundle;

    fn prepare(self, owned: &OwnedStage<'_>) -> Result<Step<Self::Ready, ReferenceBundle>> {
        let OwnedStage {
            paths,
            db,
            attempt,
            fence,
        } = *owned;
        let Self {
            preparation,
            exported,
        } = self;
        let Preparation { spec, config, .. } = *preparation;
        let inputs = [
            exported.file(ArtifactKind::ReferenceCdna)?,
            exported.file(ArtifactKind::ReferenceGtf)?,
        ];
        let digest = reference_request(spec, config, inputs).digest()?;
        if digest != exported.document.request_sha256 {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "RNAA {} exported this reference with kallistors {}, and RNAA {} would prepare another one with kallistors {}; export it again with this version",
                exported.document.rnaa_version,
                exported.document.kallistors_version,
                env!("CARGO_PKG_VERSION"),
                rnaa_storage::engines::KALLISTORS,
            )));
        }
        if let Some(bundle) = reuse_reference(paths, db, preparation, fence)? {
            return Ok(Step::Complete(bundle));
        }
        let admission = ExecutionResources::open(
            &config.resources,
            ReservationOwner::new(fs::canonicalize(&paths.root)?, "refs", attempt, None),
        )?;
        db.set_job_request(&digest)?;
        let generation = Generation::begin(db, OutputGroup::Refs)?;
        let result = bundle_paths(&generation.paths(paths)?, spec);
        Ok(Step::Ready(ImportWork {
            import: self,
            started: now_rfc3339(),
            measurement: rnaa_runtime::metrics::Measurement::start(),
            admission,
            generation,
            result,
        }))
    }

    fn execute(
        owned: &OwnedStage<'_>,
        ready: &mut ImportWork<'a>,
    ) -> Result<Step<ComputedReference<'a>, ReferenceBundle>> {
        let OwnedStage { paths, fence, .. } = *owned;
        let Import {
            preparation,
            exported,
        } = ready.import;
        let bytes = exported.files.iter().map(|file| file.bytes).sum::<u64>();
        let build_guard = ready.admission.reserve(
            "import",
            ResourceRequest::on_disk(
                1,
                2 * GenerationMetadataPlan::PROCESS_MEMORY_BYTES,
                paths.generations_dir.clone(),
                bytes + MAX_DOCUMENT,
            ),
            fence,
        )?;
        let result = &ready.result;
        let payloads = result.payloads().context("reference annotation missing")?;
        let mut outputs = Vec::new();
        for (kind, path) in payloads {
            let file = exported.file(kind)?;
            fs::create_dir_all(path.parent().context("reference file has no directory")?)?;
            if !share_file(file.path(), path)? {
                file.copy_to(path, fence)?;
            }
            ready.generation.protect_payload_files([path], fence)?;
            outputs.push(file.at_path(path));
        }
        // The project records the preparation itself, and where it came from.
        let original = exported.manifest(fence)?;
        let mut parameters = original.parameters;
        parameters["imported"] = json!({
            "directory": exported.directory,
            "rnaa_version": exported.document.rnaa_version,
            "prepared_at": original.finished_at,
        });
        let mut manifest = StageManifest {
            parameters,
            tool_versions: original.tool_versions,
            input_artifacts: outputs[..2].to_vec(),
            output_artifacts: outputs.clone(),
            notes: vec!["Imported from an exported reference.".into()],
            ..StageManifest::completed(
                "refs",
                preparation.spec.reference_id.clone(),
                std::mem::take(&mut ready.started),
            )
        };
        manifest.set_execution_metrics(&ready.measurement)?;
        outputs.push(ManifestArtifact::write_json_checked(
            ArtifactKind::Manifest.as_str(),
            &result.manifest_path,
            &manifest,
            Some(MAX_DOCUMENT),
            fence,
        )?);
        let request = reference_request(preparation.spec, preparation.config, &outputs[..2]);
        let control_bytes = crate::payload_publication::control_bytes(
            &(&request, &outputs),
            4 * 1024 * 1024,
            fence,
        )?;
        Ok(Step::Ready(ComputedReference {
            output_witnesses: outputs,
            request,
            build_guard,
            control_bytes,
        }))
    }

    fn publish(
        owned: &OwnedStage<'_>,
        ready: ImportWork<'a>,
        computed: ComputedReference<'a>,
    ) -> Result<ReferenceBundle> {
        let Import {
            preparation,
            exported,
        } = ready.import;
        let inputs = [
            exported.file(ArtifactKind::ReferenceCdna)?.clone(),
            exported.file(ArtifactKind::ReferenceGtf)?.clone(),
        ];
        build::publish_reference(
            owned,
            preparation,
            inputs,
            (ready.generation, &ready.result, &ready.admission),
            computed,
        )?;
        Ok(ready.result)
    }
}
