//! Resource-admitted xsra adapter. Callers supply a private attempt root and a
//! verified archive witness; generation publication/reuse belongs to orchestration.
use rnaa_storage::subprocess as child;
mod owned;
mod source;
mod stream;
use anyhow::{Context, Result};
pub use owned::{ReadDemand, extract_owned};
use rnaa_storage::{
    Fence, LibraryLayout, ManifestArtifact, ProjectPaths, RunRecord,
    error::{Condition, tag},
    fingerprint::{InputIdentity, StageRequest},
    model::ArtifactKind,
    resources::{ResourceRequest, ResourceReservation},
};
use sha2::{Digest, Sha256};
pub use source::{ExtractionSource, ExtractionValidation, selected_archive};
use std::{
    collections::BTreeMap,
    fs::{self, File, OpenOptions},
    io::Write,
    path::{Component, Path, PathBuf},
    time::{Duration, Instant},
};

const META: u64 = 4 * 1024 * 1024;
const WINDOW: u64 = 16 * 1024 * 1024;
const SUPPORTED: &str = "xsra 0.2.29";
const OFFLINE: &str = "/repository/remote/disabled = \"true\"\n/repository/site/disabled = \"true\"\n/repository/user/disabled = \"true\"\n";

#[derive(Clone, Debug)]
pub struct XsraOptions {
    pub executable: PathBuf,
    /// Defaults to this embedding program, which must dispatch guardian mode first.
    pub guardian: Option<child::GuardianLaunch>,
    pub max_output_bytes: u64,
    pub child_memory_bytes: u64,
    pub max_line_bytes: usize,
    pub timeout: Duration,
    /// Local command budget. Cache hits need one CPU; decoding needs three.
    pub max_cpu_threads: u64,
}
impl XsraOptions {
    pub fn from_config(config: &rnaa_storage::ExtractionConfig) -> Result<Self> {
        config.validate()?;
        Ok(Self {
            executable: config.executable.clone().into(),
            max_output_bytes: config.max_output_bytes,
            child_memory_bytes: config.child_memory_bytes,
            max_line_bytes: config.max_line_bytes.try_into()?,
            timeout: Duration::from_secs(config.timeout_seconds),
            guardian: None,
            max_cpu_threads: 3,
        })
    }

    /// Diagnostics resolve an optional tool without running it or changing a project.
    pub fn executable_path(&self) -> Result<PathBuf> {
        self.resolve_executable().map(|(path, _)| path)
    }

    fn resolve_executable(&self) -> Result<(PathBuf, u64)> {
        let path = resolve(&self.executable)?;
        let meta = fs::metadata(&path)?;
        if !meta.is_file() || meta.len() == 0 || meta.len() > 256 * 1024 * 1024 {
            return Err(Condition::InvalidConfiguration.with_message(
                "xsra executable must be a regular file within the supported size envelope",
            ));
        }
        Ok((path, meta.len()))
    }

    fn snapshot_tool(&self, fence: &Fence<'_>) -> Result<ManifestArtifact> {
        let (executable, size) = self.resolve_executable()?;
        ManifestArtifact::snapshot_exact_checked("EXTRACTOR", &executable, size, fence)
    }

    pub fn validate(&self) -> Result<()> {
        self.memory_bytes().map(|_| ())
    }

    fn memory_bytes(&self) -> Result<u64> {
        if self.max_cpu_threads == 0
            || self.max_output_bytes == 0
            || self.child_memory_bytes == 0
            || self.max_line_bytes == 0
            || self.timeout.is_zero()
        {
            return Err(
                Condition::InvalidConfiguration.with_message("extractor limits must be positive")
            );
        }
        let parser = u64::try_from(self.max_line_bytes)?
            .checked_mul(16)
            .and_then(|n| n.checked_add(16 * 1024 * 1024))
            .context("extractor parent memory overflows")?;
        self.child_memory_bytes
            .checked_add(child::GUARDIAN_MEMORY_BYTES)
            .and_then(|n| n.checked_add(parser))
            .context("extractor memory overflows")
    }
}

/// Decode into the unpublished generation using the owning job's locks.
struct XsraExtractor<'a> {
    archive: &'a ManifestArtifact,
    options: &'a XsraOptions,
    fence: &'a Fence<'a>,
    keepalives: [&'a File; 2],
}

fn request(cpu: u64, memory: u64, path: &Path, bytes: u64) -> ResourceRequest {
    ResourceRequest::on_disk(cpu, memory, path.into(), bytes)
}
fn resolve(path: &Path) -> Result<PathBuf> {
    if path.components().count() > 1 || path.is_absolute() {
        return fs::canonicalize(path)
            .context("xsra executable does not exist")
            .map_err(|error| tag(error, Condition::InvalidConfiguration));
    }
    let paths = std::env::var_os("PATH").ok_or_else(|| {
        Condition::InvalidConfiguration.with_message("xsra unavailable: PATH is unset")
    })?;
    for dir in std::env::split_paths(&paths).filter(|p| p.is_absolute()) {
        let candidate = dir.join(path);
        if candidate.is_file() {
            return Ok(fs::canonicalize(candidate)?);
        }
    }
    Err(Condition::InvalidConfiguration.with_message(
        "xsra unavailable: install the qualified 0.2.29 tool or configure its executable path",
    ))
}

/// Check the witnessed bytes and the currently configured/PATH-selected tool.
/// A symlink can select a different executable while its old target stays intact.
fn tool_current(options: &XsraOptions, tool: &ManifestArtifact, fence: &Fence<'_>) -> Result<bool> {
    if !tool.matches_file_checked(fence)? {
        return Ok(false);
    }
    let selected = options.executable_path()?;
    if selected == Path::new(&tool.path) {
        return Ok(true);
    }
    let Some(path) = selected.to_str() else {
        return Ok(false);
    };
    let mut current = tool.clone();
    current.path = path.to_owned();
    current.matches_file_checked(fence)
}
fn freeze(source: &ManifestArtifact, path: &Path, fence: &Fence<'_>) -> Result<()> {
    let mut file = OpenOptions::new().write(true).create_new(true).open(path)?;
    source.copy_into(&mut file, fence)?;
    Ok(file.sync_all()?)
}

struct OutputFile {
    file: File,
    path: PathBuf,
    kind: ArtifactKind,
    bytes: u64,
    digest: Sha256,
}

impl OutputFile {
    fn witness(&self, fence: &Fence<'_>) -> Result<ManifestArtifact> {
        use rnaa_runtime::file_identity::same_observation;

        fence.poll()?;
        let written = self.file.metadata()?;
        let named = self.path.symlink_metadata().map_err(|error| {
            if error.kind() == std::io::ErrorKind::NotFound {
                tag(error.into(), Condition::InputChanged)
            } else {
                error.into()
            }
        })?;
        if written.len() != self.bytes || !named.is_file() || !same_observation(&written, &named) {
            return Err(Condition::InputChanged.with_message(format_args!(
                "extracted FASTQ changed before publication: {}",
                self.path.display()
            )));
        }
        Ok(ManifestArtifact::from_sha256(
            self.kind.as_str(),
            &self.path,
            hex::encode(self.digest.clone().finalize()),
            self.bytes,
        ))
    }
}

struct Output {
    files: Vec<OutputFile>,
    claim: ResourceReservation,
    remaining: u64,
    window: u64,
    dirty: u64,
}
impl Output {
    fn open(
        run: &RunRecord,
        directory: &Path,
        claim: ResourceReservation,
        max_output_bytes: u64,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        fence.poll()?;
        fs::create_dir_all(
            directory
                .parent()
                .context("extraction output has no parent")?,
        )?;
        if let Err(error) = fs::create_dir(directory) {
            let exists = error.kind() == std::io::ErrorKind::AlreadyExists;
            let error = anyhow::Error::new(error).context(format!(
                "failed to create extraction directory {}",
                directory.display()
            ));
            return Err(if exists {
                tag(error, Condition::InputChanged)
            } else {
                error
            });
        }
        let roles = if run.library_layout == LibraryLayout::Paired {
            &[
                (ArtifactKind::FastqR1, "_R1"),
                (ArtifactKind::FastqR2, "_R2"),
            ][..]
        } else {
            &[(ArtifactKind::FastqSingle, "")][..]
        };
        let files = roles
            .iter()
            .map(|&(kind, suffix)| {
                let path = directory.join(format!("{}{suffix}.fastq", run.run_accession));
                let file = OpenOptions::new()
                    .write(true)
                    .create_new(true)
                    .open(&path)?;
                Ok(OutputFile {
                    file,
                    path,
                    kind,
                    bytes: 0,
                    digest: Sha256::new(),
                })
            })
            .collect::<std::io::Result<Vec<_>>>()?;
        Ok(Self {
            files,
            claim,
            remaining: max_output_bytes,
            window: WINDOW.min(max_output_bytes),
            dirty: 0,
        })
    }

    fn promise(&mut self, window: u64) -> Result<()> {
        let mut proposal = self.claim.snapshot().requested.clone();
        proposal.disks[0].bytes = window
            .checked_add(META)
            .context("extractor output promise overflows")?;
        if let Some(wait) = self.claim.try_resize(proposal)? {
            return Err(Condition::ResourceRefused.with_message(format_args!(
                "xsra output cannot reserve its next write window: {} requested {}, available {}; safely free capacity and retry",
                wait.resource,
                wait.requested,
                wait.available
            )));
        }
        self.window = window;
        self.dirty = 0;
        Ok(())
    }
    fn write(&mut self, role: usize, bytes: &[u8]) -> Result<()> {
        if bytes.len() as u64 > self.remaining {
            return Err(Condition::ResourceRefused
                .with_message("extracted FASTQ output exceeds max_output_bytes"));
        }
        for chunk in bytes.chunks(65536) {
            if self.window < chunk.len() as u64 {
                self.promise(WINDOW.min(self.remaining))?;
            }
            if self.window < chunk.len() as u64 {
                return Err(Condition::ResourceRefused
                    .with_message("extracted FASTQ output exceeds its write window"));
            }
            let output = &mut self.files[role];
            output.file.write_all(chunk)?;
            output.digest.update(chunk);
            output.bytes += chunk.len() as u64;
            self.remaining -= chunk.len() as u64;
            self.window -= chunk.len() as u64;
            self.dirty += chunk.len() as u64;
            // Files are unbuffered: promised bytes are reduced only after their
            // writes are visible. At most 64 KiB remains conservatively charged.
            if self.dirty >= 65536 || self.window == 0 {
                self.promise(self.window)?;
            }
        }
        Ok(())
    }
}
#[derive(serde::Serialize)]
struct ExtractManifest<'a> {
    schema_version: u32,
    stage: &'static str,
    id: &'a str,
    request: &'a StageRequest<ExtractSettings>,
    request_sha256: &'a str,
    input_artifacts: [&'a ManifestArtifact; 1],
    output_artifacts: &'a [ManifestArtifact],
    execution_metrics: rnaa_runtime::metrics::Execution,
    execution: ExtractExecution,
}

#[derive(serde::Serialize)]
struct ExtractExecution {
    records: u64,
    spots: u64,
    output_bytes: u64,
    max_output_bytes: u64,
    child_memory_bytes: u64,
    process: child::ProcessStats,
}

#[derive(serde::Serialize)]
struct ExtractSettings {
    layout: LibraryLayout,
    biological_only: bool,
    all_spots: bool,
    threads: u32,
    header_revision: u32,
    read_name_prefix: String,
}

/// Keep the admitted CPU and memory while updating the phase's disk promise.
fn resize_phase(
    claim: &mut ResourceReservation,
    request: ResourceRequest,
    fence: &Fence<'_>,
) -> Result<()> {
    fence.poll()?;
    let mut next = claim.snapshot().requested.clone();
    if request.cpu_threads > next.cpu_threads || request.memory_bytes > next.memory_bytes {
        return Err(Condition::ResourceRefused
            .with_message("extraction exceeds its admitted execution envelope"));
    }
    next.disks = request.disks;
    if let Some(wait) = claim.try_resize(next)? {
        return Err(Condition::ResourceRefused.with_message(format_args!(
            "extraction cannot reserve its next disk phase: {} requested {}, available {}",
            wait.resource, wait.requested, wait.available,
        )));
    }
    fence.poll()
}

struct FrozenInputs {
    _directory: tempfile::TempDir,
    executable: PathBuf,
    archive: PathBuf,
    settings: PathBuf,
}

impl FrozenInputs {
    fn command(&self) -> child::GuardedCommand {
        let mut command = child::GuardedCommand::new(&self.executable);
        command
            .env_remove("KLIB_CONFIG")
            .env_remove("VDBCONFIG")
            .env_remove("NCBI_VDB_CONFIG")
            .env("VDB_CONFIG", &self.settings)
            .env("NCBI_SETTINGS", &self.settings)
            .env("NCBI_HOME", self.settings.parent().unwrap());
        command
    }
}

struct NativeExecution<'a> {
    launcher: child::GuardianLaunch,
    fence: Fence<'a>,
    keepalives: [&'a File; 2],
    memory: u64,
    started: Instant,
    timeout: Duration,
}

impl NativeExecution<'_> {
    fn run(
        &self,
        command: &child::GuardedCommand,
        proof: &File,
        consume: impl FnMut(&[u8]) -> Result<()>,
    ) -> Result<child::ProcessStats> {
        let [maintenance, writer] = self.keepalives;
        child::supervise_guarded(
            command,
            &self.launcher,
            &[maintenance, writer, proof],
            self.memory,
            self.timeout.saturating_sub(self.started.elapsed()),
            &self.fence,
            consume,
        )
    }

    fn capture(&self, command: &child::GuardedCommand, proof: &File) -> Result<Vec<u8>> {
        let mut data = Vec::new();
        self.run(command, proof, |chunk| {
            if data.len() + chunk.len() > 65536 {
                return Err(
                    Condition::ResourceRefused.with_message("xsra control output exceeds 64 KiB")
                );
            }
            data.extend_from_slice(chunk);
            Ok(())
        })?;
        Ok(data)
    }
}

impl XsraExtractor<'_> {
    fn execute_admitted(
        &self,
        run: &RunRecord,
        paths: &ProjectPaths,
        mut claim: ResourceReservation,
        tool: &ManifestArtifact,
        scientific_request: &StageRequest<ExtractSettings>,
        digest: &str,
    ) -> Result<Vec<ManifestArtifact>> {
        let measurement = rnaa_runtime::metrics::Measurement::start();
        let memory = self.options.memory_bytes()?;
        let output_dir = paths.extract_run_dir(&run.run_accession);
        let output_root = output_dir
            .parent()
            .context("extraction output has no parent")?;
        let started = Instant::now();
        let timeout = self.options.timeout;
        let fence = self.fence.with_deadline(started, timeout, &|| {
            Condition::ResourceRefused
                .with_message("SRA extraction exceeded its execution deadline")
        });
        fence.poll()?;
        let launcher = self
            .options
            .guardian
            .clone()
            .map_or_else(child::GuardianLaunch::current, Ok)?;
        let native = NativeExecution {
            launcher,
            fence,
            keepalives: self.keepalives,
            memory: self.options.child_memory_bytes,
            started,
            timeout,
        };
        let fence = &native.fence;

        let frozen = self.freeze_inputs(output_root, tool, &mut claim, fence)?;
        let (total, decoder) = self.probe(run, &frozen, output_root, &native, &mut claim)?;
        let window = WINDOW.min(self.options.max_output_bytes);
        resize_phase(
            &mut claim,
            request(3, memory, output_root, window + META),
            fence,
        )?;
        let output = Output::open(
            run,
            &output_dir,
            claim,
            self.options.max_output_bytes,
            fence,
        )?;
        let (output, execution) = self.decode(&frozen, &native, total, decoder, output)?;
        let mut witnesses = Vec::with_capacity(output.files.len() + 1);
        for file in &output.files {
            witnesses.push(file.witness(fence)?);
        }

        // The frozen inputs authenticate the bytes consumed by the decoder.
        // Publication rechecks the current archive and tool under its allowance.
        fence.check_now()?;
        // Private frozen inputs/tool/settings are never part of result artifacts.
        drop(frozen);
        fence.poll()?;
        let manifest = ExtractManifest {
            schema_version: 1,
            stage: "extract",
            id: &run.run_accession,
            request: scientific_request,
            request_sha256: digest,
            input_artifacts: [self.archive],
            output_artifacts: &witnesses,
            execution_metrics: measurement.execution(),
            execution,
        };
        let manifest_path = output_dir.join("rnaa_extract_manifest.json");
        witnesses.push(ManifestArtifact::write_json_checked(
            ArtifactKind::Manifest.as_str(),
            &manifest_path,
            &manifest,
            Some(META),
            fence,
        )?);
        drop(output);
        Ok(witnesses)
    }

    fn freeze_inputs(
        &self,
        output_root: &Path,
        tool: &ManifestArtifact,
        claim: &mut ResourceReservation,
        fence: &Fence<'_>,
    ) -> Result<FrozenInputs> {
        let (exe, bytes) = self.options.resolve_executable()?;
        if exe != Path::new(&tool.path) || bytes != tool.bytes {
            return Err(Condition::InputChanged
                .with_message("extractor identity changed after request admission"));
        }
        let freeze_bytes = self
            .archive
            .bytes
            .checked_add(bytes)
            .and_then(|n| n.checked_add(META))
            .context("extractor freeze bytes overflow")?;
        resize_phase(
            claim,
            request(1, 64 * 1024 * 1024, output_root, freeze_bytes),
            fence,
        )?;
        fs::create_dir_all(output_root)?;
        let directory = tempfile::Builder::new()
            .prefix(".xsra-")
            .tempdir_in(output_root)?;
        let executable = directory.path().join("xsra");
        let archive = directory.path().join("archive.sra");
        let settings = directory.path().join("offline.kfg");
        // The copy verifies the exact bytes recorded by request planning.
        freeze(tool, &executable, fence)?;
        freeze(self.archive, &archive, fence)?;
        fs::write(&settings, OFFLINE)?;
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            fs::set_permissions(&executable, fs::Permissions::from_mode(0o500))?;
            fs::set_permissions(&archive, fs::Permissions::from_mode(0o400))?;
        }
        Ok(FrozenInputs {
            _directory: directory,
            executable,
            archive,
            settings,
        })
    }

    fn probe(
        &self,
        run: &RunRecord,
        frozen: &FrozenInputs,
        output_root: &Path,
        native: &NativeExecution<'_>,
        claim: &mut ResourceReservation,
    ) -> Result<(u64, stream::Decoder)> {
        resize_phase(
            claim,
            request(
                3,
                self.options
                    .child_memory_bytes
                    .checked_add(child::GUARDIAN_MEMORY_BYTES)
                    .and_then(|n| n.checked_add(1024 * 1024))
                    .context("extractor probe memory overflows")?,
                output_root,
                META,
            ),
            &native.fence,
        )?;
        let proof = claim.child_keepalive()?;
        let version = native.capture(frozen.command().arg("--version"), &proof)?;
        if !std::str::from_utf8(&version).is_ok_and(|version| version.trim() == SUPPORTED) {
            return Err(Condition::InvalidConfiguration.with_message(format_args!(
                "unsupported xsra version; this adapter is qualified for {SUPPORTED}"
            )));
        }
        let data = native.capture(
            frozen
                .command()
                .args(["describe", "--limit", "1", "--"])
                .arg(&frozen.archive),
            &proof,
        )?;
        #[derive(serde::Deserialize)]
        struct Description {
            total_spots: u64,
        }
        let total = serde_json::from_slice::<Description>(&data)
            .context("invalid xsra description")
            .map_err(|error| tag(error, Condition::InvalidInput))?
            .total_spots;
        let decoder = stream::Decoder::new(
            &run.run_accession,
            run.library_layout,
            total,
            self.options.max_line_bytes,
        )?;
        Ok((total, decoder))
    }

    fn decode(
        &self,
        frozen: &FrozenInputs,
        native: &NativeExecution<'_>,
        total: u64,
        mut decoder: stream::Decoder,
        mut output: Output,
    ) -> Result<(Output, ExtractExecution)> {
        let proof = output.claim.child_keepalive()?;
        let stats = native.run(
            frozen
                .command()
                .args([
                    "dump",
                    "--format",
                    "q",
                    "--compression",
                    "u",
                    "--threads",
                    "1",
                    "--skip-technical",
                    "--min-read-len",
                    "0",
                    "--",
                ])
                .arg(&frozen.archive),
            &proof,
            |chunk| {
                native.fence.poll()?;
                decoder.feed(chunk, &mut |role, bytes| output.write(role, bytes))
            },
        )?;
        let records = decoder.finish()?;
        for file in &output.files {
            native.fence.poll()?;
            file.file.sync_all()?;
        }
        output.promise(0)?;
        let execution = ExtractExecution {
            records,
            spots: total,
            output_bytes: self.options.max_output_bytes - output.remaining,
            max_output_bytes: self.options.max_output_bytes,
            child_memory_bytes: self.options.child_memory_bytes,
            process: stats,
        };
        Ok((output, execution))
    }
}

fn scientific_request(
    run: &RunRecord,
    archive: &ManifestArtifact,
    tool: &ManifestArtifact,
) -> StageRequest<ExtractSettings> {
    let mut input = InputIdentity::from(archive);
    input.name = "archive.sra".into(); // Filename aliases do not change the decoded source.
    StageRequest::new(
        "extract",
        1,
        ExtractSettings {
            layout: run.library_layout,
            biological_only: true,
            all_spots: true,
            threads: 1,
            header_revision: 1,
            read_name_prefix: run.run_accession.clone(),
        },
    )
    .with_engines(BTreeMap::from([
        ("xsra".into(), "0.2.29".into()),
        ("xsra_executable_sha256".into(), tool.checksum.clone()),
    ]))
    .with_inputs(vec![input])
}

fn validate_inputs(run: &RunRecord, archive: &ManifestArtifact) -> Result<()> {
    if run.run_accession.is_empty()
        || run.run_accession.len() > 240
        || !run
            .run_accession
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b))
        || !matches!(
            run.library_layout,
            LibraryLayout::Single | LibraryLayout::Paired
        )
        || !matches!(
            Path::new(&run.run_accession).components().next(),
            Some(Component::Normal(_))
        )
        || Path::new(&run.run_accession).components().count() != 1
    {
        return Err(Condition::InvalidInput.with_message(
            "extraction requires a safe run ID and a declared single/paired layout",
        ));
    }
    if archive.kind != "SRA"
        || archive.bytes == 0
        || archive.checksum_type != "sha256"
        || !fs::metadata(&archive.path)?.is_file()
    {
        return Err(Condition::InvalidInput
            .with_message("extraction requires one witnessed local SRA file"));
    }
    Ok(())
}
