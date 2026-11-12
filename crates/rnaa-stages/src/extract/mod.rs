//! Resource-admitted xsra adapter. Callers supply a private attempt root and a
//! verified archive witness; generation publication/reuse belongs to orchestration.
use rnaa_core::subprocess as child;
mod owned;
mod source;
mod stream;
use anyhow::{Context, Result, bail};
pub use owned::{EXTRACTION_SOURCE_STAGE, extract_owned, select_source_owned};
use rnaa_core::{
    LibraryLayout, ManifestArtifact, ProjectPaths, RunRecord, VerifiedFile,
    fingerprint::{InputIdentity, StageRequest},
    model::ArtifactKind,
    resources::{DiskRequest, ExecutionResources, ResourceRequest, ResourceReservation},
    traits::Extractor,
    util::write_json_pretty_checked,
};
pub use source::{ExtractionSource, ExtractionValidation};
use std::{
    collections::BTreeMap,
    fs::{self, File, OpenOptions},
    io::{Read, Write},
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
impl Default for XsraOptions {
    fn default() -> Self {
        Self {
            executable: "xsra".into(),
            guardian: None,
            max_output_bytes: 64 * 1024 * 1024 * 1024,
            child_memory_bytes: 512 * 1024 * 1024,
            max_line_bytes: 1024 * 1024,
            timeout: Duration::from_secs(86400),
            max_cpu_threads: 3,
        }
    }
}
impl XsraOptions {
    pub fn from_config(config: &rnaa_core::ExtractionConfig) -> Result<Self> {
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
        let path = resolve(&self.executable)?;
        let meta = fs::metadata(&path)?;
        if !meta.is_file() || meta.len() == 0 || meta.len() > 256 * 1024 * 1024 {
            bail!("xsra executable must be a regular file within the supported size envelope");
        }
        Ok(path)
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
            bail!("extractor limits must be positive");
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

/// This adapter never discovers/adopts files by location or overwrites an attempt.
/// `paths.extract_run_dir(run)` must be private unpublished work. Returned files are
/// not published scientific results until an owned generation seals/commits them.
pub struct XsraExtractor<'a> {
    archive: &'a ManifestArtifact,
    options: &'a XsraOptions,
    resources: &'a ExecutionResources,
    check: &'a (dyn Fn() -> Result<()> + Send + Sync),
    keepalives: Vec<&'a File>,
}
impl<'a> XsraExtractor<'a> {
    pub fn new(
        archive: &'a ManifestArtifact,
        options: &'a XsraOptions,
        resources: &'a ExecutionResources,
        check: &'a (dyn Fn() -> Result<()> + Send + Sync),
    ) -> Self {
        Self {
            archive,
            options,
            resources,
            check,
            keepalives: Vec::new(),
        }
    }
    /// Add an owning generation/cleanup pin that must survive abrupt parent death.
    pub fn with_keepalive(mut self, proof: &'a File) -> Self {
        self.keepalives.push(proof);
        self
    }
}
fn request(cpu: u64, memory: u64, path: &Path, bytes: u64) -> ResourceRequest {
    ResourceRequest {
        cpu_threads: cpu,
        memory_bytes: memory,
        disks: vec![DiskRequest {
            path: path.into(),
            bytes,
        }],
    }
}
fn resolve(path: &Path) -> Result<PathBuf> {
    if path.components().count() > 1 || path.is_absolute() {
        return fs::canonicalize(path).context("xsra executable does not exist");
    }
    let paths = std::env::var_os("PATH").context("xsra unavailable: PATH is unset")?;
    for dir in std::env::split_paths(&paths).filter(|p| p.is_absolute()) {
        let candidate = dir.join(path);
        if candidate.is_file() {
            return Ok(fs::canonicalize(candidate)?);
        }
    }
    bail!("xsra unavailable: install the qualified 0.2.29 tool or configure its executable path")
}

/// Check the witnessed bytes and the currently configured/PATH-selected tool.
/// A symlink can select a different executable while its old target stays intact.
fn tool_current(
    options: &XsraOptions,
    tool: &ManifestArtifact,
    check: &impl Fn() -> Result<()>,
) -> Result<bool> {
    if !tool.matches_file_checked(check)? {
        return Ok(false);
    }
    let selected = options.executable_path()?;
    if selected == Path::new(&tool.path) {
        return Ok(true);
    }
    let current =
        ManifestArtifact::snapshot_exact_checked("EXTRACTOR", &selected, tool.bytes, check)?;
    Ok(current.checksum_type == tool.checksum_type && current.checksum == tool.checksum)
}
fn freeze(source: &ManifestArtifact, path: &Path, check: &impl Fn() -> Result<()>) -> Result<()> {
    let mut reader = source.reader_checked(check)?;
    let mut file = OpenOptions::new().write(true).create_new(true).open(path)?;
    let mut buffer = [0_u8; 65536];
    loop {
        check()?;
        let n = reader.read(&mut buffer)?;
        if n == 0 {
            break;
        }
        file.write_all(&buffer[..n])?;
    }
    reader.finish()?;
    file.sync_all()?;
    Ok(())
}
fn command(exe: &Path, config: &Path) -> child::GuardedCommand {
    let mut command = child::GuardedCommand::new(exe);
    command
        .env_remove("KLIB_CONFIG")
        .env_remove("VDBCONFIG")
        .env_remove("NCBI_VDB_CONFIG")
        .env("VDB_CONFIG", config)
        .env("NCBI_SETTINGS", config)
        .env("NCBI_HOME", config.parent().unwrap());
    command
}
fn capture(
    command: &child::GuardedCommand,
    launcher: &child::GuardianLaunch,
    keepalive: &[&File],
    memory: u64,
    timeout: Duration,
    check: &dyn Fn() -> Result<()>,
) -> Result<Vec<u8>> {
    let mut data = Vec::new();
    child::supervise_guarded(
        command,
        launcher,
        keepalive,
        memory,
        timeout,
        check,
        |chunk| {
            if data.len() + chunk.len() > 65536 {
                bail!("xsra control output exceeds 64 KiB");
            }
            data.extend_from_slice(chunk);
            Ok(())
        },
    )?;
    Ok(data)
}

struct Output {
    files: Vec<File>,
    paths: Vec<PathBuf>,
    claim: ResourceReservation,
    remaining: u64,
    window: u64,
    dirty: u64,
    written: u64,
}
impl Output {
    fn promise(&mut self, window: u64) -> Result<()> {
        let mut proposal = self.claim.snapshot().requested.clone();
        proposal.disks[0].bytes = window
            .checked_add(META)
            .context("extractor output promise overflows")?;
        if let Some(wait) = self.claim.try_resize(proposal)? {
            bail!(
                "xsra output cannot reserve its next write window: {} requested {}, available {}; safely free capacity and retry",
                wait.resource,
                wait.requested,
                wait.available
            );
        }
        self.window = window;
        self.dirty = 0;
        Ok(())
    }
    fn write(&mut self, role: usize, bytes: &[u8]) -> Result<()> {
        if bytes.len() as u64 > self.remaining {
            bail!("extracted FASTQ output exceeds max_output_bytes");
        }
        for chunk in bytes.chunks(65536) {
            if self.window < chunk.len() as u64 {
                self.promise(WINDOW.min(self.remaining))?;
            }
            if self.window < chunk.len() as u64 {
                bail!("extracted FASTQ output exceeds its write window");
            }
            self.files[role].write_all(chunk)?;
            self.remaining -= chunk.len() as u64;
            self.window -= chunk.len() as u64;
            self.written += chunk.len() as u64;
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
struct CompletedExtraction {
    files: Vec<VerifiedFile>,
    request: StageRequest<serde_json::Value>,
    tool: ManifestArtifact,
    manifest: ManifestArtifact,
}

/// Owned workflows admit metadata and this complete execution envelope together.
/// Standalone callers retain separate phase admission. Visible frozen bytes are
/// released from the promise before reserving output windows.
struct AdmissionEnvelope<'a> {
    resources: &'a ExecutionResources,
    bundled: bool,
    execution: Option<ResourceReservation>,
}
impl AdmissionEnvelope<'_> {
    fn reserve(
        &mut self,
        phase: &str,
        request: ResourceRequest,
        check: &impl Fn() -> Result<()>,
    ) -> Result<ResourceReservation> {
        if let Some(mut held) = self.execution.take() {
            check()?;
            if request.cpu_threads > held.snapshot().requested.cpu_threads
                || request.memory_bytes > held.snapshot().requested.memory_bytes
            {
                bail!("extraction exceeds its admitted execution envelope");
            }
            let mut next = held.snapshot().requested.clone();
            next.disks = request.disks;
            if let Some(wait) = held.try_resize(next)? {
                bail!(
                    "extraction cannot reserve its next disk phase: {} requested {}, available {}",
                    wait.resource,
                    wait.requested,
                    wait.available
                );
            }
            check()?;
            return Ok(held);
        }
        if self.bundled {
            bail!("extraction execution envelope was already consumed");
        }
        self.resources.reserve(phase, request, check)
    }
    fn finish(&mut self, held: ResourceReservation) {
        if self.bundled {
            self.execution = Some(held);
        } else {
            drop(held);
        }
    }
}

impl Extractor for XsraExtractor<'_> {
    fn ensure_fastq(&self, run: &RunRecord, paths: &ProjectPaths) -> Result<Vec<VerifiedFile>> {
        Ok(self.execute(run, paths)?.files)
    }
}

impl XsraExtractor<'_> {
    fn execute(&self, run: &RunRecord, paths: &ProjectPaths) -> Result<CompletedExtraction> {
        self.execute_admitted(run, paths, None)
    }

    fn execute_admitted(
        &self,
        run: &RunRecord,
        paths: &ProjectPaths,
        execution: Option<ResourceReservation>,
    ) -> Result<CompletedExtraction> {
        let memory = self.options.memory_bytes()?;
        validate_inputs(run, self.archive)?;
        if self.options.max_cpu_threads < 3 {
            bail!(
                "SRA decoding needs a worker budget of at least 3 (native tool, guardian and parent)"
            );
        }
        let mut admission = AdmissionEnvelope {
            resources: self.resources,
            bundled: execution.is_some(),
            execution,
        };
        let output_dir = paths.extract_run_dir(&run.run_accession);
        let output_root = output_dir
            .parent()
            .context("extraction output has no parent")?;
        let started = Instant::now();
        let check = || {
            (self.check)()?;
            if started.elapsed() >= self.options.timeout {
                bail!("SRA extraction exceeded its execution deadline");
            }
            Ok(())
        };
        check()?;
        let launcher = self
            .options
            .guardian
            .clone()
            .map_or_else(child::GuardianLaunch::current, Ok)?;
        let remaining = || self.options.timeout.saturating_sub(started.elapsed());
        let exe = resolve(&self.options.executable)?;
        let bytes = fs::metadata(&exe)?.len();
        if bytes == 0 || bytes > 256 * 1024 * 1024 {
            bail!("xsra executable size is outside the supported envelope");
        }
        let freeze_bytes = self
            .archive
            .bytes
            .checked_add(bytes)
            .and_then(|n| n.checked_add(META))
            .context("extractor freeze bytes overflow")?;
        let frozen = admission.reserve(
            "freeze",
            request(1, 64 * 1024 * 1024, output_root, freeze_bytes),
            &check,
        )?;
        let tool = ManifestArtifact::snapshot_exact_checked("EXTRACTOR", &exe, bytes, &check)?;
        fs::create_dir_all(output_root)?;
        let work = tempfile::Builder::new()
            .prefix(".xsra-")
            .tempdir_in(output_root)?;
        let private_exe = work.path().join("xsra");
        let private_archive = work.path().join("archive.sra");
        let settings = work.path().join("offline.kfg");
        freeze(&tool, &private_exe, &check)?;
        freeze(self.archive, &private_archive, &check)?;
        fs::write(&settings, OFFLINE)?;
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            fs::set_permissions(&private_exe, fs::Permissions::from_mode(0o500))?;
            fs::set_permissions(&private_archive, fs::Permissions::from_mode(0o400))?;
        }
        admission.finish(frozen);
        let _probe = admission.reserve(
            "probe",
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
            &check,
        )?;
        let probe_proof = _probe.child_keepalive()?;
        let mut probe_keepalive = self.keepalives.clone();
        probe_keepalive.push(&probe_proof);
        let version = capture(
            command(&private_exe, &settings).arg("--version"),
            &launcher,
            &probe_keepalive,
            self.options.child_memory_bytes,
            remaining(),
            &check,
        )?;
        if std::str::from_utf8(&version)?.trim() != SUPPORTED {
            bail!("unsupported xsra version; this adapter is qualified for {SUPPORTED}");
        }
        let data = capture(
            command(&private_exe, &settings)
                .args(["describe", "--limit", "1", "--"])
                .arg(&private_archive),
            &launcher,
            &probe_keepalive,
            self.options.child_memory_bytes,
            remaining(),
            &check,
        )?;
        #[derive(serde::Deserialize)]
        struct Description {
            total_spots: u64,
        }
        let total = serde_json::from_slice::<Description>(&data)
            .context("invalid xsra description")?
            .total_spots;
        let mut decoder = stream::Decoder::new(
            &run.run_accession,
            run.library_layout,
            total,
            self.options.max_line_bytes,
        )?;
        drop(probe_keepalive);
        drop(probe_proof);
        admission.finish(_probe);
        let window = WINDOW.min(self.options.max_output_bytes);
        let claim = admission.reserve(
            "stream",
            request(3, memory, output_root, window + META),
            &check,
        )?;
        check()?;
        fs::create_dir_all(output_dir.parent().unwrap())?;
        fs::create_dir(&output_dir)
            .context("extraction output already exists; use a fresh unpublished attempt")?;
        let paired = run.library_layout == LibraryLayout::Paired;
        let names = if paired {
            vec![
                format!("{}_R1.fastq", run.run_accession),
                format!("{}_R2.fastq", run.run_accession),
            ]
        } else {
            vec![format!("{}.fastq", run.run_accession)]
        };
        let output_paths = names
            .iter()
            .map(|name| output_dir.join(name))
            .collect::<Vec<_>>();
        let files = output_paths
            .iter()
            .map(|path| OpenOptions::new().write(true).create_new(true).open(path))
            .collect::<std::io::Result<Vec<_>>>()?;
        let mut output = Output {
            files,
            paths: output_paths,
            claim,
            remaining: self.options.max_output_bytes,
            window,
            dirty: 0,
            written: 0,
        };
        let stream_proof = output.claim.child_keepalive()?;
        let mut stream_keepalive = self.keepalives.clone();
        stream_keepalive.push(&stream_proof);
        let stats = child::supervise_guarded(
            command(&private_exe, &settings)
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
                .arg(&private_archive),
            &launcher,
            &stream_keepalive,
            self.options.child_memory_bytes,
            remaining(),
            &check,
            |chunk| decoder.feed(chunk, &mut |role, bytes| output.write(role, bytes)),
        )?;
        drop(stream_keepalive);
        drop(stream_proof);
        let records = decoder.finish()?;
        for file in &output.files {
            file.sync_all()?;
        }
        output.promise(0)?;
        let kinds = if paired {
            vec![ArtifactKind::FastqR1, ArtifactKind::FastqR2]
        } else {
            vec![ArtifactKind::FastqSingle]
        };
        let mut verified = Vec::new();
        let mut witnesses = Vec::new();
        for (path, kind) in output.paths.iter().zip(kinds) {
            let witness = ManifestArtifact::snapshot_checked(kind.as_str(), path, &check)?;
            verified.push(VerifiedFile {
                artifact_kind: kind,
                path: path.clone(),
                checksum_type: witness.checksum_type.clone(),
                checksum: witness.checksum.clone(),
                bytes: witness.bytes,
                integrity_source: "xsra-full-biological-spot-validation-v1".into(),
            });
            witnesses.push(witness);
        }
        let plan = crate::fastq::FastqPlan::inspect(
            run.library_layout,
            &verified,
            crate::fastq::FastqLimits {
                max_line_bytes: self.options.max_line_bytes,
                max_decoded_bytes: Some(self.options.max_output_bytes),
                max_staging_bytes: Some(0),
            },
            &check,
        )?;
        drop(plan);
        let request = scientific_request(run, self.archive, &tool);
        // Frozen copies prove consumed bytes. Current source/tool identity must
        // also remain valid for the caller's subsequent publication decision.
        if !self.archive.matches_file_checked(&check)?
            || !tool_current(self.options, &tool, &check)?
        {
            bail!("SRA source or extractor changed during extraction; retry with a fresh request");
        }
        // Private frozen inputs/tool/settings are never part of result artifacts.
        drop(work);
        check()?;
        let manifest = serde_json::json!({"schema_version":1,"stage":"extract","id":run.run_accession,"request":request,"request_sha256":request.digest()?,"input_artifacts":[self.archive],"output_artifacts":witnesses,"execution":{"records":records,"spots":total,"output_bytes":output.written,"max_output_bytes":self.options.max_output_bytes,"child_memory_bytes":self.options.child_memory_bytes,"process":stats}});
        if serde_json::to_vec_pretty(&manifest)?.len() as u64 > META {
            bail!("extraction manifest exceeds its reserved metadata allowance");
        }
        let manifest_path = output_dir.join("rnaa_extract_manifest.json");
        write_json_pretty_checked(&manifest_path, &manifest, Some(META), &check)?;
        let manifest = ManifestArtifact::snapshot_checked("MANIFEST", &manifest_path, &check)?;
        drop(output);
        Ok(CompletedExtraction {
            files: verified,
            request,
            tool,
            manifest,
        })
    }
}

fn scientific_request(
    run: &RunRecord,
    archive: &ManifestArtifact,
    tool: &ManifestArtifact,
) -> StageRequest<serde_json::Value> {
    let mut input = InputIdentity::from(archive);
    input.name = "archive.sra".into(); // Filename aliases do not change the decoded source.
    StageRequest {
        schema_version: 1,
        stage: "extract".into(),
        algorithm_version: 1,
        engines: BTreeMap::from([
            ("xsra".into(), "0.2.29".into()),
            ("xsra_executable_sha256".into(), tool.checksum.clone()),
        ]),
        parameters: serde_json::json!({"layout":run.library_layout,"biological_only":true,"all_spots":true,"threads":1,"header_revision":1,"read_name_prefix":run.run_accession}),
        inputs: vec![input],
        dependencies: Default::default(),
    }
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
        bail!("extraction requires a safe run ID and a declared single/paired layout");
    }
    if archive.kind != "SRA"
        || archive.bytes == 0
        || archive.checksum_type != "sha256"
        || !fs::metadata(&archive.path)?.is_file()
    {
        bail!("extraction requires one witnessed local SRA file");
    }
    Ok(())
}
