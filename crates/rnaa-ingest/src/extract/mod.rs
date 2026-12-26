//! Resource-admitted xsra adapter. Callers supply a private attempt root and a
//! verified archive witness; generation publication/reuse belongs to orchestration.
use rnaa_storage::subprocess as child;
mod description;
mod output;
mod owned;
mod references;
mod source;
mod split;
mod stream;
use crate::joined::{JoinedMates, Library, warn_single};
use crate::preprocess::streamed::{MateReader, Staging, Trimmed, Trimmer};
use anyhow::{Context, Result};
use description::Description;
use output::{Output, OutputLimits, WINDOW};
pub use owned::{ReadDemand, extract_owned};
use references::{ReferenceSequence, References};
use rnaa_storage::{
    Fence, LibraryLayout, ManifestArtifact, ProjectPaths, RunRecord,
    error::{Condition, Need, needs, tag},
    fingerprint::{InputIdentity, StageRequest},
    model::ArtifactKind,
    resources::{ResourceRequest, ResourceReservation},
    util::HashingWriter,
};
pub use source::{ExtractionSource, ExtractionValidation, selected_archive};
use std::{
    collections::BTreeMap,
    fs::{self, File, OpenOptions},
    io::Write,
    path::{Component, Path, PathBuf},
    time::{Duration, Instant},
};
pub use stream::IncompleteSpot;
use stream::SkippedSpots;

const META: u64 = 4 * 1024 * 1024;
const SUPPORTED: &str = "xsra 0.2.29";
const OFFLINE: &str = "/repository/remote/disabled = \"true\"\n/repository/site/disabled = \"true\"\n/repository/user/disabled = \"true\"\n";
/// Reference sequences of an aligned archive come from RNAA. Bases are also
/// checked against the checksums that the archive stores for them.
const LOCAL_REFERENCES: &str = "/repository/site/disabled = \"true\"\n/repository/user/disabled = \"true\"\n/repository/remote/main/SDL.2/resolver-cgi = ";
const MISSING_REFERENCE: &str = "while opening manager within virtual file system module";
/// Child memory for archives that are rebuilt from reference sequences. A human
/// run of 68 million pairs, SRR10215494, reached 2.1 GB, and one of 61 million
/// single reads, SRR19378991, 4.3 GB.
const REFERENCE_MEMORY: u64 = 6 * 1024 * 1024 * 1024;

#[derive(Clone, Debug)]
pub struct XsraOptions {
    pub executable: PathBuf,
    /// Defaults to this embedding program, which must dispatch guardian mode first.
    pub guardian: Option<child::GuardianLaunch>,
    /// Zero derives the size from the archive and free disk space.
    pub max_output_bytes: u64,
    pub child_memory_bytes: u64,
    /// Serve the reference sequences of aligned archives to the decoder.
    pub fetch_references: bool,
    pub reference_cache: Option<PathBuf>,
    pub reference_resolver: String,
    /// Leave out spots that lack reads instead of failing.
    pub skip_incomplete_spots: bool,
    /// Part of the identity of extractions in older projects.
    pub allow_remote_references: bool,
    pub max_line_bytes: usize,
    pub timeout: Duration,
    /// How long to wait for disk space that others use.
    pub disk_wait: Duration,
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
            fetch_references: config.fetch_references,
            reference_cache: config.reference_cache_path(),
            reference_resolver: references::RESOLVER.into(),
            skip_incomplete_spots: config.incomplete_spots
                == rnaa_storage::config::IncompleteSpots::Skip,
            allow_remote_references: config.allow_remote_references,
            max_line_bytes: config.max_line_bytes.try_into()?,
            timeout: Duration::from_secs(config.timeout_seconds),
            disk_wait: Duration::ZERO,
            guardian: None,
            max_cpu_threads: 3,
        })
    }

    /// Decoding aligned reads needs more memory than the setting's default.
    fn for_archive(&self, archive: &ManifestArtifact) -> Result<Self> {
        let mut options = self.clone();
        if options.fetch_references && references::is_aligned(archive.path())? {
            options.child_memory_bytes = options.child_memory_bytes.max(REFERENCE_MEMORY);
        }
        Ok(options)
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
            .and_then(|n| n.checked_add(16 * 1024 * 1024 + output::BUFFER_BYTES))
            .context("extractor parent memory overflows")?;
        self.child_memory_bytes
            .checked_add(child::GUARDIAN_MEMORY_BYTES)
            .and_then(|n| n.checked_add(parser))
            .context("extractor memory overflows")
    }
}

/// Decode into the unpublished generation using the owning job's locks.
struct XsraExtractor<'a> {
    /// The run's reads are trimmed, which needs more disk space.
    trims: bool,
    db: &'a rnaa_storage::Database,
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
            .map_err(|error| {
                needs(
                    tag(error, Condition::InvalidConfiguration),
                    Need::Setting("extract.executable"),
                )
            });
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
    Err(needs(
        Condition::InvalidConfiguration.with_message(
            "xsra unavailable: install the qualified 0.2.29 tool or configure its executable path",
        ),
        Need::Setting("extract.executable"),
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
    #[serde(skip_serializing_if = "Option::is_none")]
    library: Option<Library>,
    /// Sequences that the reads of an aligned archive were rebuilt from.
    #[serde(skip_serializing_if = "<[_]>::is_empty")]
    references: &'a [ReferenceSequence],
    /// The reads went to trimming in memory and were not stored.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    streamed: bool,
    execution: ExtractExecution,
}

#[derive(serde::Serialize)]
struct ExtractExecution {
    records: u64,
    spots: u64,
    output_bytes: u64,
    /// Spots without the reads of the layout, which were left out.
    #[serde(skip_serializing_if = "SkippedSpots::is_empty")]
    skipped_spots: SkippedSpots,
    max_output_bytes: u64,
    child_memory_bytes: u64,
    #[serde(skip_serializing_if = "Option::is_none")]
    process: Option<child::ProcessStats>,
}

#[derive(serde::Serialize)]
struct ExtractSettings {
    layout: LibraryLayout,
    biological_only: bool,
    all_spots: bool,
    threads: u32,
    header_revision: u32,
    read_name_prefix: String,
    /// Present only when reads may depend on fetched reference sequences.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    remote_references: bool,
}

/// Keep the admitted CPU and memory while updating the phase's disk promise.
fn resize_phase(
    claim: &mut ResourceReservation,
    request: ResourceRequest,
    disk_wait: Duration,
    fence: &Fence<'_>,
) -> Result<()> {
    fence.poll()?;
    let mut next = claim.snapshot().requested.clone();
    if request.cpu_threads > next.cpu_threads || request.memory_bytes > next.memory_bytes {
        return Err(Condition::ResourceRefused
            .with_message("extraction exceeds its admitted execution envelope"));
    }
    next.disks = request.disks;
    if let Some(wait) = claim.resize_when_disk_allows(next, disk_wait, fence)? {
        return Err(needs(
            Condition::ResourceRefused.with_message(format_args!(
                "extraction cannot reserve its next disk phase after waiting {} s: {} requested {}, available {}",
                disk_wait.as_secs(),
                wait.resource, wait.requested, wait.available,
            )),
            Need::resource(wait.resource),
        ));
    }
    fence.poll()
}

/// Trimming that reads from the decoder instead of files.
struct Trimming<'a> {
    trimmer: &'a Trimmer,
    guard: ResourceReservation,
    directory: PathBuf,
    disk_wait: Duration,
}

impl Trimming<'_> {
    fn run(self, readers: Vec<MateReader>, fence: &Fence<'_>) -> Result<Trimmed> {
        self.trimmer
            .run(readers, &self.directory, self.guard, self.disk_wait, fence)
    }
}

/// The engine could not trim the reads as they were decoded. Extraction to
/// files and a separate trimming step decide what that means for the run.
#[derive(Debug)]
struct TrimmingFailed(String);

impl std::fmt::Display for TrimmingFailed {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(formatter, "trimming during extraction failed: {}", self.0)
    }
}

impl std::error::Error for TrimmingFailed {}

/// Missing disk space and lost ownership would also stop the longer way.
fn trimming_failed(cause: anyhow::Error, fence: &Fence<'_>) -> anyhow::Error {
    if let Err(stopped) = fence.check_now() {
        return stopped;
    }
    if rnaa_storage::error::condition(&cause) == Some(Condition::ResourceRefused) {
        return cause.context("trimming during extraction failed");
    }
    TrimmingFailed(format!("{cause:#}")).into()
}

fn reader_gone(error: &anyhow::Error) -> bool {
    error.chain().any(|cause| {
        cause
            .downcast_ref::<std::io::Error>()
            .is_some_and(|error| error.kind() == std::io::ErrorKind::BrokenPipe)
    })
}

/// Size of trimmed gzip files relative to the text of the reads, with a margin.
/// SRR22512357 has 0.22, SRR11015891 0.27 and SRR12513944 0.38.
const TRIMMED_RATIO: f64 = 0.4;

/// Say how much disk the run needs beside the results of other runs.
fn announce_disk(run: &RunRecord, archive: u64, text: Option<u64>, streamed: bool, trims: bool) {
    let Some(text) = text else {
        return;
    };
    let gigabytes = |bytes: f64| format!("{:.1} GB", bytes / 1e9);
    let mut parts = vec![(archive as f64, "archive")];
    if !streamed {
        parts.push((text as f64, "extracted reads"));
    }
    if streamed || trims {
        parts.push((text as f64 * TRIMMED_RATIO, "trimmed reads"));
    }
    eprintln!(
        "disk: {} needs about {} at its peak ({})",
        run.run_accession,
        gigabytes(parts.iter().map(|(bytes, _)| bytes).sum()),
        parts
            .iter()
            .map(|(bytes, name)| format!("{} {name}", gigabytes(*bytes)))
            .collect::<Vec<_>>()
            .join(", "),
    );
}

struct FrozenInputs {
    _directory: tempfile::TempDir,
    _names: tempfile::TempDir,
    executable: PathBuf,
    archive: PathBuf,
    settings: PathBuf,
    /// Serves an aligned archive until its decoding ends.
    references: Option<References>,
    /// The archive's identity between its verification and its decoding.
    observed: fs::Metadata,
}

impl FrozenInputs {
    fn served(&self) -> Vec<ReferenceSequence> {
        self.references
            .as_ref()
            .map_or_else(Vec::new, References::served)
    }

    /// The decoder read the archive in place. An unchanged identity proves
    /// that it read the verified bytes.
    fn verify_archive(&self, archive: &ManifestArtifact, fence: &Fence<'_>) -> Result<()> {
        let unchanged = fs::metadata(&self.archive).is_ok_and(|current| {
            rnaa_runtime::file_identity::same_observation(&self.observed, &current)
        });
        if !unchanged {
            return Err(Condition::InputChanged.with_message(format_args!(
                "archive changed during extraction: {}",
                archive.path
            )));
        }
        fence.poll()
    }

    fn command(&self) -> child::GuardedCommand {
        // VDB replaces its user settings file on the first call, so it gets one
        // of its own. The settings that RNAA relies on stay in `VDB_CONFIG`.
        let user_settings = self.settings.with_file_name("vdb-user-settings.mkfg");
        let mut command = child::GuardedCommand::new(&self.executable);
        // The decoder talks only to RNAA, and it ignores `no_proxy`.
        for name in ["http_proxy", "https_proxy", "all_proxy"] {
            command
                .env_remove(name)
                .env_remove(name.to_ascii_uppercase());
        }
        command
            .env_remove("KLIB_CONFIG")
            .env_remove("VDBCONFIG")
            .env_remove("NCBI_VDB_CONFIG")
            .env("VDB_CONFIG", &self.settings)
            .env("NCBI_SETTINGS", user_settings)
            .env("NCBI_HOME", self.settings.parent().unwrap());
        command
    }
}

struct NativeExecution<'a> {
    launcher: child::GuardianLaunch,
    fence: &'a Fence<'a>,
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
            self.fence,
            consume,
        )
    }

    /// Run the tool and explain the known failure of aligned archives.
    fn checked(
        &self,
        frozen: &FrozenInputs,
        command: &child::GuardedCommand,
        proof: &File,
        consume: impl FnMut(&[u8]) -> Result<()>,
    ) -> Result<child::ProcessStats> {
        self.run(command, proof, consume).map_err(|error| {
            if let Some(failure) = frozen
                .references
                .as_ref()
                .and_then(References::take_failure)
            {
                return failure.context("this archive stores its reads as alignments");
            }
            let text = format!("{error:#}");
            if text.contains(child::OVER_MEMORY) {
                needs(
                    error.context(
                        "xsra needs more memory than child_memory_bytes under [extract] in rnaa.toml allows",
                    ),
                    Need::resource("memory"),
                )
            } else if text.contains(MISSING_REFERENCE) {
                needs(tag(
                    error.context(
                        "this archive stores its reads as alignments and needs reference sequences from NCBI. Set fetch_references = true under [extract] in rnaa.toml to let RNAA fetch them, or download FASTQ instead",
                    ),
                    Condition::InvalidInput,
                ), Need::Setting("extract.fetch_references"))
            } else {
                error
            }
        })
    }

    fn capture(
        &self,
        frozen: &FrozenInputs,
        command: &child::GuardedCommand,
        proof: &File,
    ) -> Result<Vec<u8>> {
        let mut data = Vec::new();
        self.checked(frozen, command, proof, |chunk| {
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
        tool: Option<&ManifestArtifact>,
        (scientific_request, digest): (&StageRequest<ExtractSettings>, &str),
        trimming: Option<Trimming<'_>>,
    ) -> Result<(Vec<ManifestArtifact>, Option<Trimmed>)> {
        let measurement = rnaa_runtime::metrics::Measurement::start();
        let output_dir = paths.extract_run_dir(&run.run_accession);
        let output_root = output_dir
            .parent()
            .context("extraction output has no parent")?;
        let started = Instant::now();
        let timeout = self.options.timeout;
        let fence = self.fence.with_deadline(
            started,
            timeout,
            &(
                Condition::ResourceRefused,
                "SRA extraction exceeded its execution deadline",
            ),
        );
        fence.poll()?;
        let write = |witnesses: Vec<ManifestArtifact>,
                     joined: Option<JoinedMates>,
                     references: &[ReferenceSequence],
                     streamed: bool,
                     execution: ExtractExecution,
                     output_claim: ResourceReservation|
         -> Result<Vec<ManifestArtifact>> {
            let mut witnesses = witnesses;
            let library = joined
                .map(|joined| Library::new(self.db, run, joined))
                .transpose()?;
            if let Some(joined) = joined
                && run.library_layout == LibraryLayout::Single
            {
                warn_single(&run.run_accession, joined);
            }
            let manifest = ExtractManifest {
                schema_version: 1,
                stage: "extract",
                id: &run.run_accession,
                request: scientific_request,
                request_sha256: digest,
                input_artifacts: [self.archive],
                output_artifacts: &witnesses,
                execution_metrics: measurement.execution(),
                library,
                references,
                streamed,
                execution,
            };
            let manifest_path = output_dir.join("rnaa_extract_manifest.json");
            witnesses.push(ManifestArtifact::write_json_checked(
                ArtifactKind::Manifest.as_str(),
                &manifest_path,
                &manifest,
                Some(META),
                &fence,
            )?);
            drop(output_claim);
            Ok(witnesses)
        };
        let Some(tool) = tool else {
            let split::Split { finished, joined } =
                split::run(run, self.archive, self.options, &output_dir, claim, &fence)?;
            let records = 2 * joined.reads_per_mate;
            let execution = ExtractExecution {
                records,
                spots: records,
                output_bytes: finished.bytes,
                skipped_spots: SkippedSpots::default(),
                max_output_bytes: self.options.max_output_bytes,
                child_memory_bytes: 0,
                process: None,
            };
            let outputs = write(
                finished.artifacts,
                Some(joined),
                &[],
                false,
                execution,
                finished.claim,
            )?;
            return Ok((outputs, None));
        };
        let memory = self.options.memory_bytes()?;
        let launcher = self
            .options
            .guardian
            .clone()
            .map_or_else(child::GuardianLaunch::current, Ok)?;
        let native = NativeExecution {
            launcher,
            fence: &fence,
            keepalives: self.keepalives,
            memory: self.options.child_memory_bytes,
            started,
            timeout,
        };
        let fence = native.fence;

        let frozen = self.freeze_inputs(output_root, tool, &mut claim, fence)?;
        let (description, decoder) = self.probe(run, &frozen, output_root, &native, &mut claim)?;
        // Longer reads than trimming reserved memory for go to files first.
        let trimming = trimming.filter(|_| Trimmer::suits(description.longest_mean()));
        if let Some(trimming) = trimming {
            announce_disk(
                run,
                self.archive.bytes,
                description.fastq_bytes(run),
                true,
                true,
            );
            let (output, readers) = Output::stream(run, &output_dir, claim)?;
            let total = description.total_spots;
            let ((witnesses, joined, execution, output_claim), trimmed) =
                std::thread::scope(|scope| {
                    let engine = std::thread::Builder::new()
                        .name("rnaa-trim".into())
                        .spawn_scoped(scope, || trimming.run(readers, fence))?;
                    // The end of the decoder, good or bad, also ends the engine.
                    let decoded =
                        self.decode(&run.run_accession, &frozen, &native, total, decoder, output);
                    let trimmed = engine
                        .join()
                        .map_err(|_| anyhow::anyhow!("trimming thread panicked"))?;
                    match (decoded, trimmed) {
                        (Ok(decoded), Ok(trimmed)) => Ok((decoded, trimmed)),
                        // The decoder only saw that its reader had gone.
                        (Err(error), Err(cause)) if reader_gone(&error) => {
                            Err(trimming_failed(cause, fence))
                        }
                        (Err(error), _) => Err(error),
                        (Ok(_), Err(cause)) => Err(trimming_failed(cause, fence)),
                    }
                })?;
            frozen.verify_archive(self.archive, fence)?;
            fence.check_now()?;
            let references = frozen.served();
            drop(frozen);
            let outputs = write(
                witnesses,
                joined,
                &references,
                true,
                execution,
                output_claim,
            )?;
            return Ok((outputs, Some(trimmed)));
        }
        announce_disk(
            run,
            self.archive.bytes,
            description.fastq_bytes(run),
            false,
            self.trims,
        );
        let limits = self.output_limits(run, &description)?;
        resize_phase(
            &mut claim,
            request(
                3,
                memory,
                output_root,
                limits
                    .initial()
                    .checked_add(META)
                    .context("extraction size overflows")?,
            ),
            self.options.disk_wait,
            fence,
        )
        .with_context(|| match limits.expected {
            Some(bytes) => format!(
                "{} needs about {} GB for its extracted reads",
                run.run_accession,
                bytes.div_ceil(1_000_000_000)
            ),
            None => format!("cannot start extracting {}", run.run_accession),
        })?;
        let output = Output::open(
            run,
            &output_dir,
            claim,
            (limits, self.options.disk_wait),
            fence,
        )?;
        let (witnesses, joined, execution, output_claim) = self.decode(
            &run.run_accession,
            &frozen,
            &native,
            description.total_spots,
            decoder,
            output,
        )?;
        frozen.verify_archive(self.archive, fence)?;

        // The frozen inputs authenticate the bytes consumed by the decoder.
        // Publication rechecks the current archive and tool under its allowance.
        fence.check_now()?;
        let references = frozen.served();
        // Private frozen inputs/tool/settings are never part of result artifacts.
        drop(frozen);
        fence.poll()?;
        let outputs = write(
            witnesses,
            joined,
            &references,
            false,
            execution,
            output_claim,
        )?;
        Ok((outputs, None))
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
        let freeze_bytes = bytes
            .checked_add(META)
            .context("extractor freeze bytes overflow")?;
        resize_phase(
            claim,
            request(1, 64 * 1024 * 1024, output_root, freeze_bytes),
            self.options.disk_wait,
            fence,
        )?;
        fs::create_dir_all(output_root)?;
        let directory = tempfile::Builder::new()
            .prefix(".xsra-")
            .tempdir_in(output_root)?;
        let executable = directory.path().join("xsra");
        // xsra names the reads after the file. Results cannot contain links, so
        // the private name of the archive lives outside the project.
        let names = tempfile::Builder::new().prefix("rnaa-xsra-").tempdir()?;
        let archive = names.path().join("archive.sra");
        let settings = directory.path().join("rnaa.kfg");
        // The copy verifies the exact bytes recorded by request planning.
        freeze(tool, &executable, fence)?;
        // The archive can be tens of gigabytes. Verify it in place and read it
        // through a private name; it is checked again after decoding.
        let source = fs::canonicalize(&self.archive.path)?;
        self.archive
            .require_current(fence, "archive changed before extraction")?;
        #[cfg(unix)]
        std::os::unix::fs::symlink(&source, &archive)?;
        #[cfg(not(unix))]
        freeze(self.archive, &archive, fence)?;
        let observed = fs::metadata(&archive)?;
        let references = if self.options.fetch_references && references::is_aligned(&source)? {
            let cache = self.options.reference_cache.as_deref().ok_or_else(|| {
                needs(
                    Condition::InvalidConfiguration.with_message(
                        "HOME is not set; name a directory for extract.reference_cache in rnaa.toml",
                    ),
                    Need::Setting("extract.reference_cache"),
                )
            })?;
            Some(References::start(&self.options.reference_resolver, cache)?)
        } else {
            None
        };
        match &references {
            Some(references) => {
                let resolver = references.resolver();
                fs::write(&settings, format!("{LOCAL_REFERENCES}\"{resolver}\"\n"))?;
            }
            None => fs::write(&settings, OFFLINE)?,
        }
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            fs::set_permissions(&executable, fs::Permissions::from_mode(0o500))?;
        }
        Ok(FrozenInputs {
            _directory: directory,
            _names: names,
            executable,
            archive,
            settings,
            references,
            observed,
        })
    }

    fn output_limits(&self, run: &RunRecord, description: &Description) -> Result<OutputLimits> {
        let limits = OutputLimits {
            maximum: (self.options.max_output_bytes > 0).then_some(self.options.max_output_bytes),
            expected: description.fastq_bytes(run),
        };
        if let (Some(maximum), Some(expected)) = (limits.maximum, limits.expected)
            // Allow for the margin of the estimate; the exact limit is enforced
            // while writing.
            && expected / 11 * 10 > maximum
        {
            return Err(needs(Condition::ResourceRefused.with_message(format_args!(
                "{} needs about {expected} bytes for its extracted reads, above extract.max_output_bytes = {maximum}; raise it, or set it to 0 for no fixed limit",
                run.run_accession
            )), Need::Setting("extract.max_output_bytes")));
        }
        Ok(limits)
    }

    fn probe(
        &self,
        run: &RunRecord,
        frozen: &FrozenInputs,
        output_root: &Path,
        native: &NativeExecution<'_>,
        claim: &mut ResourceReservation,
    ) -> Result<(Description, stream::Decoder)> {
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
            self.options.disk_wait,
            native.fence,
        )?;
        let proof = claim.child_keepalive()?;
        let version = native.capture(frozen, frozen.command().arg("--version"), &proof)?;
        if !std::str::from_utf8(&version).is_ok_and(|version| version.trim() == SUPPORTED) {
            return Err(needs(
                Condition::InvalidConfiguration.with_message(format_args!(
                    "unsupported xsra version; this adapter is qualified for {SUPPORTED}"
                )),
                Need::Setting("extract.executable"),
            ));
        }
        let data = native.capture(
            frozen,
            frozen
                .command()
                .args(["describe", "--limit", description::SAMPLE_SPOTS, "--"])
                .arg(&frozen.archive),
            &proof,
        )?;
        let description = Description::parse(&data)?;
        if let Err(conflict) = description.check_layout(run) {
            if run.library_layout == LibraryLayout::Paired
                && description.has_one_read()
                && let Some(joined) =
                    self.find_joined_mates(run, &description, frozen, native, &proof)?
            {
                return Err(joined.refusal(&run.run_accession));
            }
            return Err(conflict);
        }
        let decoder = stream::Decoder::new(
            &run.run_accession,
            run.library_layout,
            description.total_spots,
            self.options.max_line_bytes,
        )?
        .skip_incomplete(self.options.skip_incomplete_spots);
        Ok((description, decoder))
    }

    /// Read a paired run with one read per spot completely, without output, to
    /// tell joined mates from other single reads.
    fn find_joined_mates(
        &self,
        run: &RunRecord,
        description: &Description,
        frozen: &FrozenInputs,
        native: &NativeExecution<'_>,
        proof: &File,
    ) -> Result<Option<JoinedMates>> {
        tracing::info!(
            run = %run.run_accession,
            "paired run with one read per spot; checking whether its mates are joined"
        );
        let mut decoder = stream::Decoder::new(
            &run.run_accession,
            LibraryLayout::Single,
            description.total_spots,
            self.options.max_line_bytes,
        )?;
        let read = dump(frozen, native, proof, |chunk| {
            decoder.feed(chunk, &mut |_, _| Ok(()))
        });
        match read.and_then(|_| decoder.finish()) {
            Ok((_, joined, _)) => Ok(joined),
            Err(error)
                if rnaa_storage::error::condition(&error) == Some(Condition::InvalidInput) =>
            {
                native.fence.check_now()?;
                Ok(None)
            }
            Err(error) => Err(error),
        }
    }

    fn report_skipped(&self, run: &str, skipped: SkippedSpots, total: u64) -> Result<()> {
        eprintln!(
            "note: {run}: left out {} of {total} spots: {} with a read of only one mate, {} missing in the archive",
            skipped.total(),
            skipped.one_mate,
            skipped.absent,
        );
        self.db.append_event(
            "extract",
            Some(run),
            "left out incomplete spots",
            serde_json::json!({"spots": total, "skipped_spots": skipped}),
        )
    }

    fn decode(
        &self,
        run: &str,
        frozen: &FrozenInputs,
        native: &NativeExecution<'_>,
        total: u64,
        mut decoder: stream::Decoder,
        mut output: Output,
    ) -> Result<(
        Vec<ManifestArtifact>,
        Option<JoinedMates>,
        ExtractExecution,
        ResourceReservation,
    )> {
        let proof = output.claim.child_keepalive()?;
        let stats = dump(frozen, native, &proof, |chunk| {
            decoder.feed(chunk, &mut |role, bytes| {
                output.write(role, bytes, native.fence)
            })
        })?;
        let (records, joined, skipped) = decoder.finish()?;
        if !skipped.is_empty() {
            self.report_skipped(run, skipped, total)?;
        }
        let output::FinishedOutput {
            artifacts,
            bytes,
            claim,
        } = output.finish(
            joined.map_or([0, 1], JoinedMates::block_mates),
            native.fence,
        )?;
        let execution = ExtractExecution {
            records,
            spots: total,
            output_bytes: bytes,
            skipped_spots: skipped,
            max_output_bytes: self.options.max_output_bytes,
            child_memory_bytes: self.options.child_memory_bytes,
            process: Some(stats),
        };
        Ok((artifacts, joined, execution, claim))
    }
}

/// Decode every biological read of the archive in its stored order.
fn dump(
    frozen: &FrozenInputs,
    native: &NativeExecution<'_>,
    proof: &File,
    mut consume: impl FnMut(&[u8]) -> Result<()>,
) -> Result<child::ProcessStats> {
    native.checked(
        frozen,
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
        proof,
        |chunk| {
            native.fence.poll()?;
            consume(chunk)
        },
    )
}

fn scientific_request(
    run: &RunRecord,
    archive: &ManifestArtifact,
    tool: Option<&ManifestArtifact>,
    options: &XsraOptions,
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
            remote_references: tool.is_some() && options.allow_remote_references,
        },
    )
    .with_engines(match tool {
        Some(tool) => BTreeMap::from([
            ("xsra".into(), "0.2.29".into()),
            ("xsra_executable_sha256".into(), tool.checksum.clone()),
        ]),
        None => split::engines(),
    })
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
            LibraryLayout::Single | LibraryLayout::Paired | LibraryLayout::PairedJoined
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
