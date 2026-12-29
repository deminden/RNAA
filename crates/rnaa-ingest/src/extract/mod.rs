//! Extraction of the reads in SRA archives. Callers supply a private attempt root
//! and a verified archive witness; generation publication/reuse belongs to
//! orchestration.
mod fastq;
mod output;
mod owned;
mod references;
mod source;
mod split;
mod survey;
use crate::joined::{JoinedMates, Library, warn_single};
use crate::preprocess::streamed::{MateReader, Staging, Trimmed, Trimmer};
use anyhow::{Context, Result};
use fastq::Fastq;
use output::{Output, OutputLimits, WINDOW};
pub use owned::{ReadDemand, extract_owned};
use references::{ReferenceSequence, References};
use rnaa_storage::{
    Fence, LibraryLayout, ManifestArtifact, ProjectPaths, RunRecord,
    error::{Condition, Need, needs, tag},
    fingerprint::{InputIdentity, StageRequest},
    model::ArtifactKind,
    resources::{PoolLimits, ResourceRequest, ResourceReservation},
    util::HashingWriter,
};
use rsra::Archive;
pub use source::{ExtractionSource, ExtractionValidation, selected_archive};
use std::{
    collections::BTreeMap,
    fs::{self, File, OpenOptions},
    io::Write,
    path::{Component, Path, PathBuf},
    sync::Arc,
    time::{Duration, Instant},
};
pub use survey::IncompleteSpot;
use survey::{Rules, SkippedSpots, Survey};

const META: u64 = 4 * 1024 * 1024;
/// Changes when the same archive gives different reads.
const READER_VERSION: &str = "1";
/// Decoded blobs and text that wait for the writers, for each decoding thread.
/// SRR22512357, with 122 MB for one thread and 240 MB for four, has large blobs.
const THREAD_MEMORY: u64 = 128 * 1024 * 1024;
/// Alignments that stay decoded for the mates of reads.
const ALIGNMENT_MEMORY: u64 = 1024 * 1024 * 1024;
/// Decoding threads beside trimming, which takes most of the time, and without it.
const TRIMMING_THREADS: u64 = 2;
const FILE_THREADS: u64 = 4;

/// The CPUs that the extraction of a run can use, out of `budget`.
pub fn cpu_threads(run: &RunRecord, preprocess: Option<usize>, budget: usize) -> usize {
    let wanted = match preprocess {
        // Mates of joined reads are known only at the end, and are not trimmed.
        Some(threads) if run.library_layout != LibraryLayout::PairedJoined => {
            TRIMMING_THREADS as usize + threads.min(crate::preprocess::MAX_STREAM_THREADS)
        }
        _ => FILE_THREADS as usize,
    };
    wanted.min(budget).max(1)
}

/// The CPUs that are left for trimming when an extraction has `threads`.
pub fn trimming_threads(threads: usize) -> usize {
    threads.saturating_sub(TRIMMING_THREADS as usize)
}

/// The fewest CPUs with which an extraction is worth starting beside another: one
/// thread decodes what two trim.
pub fn fewest_cpu_threads(trims: bool, budget: usize) -> usize {
    (if trims { 3 } else { 2 }).min(budget).max(1)
}

/// What an extraction with this many CPUs reserves at most, unless its archive has
/// references above 4 GB.
pub fn memory_bytes(
    run: &RunRecord,
    config: &rnaa_storage::ProjectConfig,
    threads: usize,
) -> Result<u64> {
    let trims = Trimmer::new(run, config, threads as u64)?.map_or(0, |trimmer| trimmer.memory());
    Ok(META
        + output::BUFFER_BYTES
        + ALIGNMENT_MEMORY
        + THREAD_MEMORY * (threads as u64).min(FILE_THREADS)
        + trims)
}

#[derive(Clone, Debug)]
pub struct ExtractOptions {
    /// Zero derives the size from the archive and free disk space.
    pub max_output_bytes: u64,
    /// Fetch the reference sequences of aligned archives.
    pub fetch_references: bool,
    pub reference_cache: Option<PathBuf>,
    pub reference_resolver: String,
    /// Leave out spots that lack reads instead of failing.
    pub skip_incomplete_spots: bool,
    pub max_line_bytes: usize,
    pub timeout: Duration,
    /// How long to wait for disk space that others use.
    pub disk_wait: Duration,
    /// Local command budget. Cache hits need one CPU.
    pub max_cpu_threads: u64,
    /// Lets tests act between the survey of an archive and its decoding.
    #[doc(hidden)]
    pub before_decoding: Option<BeforeDecoding>,
}

#[doc(hidden)]
#[derive(Clone)]
pub struct BeforeDecoding(pub Arc<dyn Fn() + Send + Sync>);

impl std::fmt::Debug for BeforeDecoding {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str("BeforeDecoding")
    }
}

impl ExtractOptions {
    pub fn from_config(config: &rnaa_storage::ExtractionConfig) -> Result<Self> {
        config.validate()?;
        Ok(Self {
            max_output_bytes: config.max_output_bytes,
            fetch_references: config.fetch_references,
            reference_cache: config.reference_cache_path(),
            reference_resolver: references::RESOLVER.into(),
            skip_incomplete_spots: config.incomplete_spots
                == rnaa_storage::config::IncompleteSpots::Skip,
            max_line_bytes: config.max_line_bytes.try_into()?,
            timeout: Duration::from_secs(config.timeout_seconds),
            disk_wait: Duration::ZERO,
            max_cpu_threads: FILE_THREADS,
            before_decoding: None,
        })
    }

    pub fn validate(&self) -> Result<()> {
        if self.max_cpu_threads == 0 || self.max_line_bytes == 0 || self.timeout.is_zero() {
            return Err(
                Condition::InvalidConfiguration.with_message("extractor limits must be positive")
            );
        }
        Ok(())
    }
}

/// What decoding one archive takes. A small resource pool gets fewer threads.
#[derive(Clone, Copy)]
struct Decoding {
    threads: u64,
    memory: u64,
}

impl Decoding {
    fn new(
        archive: &Path,
        options: &ExtractOptions,
        limits: PoolLimits,
        trims: bool,
    ) -> Result<Self> {
        let budget = options.max_cpu_threads.min(limits.cpu_threads).max(1);
        let threads = if !trims {
            budget.min(FILE_THREADS)
        } else if budget < 2 * TRIMMING_THREADS {
            1
        } else {
            TRIMMING_THREADS
        };
        let archive = open(archive)?;
        let aligned = if archive.is_aligned() {
            // References take two bits for each base.
            archive.reference_bases() / 4 + ALIGNMENT_MEMORY
        } else {
            0
        };
        let fixed = aligned + output::BUFFER_BYTES;
        let spare = limits.memory_bytes.saturating_sub(META + fixed);
        let threads = threads.min(spare / THREAD_MEMORY).max(1);
        Ok(Self {
            threads,
            memory: threads * THREAD_MEMORY + fixed,
        })
    }
}

fn open(archive: &Path) -> Result<Archive> {
    Archive::open(archive)
        .map_err(Into::into)
        .map_err(explain)
        .with_context(|| format!("cannot read {}", archive.display()))
}

/// Damaged and unsupported archives stay so when a run is tried again.
fn explain(error: anyhow::Error) -> anyhow::Error {
    match error.downcast_ref::<rsra::Error>() {
        None | Some(rsra::Error::Io(_)) => error,
        Some(_) => tag(error, Condition::InvalidInput),
    }
}

/// Decode into the unpublished generation using the owning job's locks.
struct Extractor<'a> {
    /// The run's reads are trimmed, which needs more disk space.
    trims: bool,
    db: &'a rnaa_storage::Database,
    archive: &'a ManifestArtifact,
    options: &'a ExtractOptions,
    /// Absent for a FASTQ file with joined mates.
    decoding: Option<Decoding>,
    fence: &'a Fence<'a>,
}

fn request(cpu: u64, memory: u64, path: &Path, bytes: u64) -> ResourceRequest {
    ResourceRequest::on_disk(cpu, memory, path.into(), bytes)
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
                "extraction cannot go on: its next step {wait}, and waiting for up to {} s did not help",
                disk_wait.as_secs(),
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
fn announce_disk(run: &RunRecord, archive: u64, text: u64, streamed: bool, trims: bool) {
    use rnaa_runtime::usage::gigabytes;
    let mut parts = vec![(archive, "archive")];
    if !streamed {
        parts.push((text, "extracted reads"));
    }
    if streamed || trims {
        parts.push(((text as f64 * TRIMMED_RATIO) as u64, "trimmed reads"));
    }
    let total: u64 = parts.iter().map(|(bytes, _)| bytes).sum();
    // Small runs would only fill the screen.
    if total < 1_000_000_000 {
        return;
    }
    eprintln!(
        "disk: {} needs about {} at its peak ({})",
        run.run_accession,
        gigabytes(total),
        parts
            .iter()
            .map(|(bytes, name)| format!("{} {name}", gigabytes(*bytes)))
            .collect::<Vec<_>>()
            .join(", "),
    );
}

/// Reads of an archive while it is decoded.
struct Source {
    archive: Archive,
    path: PathBuf,
    /// The archive's identity between its verification and its decoding.
    observed: fs::Metadata,
    references: Vec<ReferenceSequence>,
}

impl Source {
    /// Verify the archive, which can have tens of gigabytes, and read it in
    /// place. It is checked again after decoding.
    fn open(
        witness: &ManifestArtifact,
        options: &ExtractOptions,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let path = fs::canonicalize(&witness.path)?;
        witness.require_current(fence, "archive changed before extraction")?;
        let observed = fs::metadata(&path)?;
        let mut archive = open(&path)?;
        let mut references = Vec::new();
        let needed = archive.references();
        if !needed.is_empty() {
            if !options.fetch_references {
                return Err(needs(
                    Condition::InvalidInput.with_message(
                        "this archive stores its reads as alignments and needs reference sequences from NCBI. Set fetch_references = true under [extract] in rnaa.toml to let RNAA fetch them, or download FASTQ instead",
                    ),
                    Need::Setting("extract.fetch_references"),
                ));
            }
            let cache = options.reference_cache.clone().ok_or_else(|| {
                needs(
                    Condition::InvalidConfiguration.with_message(
                        "HOME is not set; name a directory for extract.reference_cache in rnaa.toml",
                    ),
                    Need::Setting("extract.reference_cache"),
                )
            })?;
            references = References::open(&options.reference_resolver, &cache, fence)?
                .require(&needed)
                .context("this archive stores its reads as alignments")?;
            archive.set_references(Arc::new(cache));
        }
        archive.set_alignment_memory(ALIGNMENT_MEMORY as usize);
        Ok(Self {
            archive,
            path,
            observed,
            references,
        })
    }

    /// An unchanged identity proves that the verified bytes were decoded.
    fn verify(&self, fence: &Fence<'_>) -> Result<()> {
        let unchanged = fs::metadata(&self.path).is_ok_and(|current| {
            rnaa_runtime::file_identity::same_observation(&self.observed, &current)
        });
        if !unchanged {
            return Err(Condition::InputChanged.with_message(format_args!(
                "archive changed during extraction: {}",
                self.path.display()
            )));
        }
        fence.poll()
    }
}

/// The outputs of an extraction before its manifest.
struct Extracted {
    reads: Vec<ManifestArtifact>,
    joined: Option<JoinedMates>,
    references: Vec<ReferenceSequence>,
    streamed: bool,
    execution: ExtractExecution,
    claim: ResourceReservation,
}

impl Extractor<'_> {
    fn execute_admitted(
        &self,
        run: &RunRecord,
        paths: &ProjectPaths,
        claim: ResourceReservation,
        (scientific_request, digest): (&StageRequest<ExtractSettings>, &str),
        trimming: Option<Trimming<'_>>,
    ) -> Result<(Vec<ManifestArtifact>, Option<Trimmed>)> {
        let measurement = rnaa_runtime::metrics::Measurement::start();
        let output_dir = paths.extract_run_dir(&run.run_accession);
        let fence = self.fence.with_deadline(
            Instant::now(),
            self.options.timeout,
            &(
                Condition::ResourceRefused,
                "SRA extraction exceeded its execution deadline",
            ),
        );
        fence.poll()?;
        let (extracted, trimmed) = match self.decoding {
            None => (self.split(run, &output_dir, claim, &fence)?, None),
            Some(decoding) => self.decode(run, &output_dir, claim, decoding, trimming, &fence)?,
        };
        let Extracted {
            reads: mut witnesses,
            joined,
            references,
            streamed,
            execution,
            claim,
        } = extracted;
        fence.check_now()?;
        let library = Library::new(self.db, run, joined, run.layout_change())?;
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
            references: &references,
            streamed,
            execution,
        };
        let manifest = ManifestArtifact::write_json_checked(
            ArtifactKind::Manifest.as_str(),
            &output_dir.join("rnaa_extract_manifest.json"),
            &manifest,
            Some(META),
            &fence,
        )?;
        witnesses.push(manifest);
        drop(claim);
        Ok((witnesses, trimmed))
    }

    /// Separate the mates of a FASTQ file that holds them one after the other.
    fn split(
        &self,
        run: &RunRecord,
        output_dir: &Path,
        claim: ResourceReservation,
        fence: &Fence<'_>,
    ) -> Result<Extracted> {
        let split::Split { finished, joined } =
            split::run(run, self.archive, self.options, output_dir, claim, fence)?;
        let records = 2 * joined.reads_per_mate;
        Ok(Extracted {
            reads: finished.artifacts,
            joined: Some(joined),
            references: Vec::new(),
            streamed: false,
            execution: ExtractExecution {
                records,
                spots: records,
                output_bytes: finished.bytes,
                skipped_spots: SkippedSpots::default(),
                max_output_bytes: self.options.max_output_bytes,
            },
            claim: finished.claim,
        })
    }

    fn decode(
        &self,
        run: &RunRecord,
        output_dir: &Path,
        mut claim: ResourceReservation,
        decoding: Decoding,
        trimming: Option<Trimming<'_>>,
        fence: &Fence<'_>,
    ) -> Result<(Extracted, Option<Trimmed>)> {
        let source = Source::open(self.archive, self.options, fence)?;
        let rules = Rules {
            skip_incomplete: self.options.skip_incomplete_spots,
            max_line: self.options.max_line_bytes,
        };
        let survey = Survey::read(&source.archive, run, rules, fence).map_err(explain)?;
        if !survey.skipped.is_empty() {
            self.report_skipped(&run.run_accession, &survey)?;
        }
        if let Some(BeforeDecoding(act)) = &self.options.before_decoding {
            act();
            fence.check_now()?;
        }
        // Longer reads than trimming reserved memory for go to files first.
        let trimming = trimming.filter(|_| Trimmer::suits(survey.longest_mean));
        announce_disk(
            run,
            self.archive.bytes,
            survey.text_bytes,
            trimming.is_some(),
            self.trims,
        );
        let mut fastq = Fastq::new(run);
        if run.library_layout == LibraryLayout::PairedJoined {
            fastq = fastq.separate(survey.joined);
        }
        let streamed = trimming.is_some();
        let (finished, trimmed) = if let Some(trimming) = trimming {
            let (output, readers) = Output::stream(run, output_dir, claim)?;
            let (finished, trimmed) = std::thread::scope(|scope| {
                let engine = std::thread::Builder::new()
                    .name("rnaa-trim".into())
                    .spawn_scoped(scope, || trimming.run(readers, fence))?;
                // The end of the decoder, good or bad, also ends the engine.
                let decoded = write_reads(&source, &survey, fastq, decoding, output, fence);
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
            (finished, Some(trimmed))
        } else {
            let limits = self.output_limits(run, &survey)?;
            let root = output_dir
                .parent()
                .context("extraction output has no parent")?;
            let bytes = limits
                .initial()
                .checked_add(META)
                .context("extraction size overflows")?;
            resize_phase(
                &mut claim,
                request(decoding.threads, decoding.memory, root, bytes),
                self.options.disk_wait,
                fence,
            )
            .with_context(|| {
                format!(
                    "{} needs about {} GB for its extracted reads",
                    run.run_accession,
                    survey.text_bytes.div_ceil(1_000_000_000)
                )
            })?;
            let limits = (limits, self.options.disk_wait);
            let output = Output::open(run, output_dir, claim, limits, fence)?;
            let finished = write_reads(&source, &survey, fastq, decoding, output, fence)?;
            (finished, None)
        };
        source.verify(fence)?;
        let extracted = Extracted {
            reads: finished.artifacts,
            joined: survey.joined,
            references: source.references,
            streamed,
            execution: ExtractExecution {
                records: survey.records,
                spots: survey.spots,
                output_bytes: finished.bytes,
                skipped_spots: survey.skipped,
                max_output_bytes: self.options.max_output_bytes,
            },
            claim: finished.claim,
        };
        Ok((extracted, trimmed))
    }

    fn output_limits(&self, run: &RunRecord, survey: &Survey) -> Result<OutputLimits> {
        let expected = survey.text_bytes;
        let maximum = (self.options.max_output_bytes > 0).then_some(self.options.max_output_bytes);
        if let Some(maximum) = maximum
            && expected > maximum
        {
            return Err(needs(Condition::ResourceRefused.with_message(format_args!(
                "{} needs {expected} bytes for its extracted reads, above extract.max_output_bytes = {maximum}; raise it, or set it to 0 for no fixed limit",
                run.run_accession
            )), Need::Setting("extract.max_output_bytes")));
        }
        Ok(OutputLimits {
            maximum,
            expected: Some(expected),
        })
    }

    fn report_skipped(&self, run: &str, survey: &Survey) -> Result<()> {
        let (skipped, spots) = (survey.skipped, survey.spots);
        eprintln!(
            "note: {run}: left out {} of {spots} spots: {} with a read of only one mate, {} without a read",
            skipped.total(),
            skipped.one_mate,
            skipped.absent,
        );
        self.db.append_event(
            "extract",
            Some(run),
            "left out incomplete spots",
            serde_json::json!({"spots": spots, "skipped_spots": skipped}),
        )
    }
}

/// Decode every biological read of the archive in its stored order.
fn write_reads(
    source: &Source,
    survey: &Survey,
    fastq: Fastq<'_>,
    decoding: Decoding,
    mut output: Output,
    fence: &Fence<'_>,
) -> Result<output::FinishedOutput> {
    source
        .archive
        .read(
            decoding.threads as usize,
            |batch| Ok(fastq.write(batch)),
            |texts| {
                fence.poll()?;
                for (file, text) in texts.iter().enumerate() {
                    if !text.is_empty() {
                        output.write(file, text, fence)?;
                    }
                }
                Ok(())
            },
        )
        .map_err(explain)?;
    let finished = output.finish(
        survey.joined.map_or([0, 1], JoinedMates::block_mates),
        fence,
    )?;
    anyhow::ensure!(
        finished.bytes == survey.text_bytes,
        "the extracted reads have {} bytes instead of {}",
        finished.bytes,
        survey.text_bytes
    );
    Ok(finished)
}

fn scientific_request(
    run: &RunRecord,
    archive: &ManifestArtifact,
    split: bool,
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
    .with_engines(if split {
        split::engines()
    } else {
        BTreeMap::from([("rnaa_sra_reader".into(), READER_VERSION.into())])
    })
    .with_inputs(vec![input])
}

/// Whether RNAA 0.9 or earlier made these reads with the xsra program. RNAA's
/// own reader gives the same bytes, so finished extractions stay valid.
fn from_xsra(
    request: &StageRequest<ExtractSettings>,
    stored: &StageRequest<serde_json::Value>,
) -> Result<bool> {
    let mut stored = stored.clone();
    if stored.engines.get("xsra").map(String::as_str) != Some("0.2.29") {
        return Ok(false);
    }
    stored.engines.clone_from(&request.engines);
    if let Some(parameters) = stored.parameters.as_object_mut() {
        parameters.remove("remote_references");
    }
    Ok(stored.digest()? == request.digest()?)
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
