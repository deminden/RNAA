//! Extraction of the reads in SRA archives. Callers supply a private attempt root
//! and a verified archive witness; generation publication/reuse belongs to
//! orchestration.
mod decoding;
mod request;
use request::*;
mod fastq;
mod output;
mod owned;
mod processing;
mod references;
mod source;
mod split;
mod stall;
mod survey;
use crate::fastq::{Link, Written, pipe};
use crate::joined::{JoinedMates, Library, warn_single};
use crate::preprocess::streamed::{MateReader, Staging, Trimmed, Trimmer};
use crate::quant::direct::{Arriving, Direct, DirectMapping};
use anyhow::{Context, Result};
use fastq::Fastq;
use output::{Output, OutputLimits, WINDOW};
pub use owned::{ReadDemand, extract_owned};
use references::{ReferenceSequence, References};
use rnaa_storage::{
    Fence, LibraryLayout, ManifestArtifact, ProjectConfig, ProjectPaths, RunRecord,
    error::{Condition, Need, needs, tag},
    fingerprint::{InputIdentity, StageRequest},
    model::ArtifactKind,
    resources::{ExecutionResources, PoolLimits, ResourceRequest, ResourceReservation},
    util::HashingWriter,
};
use rsra::Archive;
pub use source::{ExtractionSource, ExtractionValidation, selected_archive};
use std::{
    collections::BTreeMap,
    fs::{self, File, OpenOptions},
    io::{ErrorKind, Write},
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
/// thread decodes what two trim. A small budget would then have no room for counts, so
/// that the steps of all runs follow each other while CPUs idle.
pub fn fewest_cpu_threads(trims: bool, budget: usize) -> usize {
    let fewest = if trims && budget > SMALL_BUDGET { 3 } else { 2 };
    fewest.min(budget).max(1)
}

/// CPUs that are too few for two extractions at once.
pub const SMALL_BUDGET: usize = 4;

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
    /// Map the reads as they are trimmed, instead of storing them.
    pub direct: Option<DirectMapping>,
    /// Refuse a run of which fewer reads can pass trimming, instead of decoding it.
    pub least_pass_rate: Option<f64>,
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
            direct: None,
            least_pass_rate: None,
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

/// Trimming that reads from the decoder instead of files.
struct Trimming<'a> {
    trimmer: &'a Trimmer,
    guard: ResourceReservation,
    directory: PathBuf,
    disk_wait: Duration,
    mapping: Option<Mapping<'a>>,
}

/// Mapping that reads from the trimming instead of files.
#[derive(Clone, Copy)]
struct Mapping<'a> {
    direct: &'a DirectMapping,
    config: &'a ProjectConfig,
    resources: &'a ExecutionResources,
    root: &'a Path,
    extraction: &'a str,
}

/// Reads that were processed as they were decoded.
struct Processed {
    trimmed: Trimmed,
    mapped: Option<Direct>,
}

/// The reads could not be processed as they were decoded. Files and separate steps decide
/// what that means for the run.
#[derive(Debug)]
enum StreamingFailed {
    Trimming(String),
    Mapping(String),
}

impl std::fmt::Display for StreamingFailed {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let (step, cause) = match self {
            Self::Trimming(cause) => ("trimming", cause),
            Self::Mapping(cause) => ("mapping", cause),
        };
        write!(formatter, "{step} during extraction failed: {cause}")
    }
}

impl std::error::Error for StreamingFailed {}

/// Size of trimmed gzip files relative to the text of the reads, with a margin.
/// SRR22512357 has 0.22, SRR11015891 0.27 and SRR12513944 0.38.
const TRIMMED_RATIO: f64 = 0.4;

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
    ) -> Result<(Vec<ManifestArtifact>, Option<Processed>)> {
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
        let (extracted, processed) = match self.decoding {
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
        Ok((witnesses, processed))
    }
}
