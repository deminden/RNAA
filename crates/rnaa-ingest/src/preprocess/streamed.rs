//! Trim reads while their archive is being decoded, so that the reads as
//! extracted never reach the disk.
//!
//! Extraction hashes the reads and hands them over in memory. The trimmed
//! files wait in the project's support directory until the preprocessing job
//! of the same run publishes them.
use super::{
    native::{disk, engine},
    *,
};
use crate::fastq::{LiveWriter, Written};
use rnaa_runtime::sha256::{Digest, Sha256};
use rnaa_storage::{
    ProjectPaths,
    generations::GenerationHead,
    resources::{ResourceRequest, ResourceReservation},
};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::{
    io,
    sync::{Mutex, mpsc::Receiver},
    time::Duration,
};

/// Decoding one archive does not keep more threads busy.
pub const MAX_THREADS: usize = 6;
/// Longest record and bases per read that the memory estimate allows for.
/// Archives with longer reads are extracted to files first.
const RECORD_BYTES: u64 = 4096;
const SEQUENCE_BYTES: u64 = 1536;
/// Adapter detection in single-end reads holds this much text at most.
const SAMPLE_BYTES: u64 = 128 * 1024 * 1024;
const DIRECTORY: &str = "trimmed";
const DOCUMENT: &str = "handoff.json";

/// One block of a mate's text, or its regular end.
pub(crate) enum Block {
    Text(Vec<u8>),
    End,
}

/// The reads of one mate as the decoder writes them.
pub(crate) struct MateReader {
    queue: Receiver<Block>,
    block: Vec<u8>,
    position: usize,
    ended: bool,
    line: u64,
}

impl MateReader {
    pub fn new(queue: Receiver<Block>) -> Self {
        Self {
            queue,
            block: Vec::new(),
            position: 0,
            ended: false,
            line: 0,
        }
    }

    /// The engine's memory was reserved for reads up to a fixed length.
    fn check_lines(&mut self) -> io::Result<()> {
        let (mut start, mut longest) = (0, 0);
        for end in memchr::memchr_iter(b'\n', &self.block) {
            longest = longest.max(self.line + (end - start) as u64);
            self.line = 0;
            start = end + 1;
        }
        self.line += (self.block.len() - start) as u64;
        if longest.max(self.line) > SEQUENCE_BYTES {
            return Err(io::Error::other("a read is too long to trim in memory"));
        }
        Ok(())
    }
}

impl BufRead for MateReader {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        while self.position == self.block.len() && !self.ended {
            match self.queue.recv() {
                Ok(Block::Text(block)) => {
                    self.block = block;
                    self.position = 0;
                    self.check_lines()?;
                }
                Ok(Block::End) => self.ended = true,
                Err(_) => {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "extraction ended before all reads were decoded",
                    ));
                }
            }
        }
        Ok(&self.block[self.position..])
    }

    fn consume(&mut self, count: usize) {
        self.position += count;
    }
}

impl Read for MateReader {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        let count = self.fill_buf()?.read(output)?;
        self.consume(count);
        Ok(count)
    }
}

/// The settings and allowance of a run that is trimmed while it is decoded.
pub(crate) struct Trimmer {
    settings: engine::Settings,
    estimate: resources::Estimate,
    paired: bool,
}

impl Trimmer {
    /// `cpu_threads` is what the job may use beside the decoder.
    pub fn new(run: &RunRecord, config: &ProjectConfig, cpu_threads: u64) -> Result<Option<Self>> {
        let paired = match run.library_layout {
            LibraryLayout::Single => false,
            LibraryLayout::Paired => true,
            // The first mate of joined reads is known only at the end.
            _ => return Ok(None),
        };
        // A limit on the decoded size is checked against files.
        if !config.quant.preprocess || config.quant.preprocess_max_decoded_bytes()?.is_some() {
            return Ok(None);
        }
        let threads = usize::try_from(cpu_threads)
            .unwrap_or(usize::MAX)
            .min(config.quant.preprocess_threads)
            .clamp(1, MAX_THREADS);
        let settings =
            engine::Settings::new(threads, config.quant.qc_gate.max_duplication_rate.is_some());
        let shape = resources::Shape {
            volume: SAMPLE_BYTES,
            sample: if paired { 0 } else { SAMPLE_BYTES },
            // The duplicate filter has its largest size well below this.
            fragments: 1 << 32,
            record: [RECORD_BYTES; 2],
            sequence: [SEQUENCE_BYTES; 2],
        };
        let estimate = resources::Estimate::new(shape, paired, 64 * 1024, settings)?;
        Ok(Some(Self {
            settings,
            estimate,
            paired,
        }))
    }

    pub fn memory(&self) -> u64 {
        self.estimate.memory_bytes
    }

    /// Whether the reads fit the memory estimate, judged by their mean length.
    pub fn suits(mean_length: f64) -> bool {
        mean_length <= SEQUENCE_BYTES as f64 / 3.0
    }

    pub fn request(&self, root: &Path, spare_cpu: u64) -> ResourceRequest {
        ResourceRequest::on_disk(
            (self.settings.threads as u64).min(spare_cpu),
            self.estimate.memory_bytes,
            root.into(),
            self.estimate.metadata_bytes,
        )
    }

    /// Trim both mates into `directory` until the decoder ends.
    pub fn run(
        &self,
        readers: Vec<MateReader>,
        directory: &Path,
        guard: ResourceReservation,
        timeout: Duration,
        fence: &Fence<'_>,
    ) -> Result<Trimmed> {
        let [first, second] = file_names(self.paired);
        let disk = Mutex::new(disk::Disk::new(guard, self.estimate.metadata_bytes));
        let open = |name: &str| -> Result<disk::Sink<'_>> {
            Ok(disk::Sink {
                file: fs::File::create_new(directory.join(name))?,
                disk: &disk,
                timeout,
                fence,
            })
        };
        let outputs = (
            open(first.context("no trimmed file")?)?,
            second.map(open).transpose()?,
        );
        let mut readers = readers.into_iter();
        let mut first = readers.next().context("no decoded mate")?;
        let mut second = readers.next();
        let report = disk::write_buffered(outputs, |outputs| {
            engine::run((&mut first, second.as_mut()), outputs, self.settings)
        })?;
        let guard = disk
            .into_inner()
            .map_err(|_| anyhow!("trimming disk allowance lock poisoned"))?
            .guard;
        Ok(Trimmed {
            report,
            reservation: serde_json::to_value(guard.snapshot())?,
            mapped: None,
        })
    }

    /// Trim both mates and hand them to the mapping in memory.
    pub fn run_live(
        &self,
        readers: Vec<MateReader>,
        writers: Vec<LiveWriter>,
        written: &Written,
        guard: &ResourceReservation,
    ) -> Result<Trimmed> {
        let mut readers = readers.into_iter();
        let mut first = readers.next().context("no decoded mate")?;
        let mut second = readers.next();
        let mut writers = writers.into_iter();
        let outputs = (writers.next().context("no mapped mate")?, writers.next());
        let report = engine::run_into((&mut first, second.as_mut()), outputs, self.settings)?;
        Ok(Trimmed {
            report,
            reservation: serde_json::to_value(guard.snapshot())?,
            mapped: Some(written.bytes()),
        })
    }
}

fn file_names(paired: bool) -> [Option<&'static str>; 2] {
    if paired {
        [Some("trimmed.R1.fastq.gz"), Some("trimmed.R2.fastq.gz")]
    } else {
        [Some("trimmed.fastq.gz"), None]
    }
}

pub(crate) struct Trimmed {
    report: Value,
    reservation: Value,
    /// The text of each mate, if the reads were mapped at once and not stored.
    mapped: Option<[u64; 2]>,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Document {
    schema_version: u32,
    extraction: String,
    algorithm_version: u32,
    engine: String,
    dependency_lock: String,
    duplication: bool,
    inputs: Vec<ManifestArtifact>,
    report: Value,
    resource_execution: Value,
    metadata_bytes: u64,
    started_at: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    mapped: Option<[u64; 2]>,
}

fn run_directory(paths: &ProjectPaths, run: &str) -> PathBuf {
    paths.support_dir.join(DIRECTORY).join(run)
}

fn remove(directory: &Path) -> Result<()> {
    match fs::remove_dir_all(directory) {
        Err(error) if error.kind() != io::ErrorKind::NotFound => {
            Err(error).with_context(|| format!("cannot remove {}", directory.display()))
        }
        _ => Ok(()),
    }
}

/// A directory for the trimmed reads of one extraction. It is removed again
/// unless the extraction is committed.
pub(crate) struct Staging {
    run_directory: PathBuf,
    directory: PathBuf,
    extraction: String,
    started_at: String,
    kept: bool,
}

impl Staging {
    /// The caller owns the run's extraction, so older reads are leftovers.
    pub fn create(paths: &ProjectPaths, extraction: &GenerationHead) -> Result<Self> {
        let run_directory = run_directory(paths, &extraction.subject);
        remove(&run_directory)?;
        let directory = run_directory.join(&extraction.generation_id);
        fs::create_dir_all(&directory)?;
        Ok(Self {
            run_directory,
            directory,
            extraction: extraction.generation_id.clone(),
            started_at: now_rfc3339(),
            kept: false,
        })
    }

    pub fn directory(&self) -> &Path {
        &self.directory
    }

    /// Describe the finished files for the preprocessing job.
    pub fn finish(
        &self,
        trimmer: &Trimmer,
        trimmed: Trimmed,
        inputs: &[ManifestArtifact],
        fence: &Fence<'_>,
    ) -> Result<()> {
        let document = Document {
            schema_version: 1,
            extraction: self.extraction.clone(),
            algorithm_version: ALGORITHM_VERSION,
            engine: FASTERP.into(),
            dependency_lock: rnaa_storage::engines::FASTERP_DEPENDENCIES_SHA256.into(),
            duplication: trimmer.settings.duplication,
            inputs: inputs.to_vec(),
            report: trimmed.report,
            resource_execution: serde_json::json!({
                "options": trimmer.settings,
                "resource_estimate": trimmer.estimate,
                "resource_reservation": trimmed.reservation,
            }),
            metadata_bytes: trimmer.estimate.metadata_bytes,
            started_at: self.started_at.clone(),
            mapped: trimmed.mapped,
        };
        ManifestArtifact::write_json_checked(
            ArtifactKind::Manifest.as_str(),
            &self.directory.join(DOCUMENT),
            &document,
            Some(trimmer.estimate.metadata_bytes),
            fence,
        )
        .map(|_| ())
    }

    pub fn keep(mut self) {
        self.kept = true;
    }
}

impl Drop for Staging {
    fn drop(&mut self) {
        if !self.kept {
            let _ = remove(&self.run_directory);
        }
    }
}

/// Trimmed reads without files. The same reads, settings and engine give the same trimmed
/// reads, so the request that names all of them also names the result.
fn name_mapped_reads(
    request: &PreprocessRequest<'_>,
    (kind, first): (ArtifactKind, &Path),
    second: Option<&Path>,
    bytes: [u64; 2],
) -> Result<Vec<ManifestArtifact>> {
    let request = request.digest()?;
    let reads = std::iter::once((kind, first))
        .chain(second.map(|path| (ArtifactKind::FastqTrimmedR2, path)));
    Ok(reads
        .zip(bytes)
        .map(|((kind, path), bytes)| {
            let name = format!("trimmed reads {} of request {request}", kind.as_str());
            let digest = hex::encode(Sha256::digest(name.as_bytes()));
            ManifestArtifact::from_sha256(kind.as_str(), path, digest, bytes)
        })
        .collect())
}

/// Trimmed reads that wait for their preprocessing job.
pub struct Handoff {
    run_directory: PathBuf,
    directory: PathBuf,
    document: Document,
}

impl Handoff {
    /// The reads trimmed during this extraction, if they are complete and were
    /// made with the current engine and settings.
    pub fn find(
        paths: &ProjectPaths,
        config: &ProjectConfig,
        extraction: &GenerationHead,
        inputs: &[ManifestArtifact],
    ) -> Result<Option<Self>> {
        if !config.quant.preprocess {
            return Ok(None);
        }
        let run_directory = run_directory(paths, &extraction.subject);
        let directory = run_directory.join(&extraction.generation_id);
        let bytes = match fs::read(directory.join(DOCUMENT)) {
            Ok(bytes) => bytes,
            Err(error) if error.kind() == io::ErrorKind::NotFound => return Ok(None),
            Err(error) => return Err(error.into()),
        };
        let Ok(document) = serde_json::from_slice::<Document>(&bytes) else {
            return Ok(None);
        };
        let current = document.schema_version == 1
            && document.extraction == extraction.generation_id
            && document.algorithm_version == ALGORITHM_VERSION
            && document.engine == FASTERP
            && document.dependency_lock == rnaa_storage::engines::FASTERP_DEPENDENCIES_SHA256
            && document.duplication == config.quant.qc_gate.max_duplication_rate.is_some()
            && config.quant.preprocess_max_decoded_bytes()?.is_none()
            && document.inputs.len() == inputs.len()
            && document.inputs.iter().all(|input| inputs.contains(input))
            && match document.mapped {
                Some(_) => {
                    let id = Some(document.extraction.as_str());
                    crate::quant::direct::waits(&paths.root, &extraction.subject, id)
                }
                None => file_names(inputs.len() == 2)
                    .into_iter()
                    .flatten()
                    .all(|name| directory.join(name).is_file()),
            };
        Ok(current.then_some(Self {
            run_directory,
            directory,
            document,
        }))
    }

    /// Move the reads into the preprocessing generation of the same run. Reads that were
    /// mapped at once are only named there: by the `request` that they come from.
    pub fn adopt(
        &self,
        run: &RunRecord,
        generation: &mut Generation,
        request: &PreprocessRequest<'_>,
        inputs: &[ManifestArtifact],
        fence: &Fence<'_>,
    ) -> Result<PreprocessOutput> {
        let out_dir = generation.writable_preprocess_dir(&run.run_accession, fence)?;
        fs::create_dir_all(&out_dir)?;
        let measurement = rnaa_runtime::metrics::Measurement::start();
        let document = &self.document;
        let (kind, read1, read2) = output_paths(run, &out_dir)?;
        if document.mapped.is_none() {
            for (name, path) in file_names(read2.is_some())
                .into_iter()
                .flatten()
                .zip(std::iter::once(&read1).chain(&read2))
            {
                fs::rename(self.directory.join(name), path)?;
            }
        }
        let read2 = read2.as_deref();
        let report_json = out_dir.join("fasterp.json");
        let mut metadata_remaining = document.metadata_bytes;
        let (passed_reads, report) = native::record_report(
            run,
            &document.report,
            &report_json,
            document.mapped.is_none().then_some((&read1, read2)),
            &mut metadata_remaining,
            fence,
        )?;
        let fastqs = match document.mapped {
            Some(bytes) => {
                let reads = name_mapped_reads(request, (kind, &read1), read2, bytes)?;
                generation.record_streamed(reads.clone())?;
                reads
            }
            None => {
                native::capture_trimmed_reads(generation, (kind, &read1), read2, u64::MAX, fence)?
            }
        };
        let mut input_artifacts = inputs.to_vec();
        input_artifacts.sort_by(|a, b| a.path.cmp(&b.path));
        let mut parameters = serde_json::to_value(scientific_parameters(run))?;
        parameters["resource_execution"] = document.resource_execution.clone();
        let mut manifest = StageManifest {
            parameters,
            input_artifacts,
            output_artifacts: fastqs
                .iter()
                .chain(std::iter::once(&report))
                .map(|witness| witness.with_kind("PREPROCESS_OUTPUT"))
                .collect(),
            notes: vec![
                match document.mapped {
                    Some(_) => {
                        "Trimmed and mapped while the archive was decoded. The trimmed reads were not stored; their checksums are derived from the request and the checksums of the original reads"
                    }
                    None => "Trimmed while the archive was decoded",
                }
                .into(),
            ],
            ..StageManifest::completed(
                "preprocess",
                run.run_accession.clone(),
                document.started_at.clone(),
            )
        };
        manifest.set_execution_metrics(&measurement)?;
        fence.check_now()?;
        finish_output(
            out_dir,
            manifest,
            report,
            fastqs,
            passed_reads,
            Some(&mut metadata_remaining),
            fence,
        )
    }

    /// Remove what is left once the reads belong to a committed result.
    pub fn discard(self) -> Result<()> {
        remove(&self.run_directory)
    }
}
