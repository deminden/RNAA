//! Extracted FASTQ, hashed in blocks away from the parser and written to files
//! or handed to the trimming engine.
use super::*;
use crate::{
    fastq::{LiveWriter, Written},
    preprocess::streamed::MateReader,
};
use std::{
    sync::{
        Arc,
        atomic::{AtomicU64, Ordering},
        mpsc::{Receiver, SyncSender, TryRecvError, channel, sync_channel},
    },
    thread::JoinHandle,
};

/// Bytes handed to a file writer at once.
const BLOCK: usize = 1024 * 1024;
/// Full blocks that can wait for each writer.
const QUEUE: usize = 2;
/// Buffers of both mates: one filling, the queue, and one being written.
pub(super) const BUFFER_BYTES: u64 = 2 * (QUEUE as u64 + 2) * BLOCK as u64;
/// Future writes promised beyond the bytes already handed to the writers.
pub(super) const WINDOW: u64 = 64 * 1024 * 1024;

enum Destination {
    File(File),
    /// The reader reports why it stopped.
    Reader(LiveWriter),
}

impl Write for Destination {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        match self {
            Self::File(file) => file.write(bytes),
            Self::Reader(reader) => {
                reader.send(bytes.to_vec())?;
                Ok(bytes.len())
            }
        }
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// One output with a thread that hashes and writes its blocks in order.
struct OutputFile {
    path: PathBuf,
    kind: ArtifactKind,
    filling: Vec<u8>,
    blocks: Option<SyncSender<Vec<u8>>>,
    empty: Receiver<Vec<u8>>,
    writer: Option<JoinHandle<std::io::Result<HashingWriter<Destination>>>>,
}

impl OutputFile {
    fn create(path: PathBuf, kind: ArtifactKind, written: Arc<AtomicU64>) -> Result<Self> {
        let file = OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&path)?;
        Self::start(path, kind, written, Destination::File(file))
    }

    fn start(
        path: PathBuf,
        kind: ArtifactKind,
        written: Arc<AtomicU64>,
        destination: Destination,
    ) -> Result<Self> {
        let (blocks, received) = sync_channel::<Vec<u8>>(QUEUE);
        let (recycle, empty) = channel();
        let writer = std::thread::Builder::new()
            .name("rnaa-extract-write".into())
            .spawn(move || {
                let mut output = HashingWriter::new(destination);
                for mut block in received {
                    output.write_all(&block)?;
                    written.fetch_add(block.len() as u64, Ordering::Release);
                    block.clear();
                    let _ = recycle.send(block);
                }
                Ok(output)
            })?;
        Ok(Self {
            path,
            kind,
            filling: Vec::with_capacity(BLOCK),
            blocks: Some(blocks),
            empty,
            writer: Some(writer),
        })
    }

    fn send(&mut self) -> Result<()> {
        if self.filling.is_empty() {
            return Ok(());
        }
        let next = match self.empty.try_recv() {
            Ok(block) => block,
            Err(TryRecvError::Empty | TryRecvError::Disconnected) => Vec::with_capacity(BLOCK),
        };
        let block = std::mem::replace(&mut self.filling, next);
        let sender = self.blocks.as_ref().context("output file is closed")?;
        if sender.send(block).is_err() {
            // The writer stops only after a failed write, which it returns.
            self.close()?;
            anyhow::bail!("extraction writer stopped before its input ended");
        }
        Ok(())
    }

    fn close(&mut self) -> Result<HashingWriter<Destination>> {
        self.blocks = None;
        self.writer
            .take()
            .context("output file is already closed")?
            .join()
            .map_err(|_| anyhow::anyhow!("extraction writer panicked"))?
            .with_context(|| format!("failed to write {}", self.path.display()))
    }

    /// Close the file under the role of a mate that is known only now.
    fn finish(
        mut self,
        role: Option<(PathBuf, ArtifactKind)>,
        fence: &Fence<'_>,
    ) -> Result<ManifestArtifact> {
        use rnaa_runtime::file_identity::same_observation;

        fence.poll()?;
        let (destination, digest) = self.close()?.finish();
        let file = match destination {
            Destination::File(file) => file,
            Destination::Reader(reader) => {
                reader.finish();
                return Ok(ManifestArtifact::from_digest(
                    self.kind.as_str(),
                    &self.path,
                    digest,
                ));
            }
        };
        file.sync_all()?;
        if let Some((path, kind)) = role {
            fs::rename(&self.path, &path)?;
            (self.path, self.kind) = (path, kind);
        }
        let written = file.metadata()?;
        let named = self.path.symlink_metadata().map_err(|error| {
            if error.kind() == std::io::ErrorKind::NotFound {
                tag(error.into(), Condition::InputChanged)
            } else {
                error.into()
            }
        })?;
        if written.len() != digest.bytes || !same_observation(&written, &named) {
            return Err(Condition::InputChanged.with_message(format_args!(
                "extracted FASTQ changed before publication: {}",
                self.path.display()
            )));
        }
        let artifact = ManifestArtifact::from_digest(self.kind.as_str(), &self.path, digest);
        artifact.remember_written(&file, fence)?;
        Ok(artifact)
    }
}

impl Drop for OutputFile {
    fn drop(&mut self) {
        self.blocks = None;
        if let Some(writer) = self.writer.take() {
            let _ = writer.join();
        }
    }
}

/// The files of a layout. Those of joined mates get their role at the end.
fn roles(layout: LibraryLayout) -> &'static [(ArtifactKind, &'static str)] {
    match layout {
        LibraryLayout::PairedJoined => &[
            (ArtifactKind::FastqR1, "_block1"),
            (ArtifactKind::FastqR2, "_block2"),
        ],
        LibraryLayout::Paired => &[
            (ArtifactKind::FastqR1, "_R1"),
            (ArtifactKind::FastqR2, "_R2"),
        ],
        _ => &[(ArtifactKind::FastqSingle, "")],
    }
}

pub(super) struct Output {
    files: Vec<OutputFile>,
    /// Final path and kind of each mate, for files that start as blocks.
    mates: Option<[(PathBuf, ArtifactKind); 2]>,
    pub claim: ResourceReservation,
    /// Handed on in memory, so no disk is promised for the reads.
    streamed: bool,
    /// How long to wait for disk space that others use.
    wait: Duration,
    limits: OutputLimits,
    /// Bytes handed to the writers, and bytes the writers have written.
    sent: u64,
    written: Arc<AtomicU64>,
    accepted: u64,
    /// The output position up to which disk space is promised.
    promised: u64,
}

#[derive(Clone, Copy)]
pub(super) struct OutputLimits {
    /// Configured maximum; `None` leaves the size to the disk reservation.
    pub maximum: Option<u64>,
    /// Size derived from the archive's description.
    pub expected: Option<u64>,
}

impl OutputLimits {
    /// Disk promise at an output position, given what is already written.
    fn promise(self, sent: u64) -> u64 {
        let window = sent.saturating_add(WINDOW);
        self.expected
            .unwrap_or(0)
            .max(window)
            .min(self.maximum.unwrap_or(u64::MAX))
    }

    pub fn initial(self) -> u64 {
        self.promise(0)
    }
}

impl Output {
    pub fn open(
        run: &RunRecord,
        directory: &Path,
        claim: ResourceReservation,
        (limits, wait): (OutputLimits, Duration),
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
        let joined = run.library_layout == LibraryLayout::PairedJoined;
        let mates = joined.then(|| {
            [ArtifactKind::FastqR1, ArtifactKind::FastqR2].map(|kind| {
                let suffix = if kind == ArtifactKind::FastqR1 {
                    "_R1"
                } else {
                    "_R2"
                };
                let name = format!("{}{suffix}.fastq", run.run_accession);
                (directory.join(name), kind)
            })
        });
        let written = Arc::new(AtomicU64::new(0));
        let files = roles(run.library_layout)
            .iter()
            .map(|&(kind, suffix)| {
                let path = directory.join(format!("{}{suffix}.fastq", run.run_accession));
                OutputFile::create(path, kind, Arc::clone(&written))
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(Self {
            files,
            mates,
            claim,
            streamed: false,
            wait,
            limits,
            sent: 0,
            written,
            accepted: 0,
            promised: limits.initial(),
        })
    }

    /// Hand the reads of a run to `MateReader`s instead of files.
    pub fn stream(
        run: &RunRecord,
        directory: &Path,
        claim: ResourceReservation,
    ) -> Result<(Self, Vec<MateReader>, Written)> {
        fs::create_dir_all(directory)?;
        let written = Arc::new(AtomicU64::new(0));
        let roles = roles(run.library_layout);
        let (writers, readers, passed) = pipe(Link::TO_TRIMMING, roles.len());
        let files = roles
            .iter()
            .zip(writers)
            .map(|(&(kind, suffix), writer)| {
                let path = directory.join(format!("{}{suffix}.fastq", run.run_accession));
                let destination = Destination::Reader(writer);
                OutputFile::start(path, kind, Arc::clone(&written), destination)
            })
            .collect::<Result<Vec<_>>>()?;
        let output = Self {
            files,
            mates: None,
            claim,
            streamed: true,
            wait: Duration::ZERO,
            limits: OutputLimits {
                maximum: None,
                expected: None,
            },
            sent: 0,
            written,
            accepted: 0,
            promised: u64::MAX,
        };
        let readers = readers.into_iter().map(MateReader::new).collect();
        Ok((output, readers, passed))
    }

    fn resize(&mut self, future: u64, fence: &Fence<'_>) -> Result<()> {
        let mut proposal = self.claim.snapshot().requested.clone();
        proposal.disks[0].bytes = future
            .checked_add(META)
            .context("extractor output promise overflows")?;
        if let Some(wait) = self
            .claim
            .resize_when_disk_allows(proposal, self.wait, fence)?
        {
            return Err(needs(Condition::ResourceRefused.with_message(format_args!(
                "extraction cannot go on: its next output {wait}, and waiting for up to {} s did not help; free space and retry",
                self.wait.as_secs(),
            )), Need::resource(wait.resource)));
        }
        Ok(())
    }

    pub fn write(&mut self, role: usize, bytes: &[u8], fence: &Fence<'_>) -> Result<()> {
        self.accepted += bytes.len() as u64;
        if self
            .limits
            .maximum
            .is_some_and(|maximum| self.accepted > maximum)
        {
            return Err(needs(Condition::ResourceRefused.with_message(
                "extracted FASTQ output exceeds extract.max_output_bytes; raise it, or set it to 0 for no fixed limit",
            ), Need::Setting("extract.max_output_bytes")));
        }
        let mut bytes = bytes;
        while !bytes.is_empty() {
            let file = &mut self.files[role];
            let count = bytes.len().min(BLOCK - file.filling.len());
            file.filling.extend_from_slice(&bytes[..count]);
            bytes = &bytes[count..];
            if file.filling.len() == BLOCK {
                self.send(role, fence)?;
            }
        }
        Ok(())
    }

    /// Write the text that a batch of spots has for each file, a part of each in turn.
    /// Trimming reads the mates in step, and the text of one can be many times as long.
    pub fn write_batch(&mut self, texts: &[Vec<u8>], fence: &Fence<'_>) -> Result<()> {
        let longest = texts.iter().map(Vec::len).max().unwrap_or(0);
        let parts = if self.streamed {
            longest.div_ceil(BLOCK).max(1)
        } else {
            1
        };
        for part in 0..parts {
            for (role, text) in texts.iter().enumerate() {
                let end = |part| text.len() * part / parts;
                let text = &text[end(part)..end(part + 1)];
                if !text.is_empty() {
                    self.write(role, text, fence)?;
                }
            }
            if self.streamed {
                for role in 0..self.files.len() {
                    self.send(role, fence)?;
                }
            }
        }
        Ok(())
    }

    fn send(&mut self, role: usize, fence: &Fence<'_>) -> Result<()> {
        let end = self.sent + self.files[role].filling.len() as u64;
        // Refresh the promise before it is exceeded, and once per window so
        // that written bytes are not also counted as future ones for long.
        if !self.streamed && (end > self.promised || end / WINDOW > self.sent / WINDOW) {
            // Bytes count as future writes until their write has returned.
            let written = self.written.load(Ordering::Acquire);
            let promised = self.limits.promise(end).max(end);
            self.resize(promised - written, fence)?;
            self.promised = promised;
        }
        self.sent = end;
        self.files[role].send()
    }

    /// Close the files and return their witnesses and total size. `block_mates`
    /// gives the mate in each block of a joined run and is not used otherwise.
    pub fn finish(mut self, block_mates: [usize; 2], fence: &Fence<'_>) -> Result<FinishedOutput> {
        for role in 0..self.files.len() {
            self.send(role, fence)?;
        }
        let mut artifacts = Vec::with_capacity(self.files.len() + 1);
        for (block, file) in std::mem::take(&mut self.files).into_iter().enumerate() {
            let role = self
                .mates
                .as_ref()
                .map(|mates| mates[block_mates[block]].clone());
            artifacts.push(file.finish(role, fence)?);
        }
        if self.mates.is_some() && block_mates[0] == 1 {
            artifacts.reverse();
        }
        if !self.streamed {
            self.resize(0, fence)?;
        }
        Ok(FinishedOutput {
            artifacts,
            bytes: self.accepted,
            claim: self.claim,
        })
    }
}

pub(super) struct FinishedOutput {
    pub artifacts: Vec<ManifestArtifact>,
    pub bytes: u64,
    pub claim: ResourceReservation,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{fastq::LiveReader, test_resources};
    use std::io::Read as _;

    /// A batch of an archive has up to 65,536 spots, and its text comes at once.
    #[test]
    fn a_batch_with_much_more_text_of_one_mate_passes_through_trimming() -> Result<()> {
        let root = tempfile::tempdir()?;
        let config = test_resources::config(root.path(), 3, 2048, 1);
        let resources = ExecutionResources::open(
            &config,
            test_resources::owner(root.path(), "extract", "RUN1", None),
        )?;
        let fence = Fence::never();
        let mut project = ProjectConfig::default();
        project.quant.preprocess = true;
        let run = RunRecord::new(
            "p",
            "STUDY",
            "RUN1",
            LibraryLayout::Paired,
            rnaa_storage::RunState::Verified,
        );
        let claim = |name| resources.reserve(name, ResourceRequest::compute(0, 1), &fence);
        for lengths in [[75, 8], [8, 75], [150, 1]] {
            let trimmer = Trimmer::new(&run, &project, 2)?.context("no trimmer")?;
            let record = |spot: usize, mate: usize, length: usize| {
                let length = if spot % 50 == 0 { 100 } else { length };
                let bases: String = "ACGTTGCA"
                    .chars()
                    .cycle()
                    .skip(spot % 8)
                    .take(length)
                    .collect();
                format!("@RUN1.{spot}/{mate}\n{bases}\n+\n{}\n", "I".repeat(length))
            };
            let batch: Vec<Vec<u8>> = lengths
                .into_iter()
                .zip(1..)
                .map(|(length, mate)| {
                    let records = (1..=65_536).map(|spot| record(spot, mate, length));
                    records.collect::<String>().into_bytes()
                })
                .collect();
            let (mut output, readers, _) = Output::stream(&run, root.path(), claim("output")?)?;
            let (writers, trimmed, written) = pipe(Link::TO_MAPPING, 2);
            let guard = claim("trimming")?;
            std::thread::scope(|scope| -> Result<()> {
                let trim = scope.spawn(|| trimmer.run_live(readers, writers, &written, &guard));
                let read = |mut reader: LiveReader| {
                    let mut text = String::new();
                    reader.read_to_string(&mut text).map(|_| text)
                };
                let mates: Vec<_> = trimmed
                    .into_iter()
                    .map(|reader| scope.spawn(move || read(reader)))
                    .collect();
                for _ in 0..2 {
                    output.write_batch(&batch, &fence)?;
                }
                let finished = output.finish([0, 1], &fence)?;
                let bytes: usize = batch.iter().map(Vec::len).sum();
                assert_eq!(finished.bytes, 2 * bytes as u64);
                trim.join().expect("trimming")?;
                for mate in mates {
                    let text = mate.join().expect("reader")?;
                    assert_eq!(text.lines().count(), 4 * 2 * (65_536 / 50), "{lengths:?}");
                }
                Ok(())
            })?;
        }
        Ok(())
    }
}
