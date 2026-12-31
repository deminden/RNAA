//! Counts of runs whose reads went from trimming to mapping in memory.
//!
//! They wait in this process for the jobs that publish the trimming report and the counts.
//! If the process ends before that, nothing is lost but time: the archive is decoded again.
use super::{QuantIndexGroup, native::Mapped};
use crate::fastq::LiveReader;
use anyhow::Result;
use rnaa_storage::{
    CleanupMode, CleanupWhen, Fence, LibraryLayout, ProjectConfig, RunRecord,
    config::FastqRetention, resources::ExecutionResources,
};
use std::{
    collections::HashMap,
    path::{Path, PathBuf},
    sync::{Arc, LazyLock, Mutex, MutexGuard, OnceLock},
    time::Duration,
};

/// The index and the threads for mapping reads as they are trimmed.
#[derive(Clone)]
pub struct DirectMapping {
    pub index: Arc<OnceLock<QuantIndexGroup>>,
    pub threads: usize,
}

impl std::fmt::Debug for DirectMapping {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(formatter, "DirectMapping({} threads)", self.threads)
    }
}

/// Whether nobody wants the trimmed reads as files: they would be deleted as soon as the
/// run is counted.
pub fn suits_project(config: &ProjectConfig) -> bool {
    let quant = &config.quant;
    let cleaned = matches!(quant.cleanup, CleanupMode::Fastq | CleanupMode::All)
        && quant.cleanup_on != CleanupWhen::Never;
    let deleted = match cleaned {
        true => quant.trash_days == 0,
        false => matches!(
            quant.fastq_retention,
            FastqRetention::None | FastqRetention::Original
        ),
    };
    quant.preprocess
        && deleted
        && config.storage.shared_root.is_empty()
        // Otherwise the sample of fragment lengths depends on the mapping threads.
        && quant.fragment_length_threads > 0
}

/// Whether the reads of a run need no look at the files before they are mapped.
pub fn suits_run(run: &RunRecord) -> bool {
    matches!(
        run.library_layout,
        LibraryLayout::Single | LibraryLayout::Paired
    ) && super::pairing::AssumedPairs::of(run).is_none()
}

pub(crate) struct Direct {
    extraction: String,
    settings: Settings,
    pub mapped: Mapped,
}

/// What the counts depend on beside the reads.
#[derive(PartialEq)]
struct Settings {
    index_sha256: String,
    strand: rnaa_storage::config::QuantStrand,
    unique_counts: bool,
    fragment_length_threads: usize,
}

impl Settings {
    fn of(group: &QuantIndexGroup, config: &ProjectConfig) -> Self {
        Self {
            index_sha256: group.index_input().checksum.clone(),
            strand: config.quant.strand,
            unique_counts: config.quant.unique_counts,
            fragment_length_threads: config.quant.fragment_length_threads,
        }
    }
}

type Waiting = HashMap<(PathBuf, String), Direct>;
static WAITING: LazyLock<Mutex<Waiting>> = LazyLock::new(Mutex::default);

fn waiting() -> MutexGuard<'static, Waiting> {
    WAITING.lock().expect("direct counts")
}

fn key(root: &Path, run: &str) -> (PathBuf, String) {
    let root = root.canonicalize().unwrap_or_else(|_| root.into());
    (root, run.into())
}

/// Whether counts of this run wait, of this extraction if one is given.
pub fn waits(root: &Path, run: &str, extraction: Option<&str>) -> bool {
    let waiting = waiting();
    let found = waiting.get(&key(root, run));
    found.is_some_and(|direct| extraction.is_none_or(|id| direct.extraction == id))
}

pub(crate) fn keep(root: &Path, run: &str, direct: Direct) {
    waiting().insert(key(root, run), direct);
}

/// Counts that nobody will use give their memory back.
pub fn forget(root: &Path, run: &str) {
    waiting().remove(&key(root, run));
}

/// The counts of this extraction, if they were made with the present settings.
pub(crate) fn take(
    root: &Path,
    run: &str,
    extraction: &str,
    group: &QuantIndexGroup,
    config: &ProjectConfig,
) -> Option<Mapped> {
    let direct = waiting().remove(&key(root, run))?;
    let current = direct.extraction == extraction && direct.settings == Settings::of(group, config);
    current.then_some(direct.mapped)
}

/// Reads that arrive while they are mapped.
pub(crate) struct Arriving {
    pub readers: Vec<LiveReader>,
    /// At most.
    pub fragments: u64,
    /// Of each mate, at most.
    pub text_bytes: u64,
    /// Whether the command counts with one thread.
    pub one_thread: bool,
}

/// Mapping waits only this long for memory. Until it starts, the job holds what it needs
/// for decoding, for which others can wait in turn.
const LONGEST_WAIT: Duration = Duration::from_secs(120);

impl DirectMapping {
    pub(crate) fn map(
        &self,
        run: &RunRecord,
        extraction: &str,
        reads: Arriving,
        config: &ProjectConfig,
        (resources, output): (&ExecutionResources, &Path),
        fence: &Fence<'_>,
    ) -> Result<Direct> {
        let group = self
            .index
            .get()
            .ok_or_else(|| anyhow::anyhow!("the index for mapping is not known yet"))?;
        let mut config = config.clone();
        config.quant.threads = self.threads.max(1);
        let resources = &resources.clone().with_shorter_timeout(LONGEST_WAIT);
        Ok(Direct {
            extraction: extraction.into(),
            settings: Settings::of(group, &config),
            mapped: group.map_live(run, reads, &config, resources, output, fence)?,
        })
    }
}
