//! What workers write about runs and about themselves.
use super::*;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub(in crate::queue) enum Outcome {
    Done,
    PermanentData,
    NeedsSetting,
    NeedsResources,
    Temporary,
    /// The worker ended before the run did. This is not held against the run.
    Returned,
    /// The worker could not count, whatever the run. Another one can take it.
    WorkerFailed,
    /// Too few of its reads passed trimming, which another attempt cannot change.
    ExcludedByQuality,
    /// It did nothing for long and was ended, twice.
    Stalled,
}

impl Outcome {
    pub(super) const ALL: [Self; 9] = [
        Self::Done,
        Self::PermanentData,
        Self::NeedsSetting,
        Self::NeedsResources,
        Self::Temporary,
        Self::Returned,
        Self::WorkerFailed,
        Self::ExcludedByQuality,
        Self::Stalled,
    ];

    /// Those with a mark beside the record, see [`Self::in_name`].
    pub(super) const MARKED: [Self; 2] = [Self::ExcludedByQuality, Self::Stalled];

    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Done => "done",
            Self::PermanentData => "permanent_data",
            Self::NeedsSetting => "needs_setting",
            Self::NeedsResources => "needs_resources",
            Self::Temporary => "temporary",
            Self::Returned => "returned",
            Self::WorkerFailed => "worker_failed",
            Self::ExcludedByQuality => "excluded_by_quality",
            Self::Stalled => "stalled",
        }
    }

    /// How the record is named. Workers before 0.15.3 would take a run again whose record
    /// has a name that they do not know, so a later outcome has theirs and a mark beside it.
    pub(super) fn in_name(self) -> &'static str {
        if Self::MARKED.contains(&self) {
            Self::NeedsSetting.as_str()
        } else {
            self.as_str()
        }
    }
}

impl From<FailureClass> for Outcome {
    fn from(class: FailureClass) -> Self {
        match class {
            FailureClass::PermanentData => Self::PermanentData,
            FailureClass::NeedsSetting => Self::NeedsSetting,
            FailureClass::NeedsResources => Self::NeedsResources,
            FailureClass::Temporary => Self::Temporary,
        }
    }
}

/// How one attempt ended; the content of its record.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(in crate::queue) struct Record {
    pub schema_version: u32,
    pub run: String,
    pub attempt: u32,
    pub outcome: Outcome,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stage: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reason: Option<String>,
    /// The setting or resource that a repetition needs.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub needs: Option<String>,
    pub worker: String,
    pub limits: Limits,
    pub rnaa_version: String,
    pub claimed_at: String,
    pub finished_at: String,
    pub seconds: f64,
    /// Seconds of each step in this attempt.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub steps: Option<RunSeconds>,
    pub download_bytes: u64,
}

impl Record {
    /// Whether a worker with these limits can take a run that lacked memory or disk.
    pub fn suits(&self, limits: Limits, attempts: &Attempts, most: u32) -> bool {
        limits.exceed(self.limits) || self.may_be_wrong() && attempts.used() < most
    }

    /// Workers before 0.15.1 blamed the run that was mapped when the memory was used up,
    /// also if earlier runs held it.
    fn may_be_wrong(&self) -> bool {
        let old = ["0.13.", "0.14.", "0.15.0"];
        self.reason
            .as_deref()
            .is_some_and(|reason| reason.contains("reached its memory limit"))
            && old.iter().any(|old| self.rnaa_version.starts_with(old))
    }
}

/// What a worker can use.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize)]
pub(in crate::queue) struct Limits {
    pub cpu_threads: u64,
    pub memory_mb: u64,
    pub disk_mb: u64,
}

impl Limits {
    /// Whether a run that did not fit into `earlier` deserves another attempt.
    pub(super) fn exceed(self, earlier: Self) -> bool {
        let more = |now: u64, before: u64| now >= before + before / 2;
        more(self.memory_mb, earlier.memory_mb) || more(self.disk_mb, earlier.disk_mb)
    }
}

/// What a worker says about itself; `workers/ID.json`.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub(in crate::queue) struct Worker {
    pub id: String,
    pub node: String,
    pub job: Option<String>,
    pub started_at: String,
    pub limits: Limits,
    pub rnaa_version: String,
    /// Runs in work.
    pub runs: Vec<String>,
    pub done: u64,
    pub failed: u64,
    pub finished: bool,
    /// Paired-end runs that it counted without a measured fragment length.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub assumed_fragment_lengths: Vec<String>,
    /// Why it stopped although there was work.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub problem: Option<String>,
    /// Attempts by their outcome.
    #[serde(default)]
    pub attempts: BTreeMap<String, u64>,
    /// Like the block of that name in the metrics of `run`, without its runs.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub utilisation: Option<serde_json::Value>,
    /// What it does now. Workers before 0.15.0 do not tell.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub live: Option<Live>,
    /// Whether it knows `queue drain`.
    #[serde(default)]
    pub can_drain: bool,
    /// It counts nothing.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub only_draws: bool,
    /// It finishes what it has begun, and takes no more.
    #[serde(default)]
    pub draining: bool,
}

/// What the last sign of a worker says about it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(in crate::queue) enum Life {
    Working,
    /// It still owns its runs for a while.
    Silent,
    Gone,
}

/// What the names of the files say about a run.
#[derive(Clone, Debug, PartialEq)]
pub(in crate::queue) enum State {
    Waiting,
    Running,
    /// Its worker is silent, and may lose it soon.
    Uncertain,
    /// Its worker is gone.
    Abandoned,
    Done,
    /// It is tried again, now or later.
    Failed(Outcome),
    /// Not tried again without a change.
    Given(Outcome),
}

#[derive(Clone, Default)]
pub(in crate::queue) struct Attempts {
    pub last: u32,
    pub(super) outcome: Option<Outcome>,
    pub(super) retry: bool,
    /// The outcome whose mark is there.
    pub(super) mark: Option<Outcome>,
    /// Attempts whose worker gave the run back.
    pub(super) returned: u32,
    /// Attempts whose worker could not count.
    pub(super) excused: u32,
}

/// A run that ends every worker must not go round for ever.
pub(super) const MOST_EXCUSED: u32 = 6;

impl Attempts {
    /// Attempts that count against the run. One that ended without a word does, as
    /// the run may have been the reason.
    pub fn used(&self) -> u32 {
        self.last
            .saturating_sub(self.returned + self.excused.min(MOST_EXCUSED))
    }

    pub fn outcome(&self) -> Option<Outcome> {
        self.outcome
    }
}
