//! Arguments of `rnaa queue`.
use clap::{Args, Subcommand};
use std::path::PathBuf;

#[derive(Args, Debug)]
pub(crate) struct QueueArgs {
    #[command(subcommand)]
    pub(crate) command: QueueCommand,
}

#[derive(Subcommand, Debug)]
pub(crate) enum QueueCommand {
    /// Make a queue on shared storage from the runs, reference and settings of the
    /// project, or add the project's new runs to it.
    Create {
        /// New directory that every node of the cluster can reach.
        directory: PathBuf,
        /// Attempts for each run before a temporary failure counts as final (default 4).
        #[arg(long)]
        max_attempts: Option<u32>,
        /// Table that says which runs come first, as for `queue prioritize`.
        #[arg(long, value_name = "FILE")]
        priority: Option<PathBuf>,
        /// Finish groups that are begun before new ones, as for `queue prioritize`.
        #[arg(long, value_name = "WITHIN", num_args = 0..=1, require_equals = true, default_missing_value = "0", value_parser = parse_within)]
        complete_groups: Option<Within>,
        /// Also draw so many bootstrap samples of each counted run, with processors that
        /// counting leaves free. They go to `draws/`, in the form of `rnaa export --draws`.
        #[arg(long, value_name = "N")]
        draws: Option<u32>,
        /// Their seed (default: `quant.bootstrap_seed`).
        #[arg(long, value_name = "SEED", requires = "draws")]
        draw_seed: Option<u64>,
        /// Draw nothing for the runs of this file, such as those whose samples exist elsewhere:
        /// one accession in each line, or in the first column. Later files add to the list.
        #[arg(long, value_name = "FILE", requires = "draws")]
        draws_except: Option<PathBuf>,
        /// Draw nothing for the runs that are counted already and have no samples here.
        #[arg(long, requires = "draws")]
        draws_from_now: bool,
    },
    /// Only draw bootstrap samples of counted runs, for a queue with `create --draws`.
    ///
    /// Such a job needs no internet and little disk. It ends when no counted run is left.
    Draw {
        /// Directory of the queue.
        directory: PathBuf,
        /// Only this run, whatever others do.
        #[arg(hide = true)]
        run: Option<String>,
        /// CPU threads (default: those of the batch job).
        #[arg(long, value_name = "N")]
        cpu_threads: Option<usize>,
        /// Wait for more runs as long as a worker counts.
        #[arg(long, conflicts_with = "run")]
        follow: bool,
    },
    /// Say which runs come first, also while workers are active.
    ///
    /// Workers look at it whenever they take a run. Runs in work go on.
    Prioritize {
        /// Directory of the queue.
        directory: PathBuf,
        /// Tab-separated table with the columns run_accession, priority (a whole number, the
        /// highest first; 0 without one) and, if you like, group. Other runs stay as they are.
        #[arg(required_unless_present = "complete_groups")]
        file: Option<PathBuf>,
        /// Finish groups that are begun before new ones of the same priority, or of one that is
        /// higher by at most WITHIN. `off` ends this.
        #[arg(long, value_name = "WITHIN", num_args = 0..=1, require_equals = true, default_missing_value = "0", value_parser = parse_within)]
        complete_groups: Option<Within>,
    },
    /// Take runs from the queue and count them until none is left.
    ///
    /// Start one worker in each batch job, as many as you like. A worker keeps its
    /// project and all reads on a disk of its node, and writes only results to the queue.
    Work {
        /// Directory of the queue. With several, the next one follows when nothing is left.
        #[arg(required = true, value_name = "DIRECTORY")]
        directories: Vec<PathBuf>,
        #[command(flatten)]
        options: QueueWorkArgs,
    },
    /// Show how far the queue is, and why runs failed.
    Status {
        /// Directory of the queue.
        directory: PathBuf,
        /// Emit a machine-readable report.
        #[arg(long)]
        json: bool,
    },
    /// Put failed runs back, and let a stopped queue go on.
    Retry {
        /// Directory of the queue.
        directory: PathBuf,
        /// Only these runs. By default all but those whose data cannot be used.
        #[arg(value_name = "RUN")]
        runs: Vec<String>,
    },
    /// Let the workers finish the runs that they have, and take no more.
    Stop {
        /// Directory of the queue.
        directory: PathBuf,
    },
    /// Let single workers finish the runs that they have begun, and give the others back.
    Drain {
        /// Directory of the queue.
        directory: PathBuf,
        /// Their identifiers, nodes or batch jobs, as `queue status` shows them.
        #[arg(required = true, value_name = "WORKER")]
        workers: Vec<String>,
        /// Give back downloads too of which less than this part is here, such as 0.3.
        #[arg(long, value_name = "SHARE")]
        now_if_under: Option<f64>,
    },
    /// Bring the finished counts into this project, to analyse them.
    Collect {
        /// Directory of the queue.
        directory: PathBuf,
    },
}

#[derive(Args, Debug)]
pub(crate) struct QueueWorkArgs {
    /// Directory on a disk of the node (default: $TMPDIR or /tmp).
    #[arg(long, value_name = "DIR")]
    pub(crate) local: Option<PathBuf>,
    /// CPU threads of this worker (default: those of the batch job).
    #[arg(long, value_name = "N")]
    pub(crate) cpu_threads: Option<usize>,
    /// Files that this worker fetches at once (default: 2, and up to 8 while its processors
    /// wait for reads).
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u8).range(1..=64))]
    pub(crate) files: Option<u8>,
    /// Connections of this worker's downloads (default: found by measuring).
    #[arg(long, value_name = "N")]
    pub(crate) connections: Option<usize>,
    /// Memory in GB (default: that of the batch job, or a share of the node by its CPUs).
    #[arg(long = "memory", value_name = "GB")]
    pub(crate) memory_gb: Option<u64>,
    /// Local disk in GB (default: what is free, without --keep-free).
    #[arg(long = "disk", value_name = "GB")]
    pub(crate) disk_gb: Option<u64>,
    /// Disk in GB that stays free for other programs. No new runs are taken while more would
    /// be needed (default: a tenth of the disk, and at least 20).
    #[arg(long = "keep-free", value_name = "GB")]
    pub(crate) keep_free_gb: Option<f64>,
    /// Draw bootstrap samples instead of counting the next run while more than N counted runs
    /// of the queue lack them. Without it, counting comes first. For `create --draws`.
    #[arg(long, value_name = "N")]
    pub(crate) max_undrawn: Option<usize>,
    /// Seconds without any work after which the counting command is ended.
    #[arg(long, hide = true, value_name = "SECONDS", default_value_t = 1200)]
    pub(crate) stalled_after: u64,
    /// Take no new runs after so many hours. In a Slurm job RNAA knows the end itself.
    #[arg(long, value_name = "HOURS")]
    pub(crate) max_hours: Option<f64>,
}

/// The value of `--complete-groups`: a difference of priorities, or nothing for `off`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Within(pub(crate) Option<i64>);

fn parse_within(text: &str) -> Result<Within, String> {
    if text == "off" {
        return Ok(Within(None));
    }
    let within = text.parse().ok().filter(|within| *within >= 0);
    within
        .map(|within| Within(Some(within)))
        .ok_or_else(|| "give a whole number from 0 on, or `off`".into())
}
