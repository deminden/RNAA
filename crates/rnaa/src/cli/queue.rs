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
    },
    /// Take runs from the queue and count them until none is left.
    ///
    /// Start one worker in each batch job, as many as you like. A worker keeps its
    /// project and all reads on a disk of its node, and writes only results to the queue.
    Work {
        /// Directory of the queue.
        directory: PathBuf,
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
    /// Connections of this worker's downloads (default: found by measuring).
    #[arg(long, value_name = "N")]
    pub(crate) connections: Option<usize>,
    /// Memory in GB (default: that of the batch job, or a share of the node by its CPUs).
    #[arg(long = "memory", value_name = "GB")]
    pub(crate) memory_gb: Option<u64>,
    /// Local disk in GB (default: four fifths of what is free).
    #[arg(long = "disk", value_name = "GB")]
    pub(crate) disk_gb: Option<u64>,
    /// Take no new runs after so many hours. In a Slurm job RNAA knows the end itself.
    #[arg(long, value_name = "HOURS")]
    pub(crate) max_hours: Option<f64>,
}
