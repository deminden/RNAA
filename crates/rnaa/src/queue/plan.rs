//! What a worker may use, from its options and the batch system.
use super::files::Limits;
use crate::cli::QueueWorkArgs;
use anyhow::{Result, bail};
use rnaa_storage::resources::{available_disk_bytes, total_disk_bytes};
use std::{
    fs,
    path::PathBuf,
    time::{Duration, Instant, SystemTime, UNIX_EPOCH},
};

/// No new run is started with less time than this left in a batch job.
const LEAST_LEFT: Duration = Duration::from_secs(20 * 60);

/// Settings of the worker, from its options and the batch system.
pub(super) struct Plan {
    pub local: PathBuf,
    pub limits: Limits,
    /// Disk that stays free for other programs.
    pub keep_free_mb: u64,
    pub connections: Option<usize>,
    pub files: Option<usize>,
    /// When no more runs are started.
    pub until: Option<Instant>,
    /// How long the runs in work may do nothing.
    pub patience: Duration,
}

const MB: u64 = 1024 * 1024;

impl Plan {
    /// `began` is when the command started, which may have worked on other queues.
    pub fn new(args: &QueueWorkArgs, id: &str, began: Instant) -> Result<Self> {
        let parent = args.local.clone().unwrap_or_else(std::env::temp_dir);
        fs::create_dir_all(&parent)?;
        if let Some(warning) = rnaa_storage::filesystem::network_warning(&parent) {
            bail!("{warning}. Give `--local` a directory on a disk of the node");
        }
        let cpu_threads = args
            .cpu_threads
            .unwrap_or_else(rnaa_runtime::usage::available_threads)
            .max(1) as u64;
        let memory_mb = match args.memory_gb {
            Some(memory) => memory.saturating_mul(1024),
            None => memory_share(cpu_threads)?,
        };
        let free_mb = available_disk_bytes(&parent)? / MB;
        let keep_free_mb = match args.keep_free_gb {
            Some(gigabytes) => (gigabytes.max(0.0) * 1024.0) as u64,
            None => super::disk::usual_reserve_mb(total_disk_bytes(&parent)?),
        };
        let disk_mb = match args.disk_gb {
            Some(disk) => disk.saturating_mul(1024),
            None => free_mb.saturating_sub(keep_free_mb),
        };
        if free_mb <= keep_free_mb {
            bail!(
                "{} has {} GB free, and {} GB are to stay free for other programs. Use another node or disk, or `--keep-free GB`",
                parent.display(),
                free_mb / 1024,
                keep_free_mb / 1024
            );
        }
        let now = Instant::now();
        let hours = args
            .max_hours
            .map(|hours| Duration::from_secs_f64(hours.max(0.0) * 3600.0))
            .map(|time| time.saturating_sub(began.elapsed()));
        let batch = batch_time_left().map(|left| left.saturating_sub(LEAST_LEFT));
        Ok(Self {
            local: parent.join(format!("{}{id}", super::disk::PREFIX)),
            keep_free_mb,
            limits: Limits {
                cpu_threads,
                memory_mb,
                disk_mb,
            },
            connections: args.connections,
            files: args.files.map(usize::from),
            patience: Duration::from_secs(args.stalled_after),
            until: hours.into_iter().chain(batch).min().map(|left| now + left),
        })
    }
}

/// Memory of the batch job, or this worker's share of the machine by its CPUs.
fn memory_share(cpu_threads: u64) -> Result<u64> {
    let number = |name: &str| {
        std::env::var(name)
            .ok()?
            .parse::<u64>()
            .ok()
            .filter(|n| *n > 0)
    };
    let given =
        number("SLURM_MEM_PER_NODE").or_else(|| Some(number("SLURM_MEM_PER_CPU")? * cpu_threads));
    if let Some(given) = given {
        return Ok(given / 10 * 9);
    }
    let limit = rnaa_storage::resources::ResourceConfig::default()
        .limits()?
        .memory_bytes
        / (1024 * 1024);
    let processors = fs::read_to_string("/proc/cpuinfo").map_or(0, |text| {
        text.lines()
            .filter(|line| line.starts_with("processor"))
            .count() as u64
    });
    let share = limit * cpu_threads.min(processors.max(1)) / processors.max(1);
    // A human index and one run need about this much.
    Ok(if processors == 0 {
        limit
    } else {
        share.max(limit.min(12 * 1024))
    })
}

/// Time until Slurm ends this job.
fn batch_time_left() -> Option<Duration> {
    let end: u64 = std::env::var("SLURM_JOB_END_TIME").ok()?.parse().ok()?;
    let now = SystemTime::now().duration_since(UNIX_EPOCH).ok()?;
    Some(Duration::from_secs(end).saturating_sub(now))
}
