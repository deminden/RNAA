//! The disk of a node, which several workers and other programs share.
//!
//! Each worker writes beside its files what its runs can still need, in `disk.json`. The
//! others leave this free. The disk is local, so that a lock on it is reliable.
use super::files::read_json;
use anyhow::Result;
use rnaa_storage::resources::available_disk_bytes;
use serde::{Deserialize, Serialize};
use std::{
    collections::HashMap,
    fs::{self, File, OpenOptions},
    path::Path,
    time::{Duration, Instant},
};

const MB: u64 = 1024 * 1024;
pub(super) const PREFIX: &str = "rnaa-queue-";
const LOCK: &str = ".rnaa-queue-disk.lock";
/// How long another worker may take to choose its runs.
const PATIENCE: Duration = Duration::from_secs(10);

#[derive(Serialize, Deserialize)]
struct Share {
    pid: u32,
    /// Beyond what its files have already.
    needed_mb: u64,
}

/// What must stay free by default: a tenth of the disk, and at least 20 GB.
pub(super) fn usual_reserve_mb(total_bytes: u64) -> u64 {
    (total_bytes / 10 / MB).max(20 * 1024)
}

/// Only one worker of the node takes runs at a time. Nothing is returned if another one
/// hangs, or if the disk has no locks: then the account is only less exact.
pub(super) fn lock(local: &Path) -> Option<File> {
    let path = local.parent()?.join(LOCK);
    let mut options = OpenOptions::new();
    options.create(true).truncate(false).write(true);
    #[cfg(unix)]
    std::os::unix::fs::OpenOptionsExt::mode(&mut options, 0o666);
    let file = options.open(path).ok()?;
    let since = Instant::now();
    while since.elapsed() < PATIENCE {
        if file.try_lock().is_ok() {
            return Some(file);
        }
        std::thread::sleep(Duration::from_millis(100));
    }
    None
}

/// Tell the others what the runs of this worker can still need.
pub(super) fn tell(local: &Path, needed_mb: u64) -> Result<()> {
    let share = Share {
        pid: std::process::id(),
        needed_mb,
    };
    let next = local.join("disk.json.new");
    fs::write(&next, serde_json::to_vec(&share)?)?;
    Ok(fs::rename(next, local.join("disk.json"))?)
}

#[cfg(unix)]
fn lives(pid: u32) -> bool {
    let Ok(pid) = i32::try_from(pid) else {
        return false;
    };
    // SAFETY: signal 0 only asks whether the process exists.
    let found = unsafe { libc::kill(pid, 0) } == 0;
    found || std::io::Error::last_os_error().raw_os_error() == Some(libc::EPERM)
}

/// What the other workers on this disk can still need.
fn others_mb(local: &Path) -> u64 {
    let entries = local.parent().map(fs::read_dir).into_iter().flatten();
    entries
        .flatten()
        .flatten()
        .filter(|entry| entry.file_name().to_string_lossy().starts_with(PREFIX))
        .map(|entry| entry.path())
        .filter(|path| path != local)
        .filter_map(|path| read_json::<Share>(&path.join("disk.json")).ok())
        .filter(|share| lives(share.pid))
        .map(|share| share.needed_mb)
        .sum()
}

/// Room for more runs, in MB, while `reserve_mb` stay free and the runs in work can still
/// grow by `needed_mb`.
pub(super) fn room_mb(local: &Path, reserve_mb: u64, needed_mb: u64) -> Result<u64> {
    let free = available_disk_bytes(local)? / MB;
    Ok(room(free, reserve_mb, needed_mb + others_mb(local)))
}

fn room(free: u64, reserve: u64, needed: u64) -> u64 {
    free.saturating_sub(reserve).saturating_sub(needed)
}

/// Bytes of the reads of each run below `project`, by the names in their paths.
pub(super) fn used_bytes(project: &Path) -> HashMap<String, u64> {
    let mut used = HashMap::new();
    let mut open = vec![(project.to_path_buf(), None)];
    while let Some((directory, run)) = open.pop() {
        // Files come and go meanwhile.
        for entry in fs::read_dir(directory).into_iter().flatten().flatten() {
            let Ok(metadata) = entry.metadata() else {
                continue;
            };
            let run = run
                .clone()
                .or_else(|| run_in(&entry.file_name().to_string_lossy()));
            if metadata.is_dir() {
                open.push((entry.path(), run));
            } else if let Some(run) = run {
                *used.entry(run).or_default() += allocated(&metadata);
            }
        }
    }
    used
}

/// Files are made as long as they will be before their bytes arrive.
fn allocated(metadata: &fs::Metadata) -> u64 {
    #[cfg(unix)]
    return std::os::unix::fs::MetadataExt::blocks(metadata) * 512;
    #[cfg(not(unix))]
    metadata.len()
}

/// The accession of a run at any place in a name.
fn run_in(name: &str) -> Option<String> {
    ["SRR", "ERR", "DRR"].iter().find_map(|prefix| {
        let start = name.find(prefix)?;
        let digits = name[start + 3..].bytes().take_while(u8::is_ascii_digit);
        let end = start + 3 + digits.count();
        (end >= start + 8).then(|| name[start..end].to_owned())
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn runs_are_known_by_their_names() -> Result<()> {
        assert_eq!(run_in("x-SRR9000001_1.fastq.gz").unwrap(), "SRR9000001");
        assert_eq!(run_in("SRR12.fastq"), None);
        let root = tempfile::tempdir()?;
        let directory = root.path().join("payload/raw/ERR1234567");
        fs::create_dir_all(&directory)?;
        fs::write(directory.join("reads.sra"), vec![1; 9000])?;
        fs::write(root.path().join("index"), vec![1; 9000])?;
        let used = used_bytes(root.path());
        assert_eq!(used.len(), 1);
        assert!(used["ERR1234567"] >= 9000);
        Ok(())
    }

    #[test]
    fn workers_that_ended_need_nothing() -> Result<()> {
        let root = tempfile::tempdir()?;
        let [own, other] = ["a", "b"].map(|name| root.path().join(format!("{PREFIX}{name}")));
        fs::create_dir(&own)?;
        fs::create_dir(&other)?;
        tell(&own, 5)?;
        tell(&other, 7)?;
        assert_eq!(others_mb(&own), 7);
        fs::write(
            other.join("disk.json"),
            r#"{"pid": 2147483647, "needed_mb": 7}"#,
        )?;
        assert_eq!(others_mb(&own), 0);
        assert!(lock(&own).is_some());
        Ok(())
    }

    /// Three workers take runs as they fit, and the files of each run grow up to its need.
    #[test]
    fn workers_together_never_use_the_reserve() {
        const DISK: u64 = 1000;
        const RESERVE: u64 = 200;
        let mut state = 5_u64;
        let mut random = |most: u64| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            (state >> 33) % most
        };
        // The need and the files of each run.
        let mut workers = vec![Vec::<(u64, u64)>::new(); 3];
        let (mut counted, mut waited) = (0, 0);
        for _ in 0..20_000 {
            let worker = random(3) as usize;
            let all = || workers.iter().flatten();
            let free = DISK - all().map(|(_, used)| used).sum::<u64>();
            assert!(free >= RESERVE, "{workers:?}");
            let needed = all().map(|(need, used)| need - used).sum();
            let wanted = 20 + random(200);
            if wanted <= room(free, RESERVE, needed) {
                workers[worker].push((wanted, 0));
            } else {
                waited += 1;
            }
            for run in &mut workers[worker] {
                run.1 = (run.1 + random(60)).min(run.0);
            }
            let before = workers[worker].len();
            workers[worker].retain(|(need, used)| used < need);
            counted += before - workers[worker].len();
        }
        assert!(counted > 1000 && waited > 1000, "{counted} {waited}");
    }
}
