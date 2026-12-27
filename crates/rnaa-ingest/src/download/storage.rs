//! Cooperative active-size admission. This is an observed-size gate, not a quota.
use anyhow::{Context, Result};
use rnaa_runtime::DeadlineReason;
use rnaa_storage::{
    Database, Fence, ProjectConfig, ProjectPaths,
    error::{Condition, Need, needs},
    resources::{ExecutionResources, ResourceRequest},
    storage_usage::ACTIVE_ROOTS,
};
use serde::Serialize;
use std::{
    collections::BTreeMap,
    fs,
    io::ErrorKind,
    thread,
    time::{Duration, Instant},
};
use walkdir::WalkDir;

const MAX_DEPTH: usize = 64;
const INSPECTION_MEMORY_BYTES: u64 = 64 * 1024 * 1024;
const POLL: Duration = Duration::from_millis(200);

#[derive(Serialize)]
struct Usage {
    total_bytes: u64,
    categories: BTreeMap<&'static str, u64>,
}

fn scan(paths: &ProjectPaths, fence: &Fence<'_>) -> Result<Usage> {
    let mut usage = Usage {
        total_bytes: 0,
        categories: BTreeMap::new(),
    };
    for &name in ACTIVE_ROOTS {
        fence.poll()?;
        let root = paths.root.join(name);
        match fs::symlink_metadata(&root) {
            Err(error) if error.kind() == ErrorKind::NotFound => continue,
            Err(error) => {
                return Err(error).with_context(|| {
                    format!("cannot inspect active storage root {}", root.display())
                });
            }
            Ok(metadata) if metadata.is_symlink() => return Err(Condition::InputChanged.with_message(format_args!(
                "cannot establish active storage usage through symlink root {}; inspect `rnaa storage usage --details` or clear the active-size limit",
                root.display()
            ))),
            Ok(_) => {}
        }
        let mut bytes = 0_u64;
        for entry in WalkDir::new(&root)
            .follow_links(false)
            .follow_root_links(false)
            // WalkDir buffers the unread siblings when it closes a handle.
            // Keep one handle per level, including the depth check below.
            .max_open(MAX_DEPTH + 2)
            .max_depth(MAX_DEPTH + 1)
        {
            fence.poll()?;
            let entry = match entry {
                Ok(entry) => entry,
                // Owned cleanup can remove an entry while the observation runs.
                Err(error) if error.io_error().is_some_and(|e| e.kind() == ErrorKind::NotFound) => continue,
                Err(error) => return Err(error).context("active storage inspection is incomplete; inspect `rnaa storage usage --details`"),
            };
            if entry.depth() > MAX_DEPTH && entry.file_type().is_dir() {
                return Err(Condition::ResourceRefused.with_message(format_args!(
                    "active storage inspection exceeds {MAX_DEPTH} directory levels at {}; inspect `rnaa storage usage --details`",
                    entry.path().display()
                )));
            }
            if !entry.file_type().is_file() {
                continue;
            }
            let metadata = match entry.metadata() {
                Ok(metadata) => metadata,
                Err(error)
                    if error
                        .io_error()
                        .is_some_and(|e| e.kind() == ErrorKind::NotFound) =>
                {
                    continue;
                }
                Err(error) => return Err(error).context("cannot measure active storage file"),
            };
            bytes = bytes
                .checked_add(metadata.len())
                .context("active storage byte count overflows")?;
        }
        usage.total_bytes = usage
            .total_bytes
            .checked_add(bytes)
            .context("active storage byte count overflows")?;
        usage.categories.insert(name, bytes);
    }
    fence.poll()?;
    Ok(usage)
}

/// Bytes in the directories that the limit counts.
pub(super) fn used_bytes(paths: &ProjectPaths, fence: &Fence<'_>) -> Result<u64> {
    Ok(scan(paths, fence)?.total_bytes)
}

/// The project stayed above its limit with nothing left that could free space.
pub(super) fn exceeded(used: u64, limit: u64, waited: Duration) -> anyhow::Error {
    needs(Condition::ResourceRefused.with_message(format_args!(
        "the project has {used} bytes, its limit is {limit}, and nothing was left to finish for {} seconds. Quantified runs free their reads with `--fastq-retention none` and their archives with `--cleanup sra --trash-days 0`; otherwise raise the limit",
        waited.as_secs()
    )), Need::Resource("disk"))
}

struct WaitBudget {
    started: Instant,
    timeout: Duration,
    limit: u64,
    last: Option<u64>,
}
impl DeadlineReason for WaitBudget {
    fn expired(&self) -> anyhow::Error {
        let observed = self.last.map_or_else(
            || "usage has not been fully inspected".into(),
            |bytes| format!("last fully observed usage {bytes} bytes"),
        );
        needs(Condition::ResourceRefused.with_message(format_args!(
            "active storage wait exceeded {} seconds: limit {} bytes, {observed}; retained generations, transfer caches and in-flight files count toward this gate; inspect `rnaa storage usage --details`, safely clean unused data or raise the limit, then retry",
            self.timeout.as_secs(),
            self.limit
        )), Need::Resource("disk"))
    }
}

pub(crate) fn wait(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    admission: &ExecutionResources,
    run: &str,
    fence: &Fence<'_>,
) -> Result<()> {
    let Some(limit) = config.storage.active_size_limit()? else {
        return Ok(());
    };
    let mut budget = WaitBudget {
        started: Instant::now(),
        timeout: admission.timeout(),
        limit,
        last: None,
    };
    let mut reported = false;
    loop {
        let usage = {
            let fence = &fence.with_deadline(budget.started, budget.timeout, &budget);
            // Covers the process baseline and the bounded directory buffers.
            let _guard = admission.reserve(
                "storage-inspect",
                ResourceRequest::compute(1, INSPECTION_MEMORY_BYTES),
                fence,
            )?;
            scan(paths, fence)?
        };
        budget.last = Some(usage.total_bytes);
        fence
            .with_deadline(budget.started, budget.timeout, &budget)
            .poll()?;
        if usage.total_bytes < limit {
            if reported {
                db.append_event("download", Some(run), "active storage capacity available", serde_json::json!({"limit_bytes":limit,"usage":usage,"waited_ms":budget.started.elapsed().as_millis()}))?;
            }
            return Ok(());
        }
        if !reported {
            db.append_event("download", Some(run), "waiting for active storage capacity", serde_json::json!({"limit_bytes":limit,"wait_seconds":budget.timeout.as_secs(),"usage":usage}))?;
            tracing::info!(
                run,
                limit_bytes = limit,
                used_bytes = usage.total_bytes,
                "waiting for active storage capacity"
            );
            reported = true;
        }
        drop(usage);
        // No scan reservation, transaction or traversal buffers survive the wait.
        thread::sleep(POLL.min(budget.timeout.saturating_sub(budget.started.elapsed())));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_storage::error::condition;
    #[test]
    fn scan_counts_only_active_roots_and_cancellation_interrupts_traversal() -> Result<()> {
        let root = tempfile::tempdir()?;
        let paths = ProjectPaths::new(root.path());
        fs::create_dir_all(paths.root.join("raw"))?;
        fs::create_dir_all(paths.root.join(".rnaa_transfers"))?;
        fs::write(paths.root.join("raw/one"), b"1234")?;
        fs::hard_link(paths.root.join("raw/one"), paths.root.join("raw/two"))?;
        fs::write(paths.root.join(".rnaa_transfers/partial"), b"123")?;
        fs::create_dir_all(paths.root.join(".rnaa_codec_scratch/live"))?;
        fs::write(paths.root.join(".rnaa_codec_scratch/live/old.h5"), b"old")?;
        fs::write(paths.root.join("outside"), b"not active")?;
        let usage = scan(&paths, &Fence::never())?;
        assert_eq!(usage.total_bytes, 11);
        assert_eq!(usage.categories["raw"], 8); // Logical hardlink paths count twice.
        assert_eq!(usage.categories[".rnaa_transfers"], 3);
        assert_eq!(
            fs::read(paths.root.join(".rnaa_codec_scratch/live/old.h5"))?,
            b"old"
        );
        for index in 0..100 {
            fs::write(paths.root.join(format!("raw/{index}")), b"data")?;
        }
        let calls = std::sync::atomic::AtomicUsize::new(0);
        let probe = || {
            if calls.fetch_add(1, std::sync::atomic::Ordering::Relaxed) > 20 {
                return Err(Condition::Cancelled.into());
            }
            Ok(())
        };
        let fence = Fence::with_interval(&probe, Duration::ZERO);
        let error = scan(&paths, &fence)
            .err()
            .context("scan ignored cancellation")?;
        assert_eq!(condition(&error), Some(Condition::Cancelled));
        assert_eq!(fs::read(paths.root.join("raw/one"))?, b"1234");
        Ok(())
    }

    #[test]
    fn excessive_depth_fails_instead_of_silently_omitting_usage() -> Result<()> {
        let root = tempfile::tempdir()?;
        let paths = ProjectPaths::new(root.path());
        let mut path = paths.root.join("raw");
        for _ in 0..=MAX_DEPTH {
            path.push("d");
        }
        fs::create_dir_all(&path)?;
        fs::write(path.join("payload"), b"retained")?;
        let error = scan(&paths, &Fence::never())
            .err()
            .context("deep traversal was silently truncated")?;
        assert_eq!(condition(&error), Some(Condition::ResourceRefused));
        assert_eq!(fs::read(path.join("payload"))?, b"retained");
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn nested_links_are_not_followed_and_ambiguous_root_links_fail() -> Result<()> {
        use std::os::unix::fs::symlink;
        let root = tempfile::tempdir()?;
        let paths = ProjectPaths::new(root.path());
        fs::create_dir_all(paths.root.join("raw"))?;
        fs::write(paths.root.join("external"), b"outside")?;
        symlink(paths.root.join("external"), paths.root.join("raw/link"))?;
        assert_eq!(scan(&paths, &Fence::never())?.total_bytes, 0);
        symlink(paths.root.join("raw"), paths.root.join("refs"))?;
        let error = scan(&paths, &Fence::never())
            .err()
            .context("symlink root admitted incomplete usage")?;
        assert_eq!(condition(&error), Some(Condition::InputChanged));
        Ok(())
    }
}
