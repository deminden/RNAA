//! Cooperative active-size admission. This is an observed-size gate, not a quota.
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ProjectConfig, ProjectPaths,
    resources::{ExecutionResources, ResourceRequest},
    util::parse_size_bytes,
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

const ROOTS: [&str; 13] = [
    "raw",
    "quant",
    "de",
    "corr",
    "refs",
    "metadata",
    ".rnaa_support",
    ".rnaa_generations",
    ".rnaa_transfers",
    ".rnaa_codec_scratch/live",
    ".rnaa_codec_scratch/records",
    ".rnaa_codec_scratch/namespace.json",
    ".rnaa_codec_scratch/lock",
];
const MAX_DEPTH: usize = 64;
const POLL: Duration = Duration::from_millis(200);

pub(super) fn limit(config: &ProjectConfig) -> Result<Option<u64>> {
    let raw = config.storage.max_active_size.trim();
    if raw.is_empty() {
        Ok(None)
    } else {
        Ok(Some(parse_size_bytes(raw)?))
    }
}

#[derive(Serialize)]
struct Usage {
    total_bytes: u64,
    categories: BTreeMap<&'static str, u64>,
}

fn scan(paths: &ProjectPaths, check: &impl Fn() -> Result<()>) -> Result<Usage> {
    if paths
        .root
        .join(rnaa_core::codec_scratch::NAMESPACE)
        .symlink_metadata()
        .is_ok_and(|m| m.file_type().is_symlink())
    {
        bail!("cannot inspect active codec scratch through a substituted namespace");
    }
    let mut usage = Usage {
        total_bytes: 0,
        categories: BTreeMap::new(),
    };
    for name in ROOTS {
        check()?;
        let root = paths.root.join(name);
        match fs::symlink_metadata(&root) {
            Err(error) if error.kind() == ErrorKind::NotFound => continue,
            Err(error) => {
                return Err(error).with_context(|| {
                    format!("cannot inspect active storage root {}", root.display())
                });
            }
            Ok(metadata) if metadata.is_symlink() => bail!(
                "cannot establish active storage usage through symlink root {}; inspect `rnaa storage usage --details` or clear the active-size limit",
                root.display()
            ),
            Ok(_) => {}
        }
        let mut bytes = 0_u64;
        for entry in WalkDir::new(&root)
            .follow_links(false)
            .follow_root_links(false)
            .max_open(8)
            .max_depth(MAX_DEPTH + 1)
        {
            check()?;
            let entry = match entry {
                Ok(entry) => entry,
                // Owned cleanup can remove an entry while the observation runs.
                Err(error) if error.io_error().is_some_and(|e| e.kind() == ErrorKind::NotFound) => continue,
                Err(error) => return Err(error).context("active storage inspection is incomplete; inspect `rnaa storage usage --details`"),
            };
            if entry.depth() > MAX_DEPTH && entry.file_type().is_dir() {
                bail!(
                    "active storage inspection exceeds {MAX_DEPTH} directory levels at {}; inspect `rnaa storage usage --details`",
                    entry.path().display()
                );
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
    check()?;
    Ok(usage)
}

fn check_wait(
    db: &Database,
    started: Instant,
    timeout: Duration,
    limit: u64,
    last: Option<u64>,
) -> Result<()> {
    db.check_job()?;
    if started.elapsed() >= timeout {
        let observed = last.map_or_else(
            || "usage has not been fully inspected".into(),
            |bytes| format!("last fully observed usage {bytes} bytes"),
        );
        bail!(
            "active storage wait exceeded {} seconds: limit {limit} bytes, {observed}; retained generations, transfer caches and in-flight files count toward this gate; inspect `rnaa storage usage --details`, safely clean unused data or raise the limit, then retry",
            timeout.as_secs()
        );
    }
    Ok(())
}

pub(super) fn wait(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    admission: &ExecutionResources,
    run: &str,
) -> Result<()> {
    let Some(limit) = limit(config)? else {
        return Ok(());
    };
    let started = Instant::now();
    let timeout = admission.timeout();
    let mut last = None;
    let mut reported = false;
    loop {
        let previous = last;
        let check = || check_wait(db, started, timeout, limit, previous);
        check()?;
        let usage = {
            // Depth and open directory handles are capped. The allowance covers
            // bounded traversal/path state and the nine fixed category totals.
            // Qualification on very large retained histories remains separate.
            let _guard = admission.reserve(
                "storage-inspect",
                ResourceRequest {
                    cpu_threads: 1,
                    memory_bytes: 16 * 1024 * 1024,
                    ..Default::default()
                },
                &check,
            )?;
            scan(paths, &check)?
        };
        last = Some(usage.total_bytes);
        check_wait(db, started, timeout, limit, last)?;
        if usage.total_bytes < limit {
            if reported {
                db.append_event("download", Some(run), "active storage capacity available", serde_json::json!({"limit_bytes":limit,"usage":usage,"waited_ms":started.elapsed().as_millis()}))?;
            }
            return Ok(());
        }
        if !reported {
            db.append_event("download", Some(run), "waiting for active storage capacity", serde_json::json!({"limit_bytes":limit,"wait_seconds":timeout.as_secs(),"usage":usage}))?;
            reported = true;
        }
        drop(usage);
        // No scan reservation, transaction or traversal buffers survive the wait.
        thread::sleep(POLL.min(timeout.saturating_sub(started.elapsed())));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn codec_live_and_metadata_count_toward_active_size_but_codec_trash_does_not() -> Result<()> {
        let root = tempfile::tempdir()?;
        let paths = ProjectPaths::new(root.path());
        let namespace = root.path().join(rnaa_core::codec_scratch::NAMESPACE);
        for name in ["live/unknown", "trash/unknown", "records"] {
            fs::create_dir_all(namespace.join(name))?;
        }
        fs::write(namespace.join("live/unknown/values.h5"), b"12345")?;
        fs::write(namespace.join("trash/unknown/values.h5"), [0_u8; 100])?;
        fs::write(namespace.join("records/unknown"), b"1234")?;
        fs::write(namespace.join("namespace.json"), b"123")?;
        fs::write(namespace.join("lock"), b"")?;
        // These are deliberately unindexed observations, not valid cleanup
        // authority. They count even though no collector may adopt them.
        let usage = scan(&paths, &|| Ok(()))?;
        assert_eq!(usage.total_bytes, 12);
        assert_eq!(usage.categories[".rnaa_codec_scratch/live"], 5);
        assert_eq!(
            fs::metadata(namespace.join("trash/unknown/values.h5"))?.len(),
            100
        );
        Ok(())
    }
    #[test]
    fn scan_counts_only_active_roots_and_cancellation_interrupts_traversal() -> Result<()> {
        let root = tempfile::tempdir()?;
        let paths = ProjectPaths::new(root.path());
        fs::create_dir_all(paths.root.join("raw"))?;
        fs::create_dir_all(paths.root.join(".rnaa_transfers"))?;
        fs::write(paths.root.join("raw/one"), b"1234")?;
        fs::hard_link(paths.root.join("raw/one"), paths.root.join("raw/two"))?;
        fs::write(paths.root.join(".rnaa_transfers/partial"), b"123")?;
        fs::write(paths.root.join("outside"), b"not active")?;
        let usage = scan(&paths, &|| Ok(()))?;
        assert_eq!(usage.total_bytes, 11);
        assert_eq!(usage.categories["raw"], 8); // Logical hardlink paths count twice.
        assert_eq!(usage.categories[".rnaa_transfers"], 3);
        for index in 0..100 {
            fs::write(paths.root.join(format!("raw/{index}")), b"data")?;
        }
        let calls = std::cell::Cell::new(0);
        let error = scan(&paths, &|| {
            calls.set(calls.get() + 1);
            if calls.get() > 20 {
                bail!("cancelled during traversal");
            }
            Ok(())
        })
        .err()
        .context("scan ignored cancellation")?;
        assert!(error.to_string().contains("cancelled during traversal"));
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
        let error = scan(&paths, &|| Ok(()))
            .err()
            .context("deep traversal was silently truncated")?;
        assert!(error.to_string().contains("directory levels"));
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
        assert_eq!(scan(&paths, &|| Ok(()))?.total_bytes, 0);
        symlink(paths.root.join("raw"), paths.root.join("refs"))?;
        let error = scan(&paths, &|| Ok(()))
            .err()
            .context("symlink root admitted incomplete usage")?;
        assert!(error.to_string().contains("symlink root"));
        Ok(())
    }
}
