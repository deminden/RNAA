//! Bounded, validator-aware HTTP transfers. Resume metadata is a durable prefix
//! checkpoint; bytes beyond it are never trusted after interruption.
use std::cell::Cell;
mod exchange;
use exchange::{ClientSettings, content_range, identity_request, request};
mod refused;
pub(crate) use refused::Refused;
mod route;
pub(crate) use route::Network;
use route::{ENA_NEEDS_HTTP, Route, same_location};
mod checkpoint;
use checkpoint::{
    CHECKPOINT_METADATA_LIMIT, PendingPrefix, TransferState, digest, keep_private_prefix,
    load_prefix, reset, sidecar,
};
pub(crate) use checkpoint::{Checkpoint, receipt, remove_checkpoint};
mod admission;
mod blocks;
mod connections;
mod output;
mod version;
pub(crate) use admission::TransferExecution;
use admission::{ReadmitLength, TransferBudget};
use anyhow::{Context, Result, bail};
use blocks::{Body, Split};
pub(crate) use connections::Connections;
use connections::Share;
use md5::Md5;
pub(crate) use output::PrivateTransferFile;
use output::TransferOutput;
use reqwest::{
    Method, StatusCode, Url,
    blocking::{Client, RequestBuilder, Response},
    header::{
        ACCEPT_ENCODING, CONTENT_ENCODING, CONTENT_RANGE, ETAG, IF_RANGE, LAST_MODIFIED, RANGE,
    },
};
use rnaa_runtime::metrics::{self, Counter};
use rnaa_runtime::sha256::{Digest, Sha256};
use rnaa_runtime::usage;
use rnaa_storage::{
    Fence, RemoteFile, config::DownloadConfig, manifest::ManifestArtifact,
    resources::ResourceReservation, util::write_json_pretty_fenced,
};
use serde::{Deserialize, Serialize};
use std::{
    cell::RefCell,
    fs::{self, File, OpenOptions},
    io::Read,
    path::{Path, PathBuf},
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
    time::{Duration, Instant},
};
pub(crate) use version::validate_saved_version;

const CHECKPOINT_BYTES: u64 = 8 * 1024 * 1024;

#[derive(Debug)]
pub(crate) struct CompletedTransfer {
    checkpoint: Checkpoint,
    pub execution: TransferExecution,
    pub private_file: Option<PrivateTransferFile>,
}

impl CompletedTransfer {
    fn finish(
        checkpoint: Checkpoint,
        output: Option<TransferOutput>,
        budget: &mut TransferBudget<'_>,
    ) -> Result<Self> {
        budget.finish(checkpoint.committed_bytes)?;
        Ok(Self {
            checkpoint,
            execution: budget.execution(),
            private_file: output
                .map(TransferOutput::into_private_file)
                .transpose()?
                .flatten(),
        })
    }

    pub fn artifact(&self, kind: &str, path: &Path) -> ManifestArtifact {
        ManifestArtifact::from_sha256(
            kind,
            path,
            self.checkpoint.prefix_sha256.clone(),
            self.checkpoint.committed_bytes,
        )
    }

    pub fn receipt(&self) -> &Checkpoint {
        &self.checkpoint
    }
}

struct Transfer<'a> {
    fence: &'a Fence<'a>,
    timed_fence: Fence<'a>,
    deadline: Instant,
    pace: Pace,
}

/// A transfer that delivers less than this in this time does not come to an end.
const STALL: (Duration, u64) = (Duration::from_secs(15 * 60), 1_000_000);

/// The bytes of the last minutes. Without a limit, a server that sends a few bytes now and
/// then would hold up a command for as long as `max_transfer_seconds` allows, a day.
struct Pace {
    limit: (Duration, u64),
    since: Cell<Instant>,
    bytes: Cell<u64>,
}

impl Pace {
    fn new(limit: (Duration, u64)) -> Self {
        Self {
            limit,
            since: Cell::new(Instant::now()),
            bytes: Cell::new(0),
        }
    }

    fn restart(&self) {
        self.since.set(Instant::now());
        self.bytes.set(0);
    }

    fn check(&self) -> Result<()> {
        let (time, least) = self.limit;
        if self.since.get().elapsed() < time {
            return Ok(());
        }
        let bytes = self.bytes.get();
        if bytes < least {
            bail!(
                "the download stalled: {bytes} bytes arrived in the last {} minutes",
                time.as_secs() / 60
            );
        }
        self.restart();
        Ok(())
    }
}

impl<'a> Transfer<'a> {
    fn new(fence: &'a Fence<'a>, config: &DownloadConfig) -> Result<Self> {
        let started = Instant::now();
        let timeout = Duration::from_secs(config.max_transfer_seconds);
        let deadline = started
            .checked_add(timeout)
            .context("transfer deadline is too large")?;
        let timed_fence = fence.with_deadline(
            started,
            timeout,
            &"HTTP transfer exceeded max_transfer_seconds",
        );
        Ok(Self {
            fence,
            timed_fence,
            deadline,
            pace: Pace::new(STALL),
        })
    }

    fn check_deadline(&self) -> Result<()> {
        if Instant::now() >= self.deadline {
            bail!("HTTP transfer exceeded max_transfer_seconds");
        }
        Ok(())
    }

    fn poll(&self) -> Result<()> {
        self.timed_fence.poll()?;
        self.pace.check()
    }

    fn check_now(&self) -> Result<()> {
        self.timed_fence.check_now()
    }
}

pub(crate) fn download(
    target: Target<'_>,
    config: &DownloadConfig,
    admission: &rnaa_storage::resources::ExecutionResources,
    fence: &Fence<'_>,
) -> Result<CompletedTransfer> {
    let Target {
        url,
        part,
        expected_bytes,
        ..
    } = target;
    config.validate()?;
    let control = Transfer::new(fence, config)?;
    let mut attempt = 0_u32;
    let mut learned_total = None;
    let mut pending = None;
    let started = Instant::now();
    let mut route = Route::new(&target, config);
    loop {
        control.poll()?;
        if pending.is_none() {
            let mut scan = admission.reserve(
                "transfer_scan",
                admission::request(part, 0)?,
                &control.timed_fence,
            )?;
            if let Some(parent) = part.parent() {
                fs::create_dir_all(parent)?;
            }
            pending = Some(load_prefix(&target, &control, &mut scan)?);
        }
        let (saved, state) = pending.as_mut().expect("prefix is loaded");
        let saved = saved.as_ref();
        let start = saved.map_or(0, |p| p.committed_bytes);
        let total = expected_bytes
            .or(learned_total)
            .or_else(|| saved.and_then(|p| p.total_bytes));
        let existing_copy = state
            .output
            .as_ref()
            .is_some_and(TransferOutput::has_publication_copy);
        let publication_copy = if existing_copy {
            target.publication_directory
        } else if start == 0 {
            target.publication_copy_directory()
        } else {
            None
        };
        let mut budget = TransferBudget::reserve(
            admission,
            part,
            start,
            total,
            publication_copy,
            state.output.as_mut(),
            &control,
        )?;
        if attempt == 0 {
            // It may have waited for disk space.
            control.pace.restart();
        }
        match request(
            &target,
            config,
            &control,
            &mut pending,
            &mut budget,
            &mut route,
        ) {
            Ok(Some(mut completed)) => {
                usage::arrivals::file_is_complete(completed.checkpoint.committed_bytes);
                let network = route.network(started);
                metrics::record_transfer(metrics::TransferRecord {
                    file: url.to_owned(),
                    bytes: network.bytes,
                    seconds: network.seconds,
                    megabytes_per_second: network.megabytes_per_second,
                    connections: network.connections,
                });
                completed.execution.network = Some(network);
                return Ok(completed);
            }
            Ok(None) => continue, // A valid shorter range made progress.
            Err(error) => {
                // The request and its response buffers have unwound. Release
                // all phase claims before readmission or network backoff.
                drop(budget);
                control.poll()?;
                if let Some(ReadmitLength(total)) = error.downcast_ref::<ReadmitLength>() {
                    learned_total = Some(*total);
                    continue;
                }
                if error.is::<rnaa_storage::resources::ResourceAdmissionError>() {
                    return Err(error);
                }
                if rnaa_storage::error::find::<Refused>(&error).is_some_and(Refused::is_final) {
                    return Err(error);
                }
                if attempt >= config.retries {
                    return Err(error).context("HTTP transfer exhausted retries");
                }
                let seconds = config
                    .backoff_seconds
                    .get(attempt as usize)
                    .copied()
                    .unwrap_or(30);
                attempt += 1;
                route.after_failure(&target);
                tracing::warn!(url, attempt, "HTTP transfer retry: {error:#}");
                let until = Instant::now()
                    .checked_add(Duration::from_secs(seconds))
                    .map_or(control.deadline, |retry| retry.min(control.deadline));
                while Instant::now() < until {
                    control.poll()?;
                    std::thread::sleep(
                        Duration::from_millis(100)
                            .min(until.saturating_duration_since(Instant::now())),
                    );
                }
            }
        }
    }
}

/// What one transfer fetches and where its partial file lives.
pub(crate) struct Target<'a> {
    url: &'a str,
    part: &'a Path,
    md5: Option<&'a str>,
    expected_bytes: Option<u64>,
    private_output: bool,
    publication_directory: Option<&'a Path>,
    split: Split,
    connections: Option<&'a Arc<Connections>>,
    #[cfg(target_os = "macos")]
    archive: bool,
}

impl<'a> Target<'a> {
    pub(crate) fn new(
        url: &'a str,
        part: &'a Path,
        md5: Option<&'a str>,
        expected_bytes: Option<u64>,
    ) -> Self {
        Self {
            url,
            part,
            md5,
            expected_bytes,
            private_output: false,
            publication_directory: None,
            split: Split::DEFAULT,
            connections: None,
            #[cfg(target_os = "macos")]
            archive: false,
        }
    }

    /// Share the connection budget of a command that fetches several files.
    pub(crate) fn with_connections(mut self, connections: &'a Arc<Connections>) -> Self {
        self.connections = Some(connections);
        self
    }

    pub(crate) fn with_private_output(mut self) -> Self {
        self.private_output = true;
        self
    }

    pub(crate) fn with_publication_directory(self, directory: &'a Path, archive: bool) -> Self {
        #[cfg(not(target_os = "macos"))]
        let _ = archive;
        Self {
            publication_directory: Some(directory),
            #[cfg(target_os = "macos")]
            archive,
            ..self.with_private_output()
        }
    }

    fn track_hfs_writes(&self) -> bool {
        #[cfg(target_os = "macos")]
        {
            use rnaa_storage::filesystem::type_name;
            self.archive
                && self
                    .part
                    .parent()
                    .is_some_and(|path| type_name(path).as_deref() == Some("hfs"))
                && self
                    .publication_directory
                    .is_some_and(|path| type_name(path).as_deref() == Some("hfs"))
        }
        #[cfg(not(target_os = "macos"))]
        false
    }

    fn publication_copy_directory(&self) -> Option<&'a Path> {
        #[cfg(target_os = "macos")]
        {
            use rnaa_storage::filesystem::type_name;
            let source = type_name(self.part.parent()?)?;
            self.publication_directory.filter(|directory| {
                source != "apfs" && type_name(directory).as_deref() == Some("apfs")
            })
        }
        #[cfg(target_os = "linux")]
        {
            self.publication_directory.filter(|directory| {
                rnaa_storage::filesystem::type_name(directory).as_deref() == Some("ext4")
            })
        }
        #[cfg(not(any(target_os = "linux", target_os = "macos")))]
        None
    }
}

thread_local! {
    static TRANSFER_CLIENT: RefCell<Option<(ClientSettings, Client)>> = const { RefCell::new(None) };
}

#[cfg(test)]
pub(crate) mod tests;
