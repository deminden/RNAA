//! Bounded, validator-aware HTTP transfers. Resume metadata is a durable prefix
//! checkpoint; bytes beyond it are never trusted after interruption.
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
use rnaa_storage::{
    Fence, RemoteFile, config::DownloadConfig, manifest::ManifestArtifact,
    resources::ResourceReservation, util::write_json_pretty_fenced,
};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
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
const CHECKPOINT_METADATA_LIMIT: u64 = 1024 * 1024;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Checkpoint {
    schema_version: u32,
    url: String,
    #[serde(deserialize_with = "Deserialize::deserialize")]
    expected_md5: Option<String>,
    #[serde(deserialize_with = "Deserialize::deserialize")]
    expected_bytes: Option<u64>,
    effective_url: String,
    #[serde(deserialize_with = "Deserialize::deserialize")]
    etag: Option<String>,
    #[serde(deserialize_with = "Deserialize::deserialize")]
    last_modified: Option<String>,
    #[serde(deserialize_with = "Deserialize::deserialize")]
    total_bytes: Option<u64>,
    committed_bytes: u64,
    prefix_sha256: String,
}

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

struct TransferDigests {
    sha256: Sha256,
    md5: Option<Md5>,
    digest_class: Option<Counter>,
}

impl TransferDigests {
    fn new(path: &Path, expected_md5: Option<&str>) -> Self {
        Self {
            sha256: Sha256::new(),
            md5: expected_md5.map(|_| Md5::new()),
            digest_class: metrics::digest_byte_counter(path),
        }
    }

    fn update(&mut self, bytes: &[u8]) {
        self.sha256.update(bytes);
        metrics::add(Counter::Sha256Bytes, bytes.len() as u64);
        if let Some(md5) = &mut self.md5 {
            md5.update(bytes);
            metrics::add(Counter::Md5Bytes, bytes.len() as u64);
        }
        // A single traversal supplies both digest algorithms.
        if let Some(counter) = self.digest_class {
            metrics::add(counter, bytes.len() as u64);
        }
    }

    fn matches_md5(&self, expected: Option<&str>) -> bool {
        expected.is_none_or(|expected| {
            self.md5.as_ref().is_some_and(|md5| {
                hex::encode(md5.clone().finalize()).eq_ignore_ascii_case(expected)
            })
        })
    }
}

fn sidecar(part: &Path) -> PathBuf {
    part.with_added_extension("rnaa-resume.json")
}

fn digest(hash: &Sha256) -> String {
    hex::encode(hash.clone().finalize())
}

#[cfg(test)]
fn hash_prefix(path: &Path, bytes: u64) -> Result<Sha256> {
    let fence = &Fence::never();
    let control = Transfer::new(fence, &DownloadConfig::default())?;
    Ok(
        hash_prefix_checked(&mut File::open(path)?, path, bytes, None, &control)?
            .context("resume prefix is unreadable or truncated")?
            .sha256,
    )
}

fn hash_prefix_checked(
    file: &mut impl Read,
    path: &Path,
    bytes: u64,
    md5: Option<&str>,
    control: &Transfer<'_>,
) -> Result<Option<TransferDigests>> {
    let mut input = file.take(bytes);
    let mut hasher = TransferDigests::new(path, md5);
    let mut buffer = [0_u8; 65536];
    let mut total = 0_u64;
    loop {
        control.poll()?;
        let Ok(count) = input.read(&mut buffer) else {
            return Ok(None);
        };
        if count == 0 {
            break;
        }
        hasher.update(&buffer[..count]);
        total += count as u64;
    }
    Ok((total == bytes).then_some(hasher))
}

struct TransferState {
    hash: TransferDigests,
    output: Option<TransferOutput>,
}

type PendingPrefix = Option<(Option<Checkpoint>, TransferState)>;

impl TransferState {
    fn empty(part: &Path, md5: Option<&str>) -> Self {
        Self {
            hash: TransferDigests::new(part, md5),
            output: None,
        }
    }
}

fn keep_private_prefix(
    pending: &mut PendingPrefix,
    saved: Checkpoint,
    hash: TransferDigests,
    output: TransferOutput,
) {
    if output.is_private()
        && saved.committed_bytes > 0
        && (saved.expected_md5.is_some() || saved.validator().is_some())
    {
        *pending = Some((
            Some(saved),
            TransferState {
                hash,
                output: Some(output),
            },
        ));
    }
}

fn load_prefix(
    target: &Target<'_>,
    control: &Transfer<'_>,
    scan: &mut ResourceReservation,
) -> Result<(Option<Checkpoint>, TransferState)> {
    let Target {
        url,
        part,
        md5,
        expected_bytes: bytes,
        private_output,
        ..
    } = *target;
    let saved = checkpoint_bytes(part)
        .ok()
        .and_then(|raw| serde_json::from_slice::<Checkpoint>(&raw).ok());
    if let Some(saved) = saved
        && saved.schema_version == 1
        && saved.url == url
        && saved.expected_md5.as_deref() == md5
        && saved.expected_bytes == bytes
        && (md5.is_some() || saved.validator().is_some())
        && bytes.is_none_or(|total| saved.committed_bytes <= total)
        && saved
            .total_bytes
            .is_none_or(|total| saved.committed_bytes <= total)
    {
        let committed = saved.committed_bytes;
        let private = if private_output && committed > 0 {
            TransferOutput::private_prefix(part, committed)?
        } else {
            None
        };
        let mirror = if committed > 0
            && private.is_none()
            && let Some(directory) = target.publication_copy_directory()
            && admission::admit_prefix_copy(scan, part, directory, committed)?
        {
            control.check_now()?;
            Some(directory)
        } else {
            None
        };
        if let Some(mut output) = private.or_else(|| TransferOutput::resume(part, mirror))
            && let Some(hash) = hash_prefix_checked(&mut output, part, committed, md5, control)?
            && digest(&hash.sha256) == saved.prefix_sha256
        {
            truncate_uncommitted_tail(&output.file, committed, control)?;
            return Ok((
                Some(saved),
                TransferState {
                    hash,
                    output: Some(output),
                },
            ));
        }
    }
    if part.exists() {
        let file = OpenOptions::new().write(true).open(part)?;
        control.check_now()?;
        file.set_len(0)?;
        file.sync_all()?;
    }
    Ok((None, TransferState::empty(part, md5)))
}

fn truncate_uncommitted_tail(file: &File, committed: u64, control: &Transfer<'_>) -> Result<()> {
    let actual = file.metadata()?.len();
    if actual < committed {
        bail!("resume prefix changed during validation");
    }
    if actual > committed {
        control.check_now()?;
        file.set_len(committed)?;
    }
    Ok(())
}

impl Checkpoint {
    #[cfg(test)]
    pub(crate) fn completed_fixture(source: &RemoteFile, artifact: &ManifestArtifact) -> Self {
        Self {
            schema_version: 1,
            url: source.url.clone(),
            expected_md5: source.md5.clone(),
            expected_bytes: source.bytes,
            effective_url: source.url.clone(),
            etag: None,
            last_modified: None,
            total_bytes: Some(artifact.bytes),
            committed_bytes: artifact.bytes,
            prefix_sha256: artifact.checksum.clone(),
        }
    }

    pub(crate) fn matches_completed(
        &self,
        source: &RemoteFile,
        artifact: &ManifestArtifact,
    ) -> bool {
        let md5_matches = match (self.expected_md5.as_deref(), source.md5.as_deref()) {
            (Some(recorded), Some(current)) => recorded.eq_ignore_ascii_case(current),
            (None, None) => true,
            _ => false,
        };
        self.schema_version == 1
            && self.url == source.url
            && md5_matches
            && self.expected_bytes == source.bytes
            && source.bytes.is_none_or(|bytes| bytes == artifact.bytes)
            && artifact.checksum_type == "sha256"
            && artifact.checksum.len() == 64
            && artifact
                .checksum
                .bytes()
                .all(|byte| byte.is_ascii_hexdigit())
            && self.prefix_sha256 == artifact.checksum
            && self.committed_bytes == artifact.bytes
            && self.total_bytes.is_none_or(|total| total == artifact.bytes)
    }

    fn strong_etag(&self) -> Option<&str> {
        self.etag.as_deref().filter(|tag| version::strong_etag(tag))
    }

    fn validator(&self) -> Option<&str> {
        self.strong_etag().or_else(|| {
            self.expected_md5
                .as_ref()
                .and(self.last_modified.as_deref())
        })
    }
}

#[derive(Debug, PartialEq, Eq)]
struct ContentRange {
    start: u64,
    end: u64,
    total: u64,
}

fn content_range(raw: &str) -> Result<ContentRange> {
    let (span, total) = raw
        .strip_prefix("bytes ")
        .context("invalid Content-Range unit")?
        .split_once('/')
        .context("invalid Content-Range")?;
    let (start, end) = span.split_once('-').context("invalid Content-Range span")?;
    let (start, end, total): (u64, u64, u64) = (start.parse()?, end.parse()?, total.parse()?);
    if start > end || end >= total {
        bail!("invalid Content-Range bounds");
    }
    Ok(ContentRange { start, end, total })
}

fn checkpoint_bytes(part: &Path) -> Result<Vec<u8>> {
    let mut bytes = Vec::new();
    File::open(sidecar(part))?
        .take(CHECKPOINT_METADATA_LIMIT + 1)
        .read_to_end(&mut bytes)?;
    if bytes.len() as u64 > CHECKPOINT_METADATA_LIMIT {
        bail!("HTTP checkpoint metadata exceeds its bounded allowance");
    }
    Ok(bytes)
}

pub(crate) fn remove_checkpoint(part: &Path, fence: &Fence<'_>) -> Result<()> {
    fence.check_now()?;
    match fs::remove_file(sidecar(part)) {
        Ok(()) => Ok(()),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(error) => Err(error.into()),
    }
}

pub(crate) fn receipt(part: &Path) -> Result<Checkpoint> {
    Ok(serde_json::from_slice(&checkpoint_bytes(part)?)?)
}

struct Transfer<'a> {
    fence: &'a Fence<'a>,
    timed_fence: Fence<'a>,
    deadline: Instant,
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
        })
    }

    fn check_deadline(&self) -> Result<()> {
        if Instant::now() >= self.deadline {
            bail!("HTTP transfer exceeded max_transfer_seconds");
        }
        Ok(())
    }

    fn poll(&self) -> Result<()> {
        self.timed_fence.poll()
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
        match request(
            &target,
            config,
            &control,
            &mut pending,
            &mut budget,
            &mut route,
        ) {
            Ok(Some(mut completed)) => {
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

/// A server answered, but not with the file.
#[derive(Debug)]
pub(crate) struct Refused {
    pub url: String,
    pub status: u16,
}

impl Refused {
    fn error(url: &str, status: StatusCode) -> anyhow::Error {
        let refused = Self {
            url: url.into(),
            status: status.as_u16(),
        };
        if refused.is_final() {
            let error = anyhow::Error::new(refused);
            rnaa_storage::error::tag(error, rnaa_storage::error::Condition::InvalidInput)
        } else {
            refused.into()
        }
    }

    /// Whether asking again is pointless. ENA answers 403 to too many connections,
    /// but NCBI and its copy on AWS do so for files that are not public.
    fn is_final(&self) -> bool {
        match self.status {
            404 | 410 => true,
            403 => Url::parse(&self.url).is_ok_and(|url| {
                url.host_str().is_some_and(|host| {
                    host.ends_with(".ncbi.nlm.nih.gov") || host.ends_with(".amazonaws.com")
                })
            }),
            _ => false,
        }
    }
}

impl std::fmt::Display for Refused {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let status = StatusCode::from_u16(self.status)
            .map_or_else(|_| self.status.to_string(), |status| status.to_string());
        write!(
            f,
            "HTTP download failed for {} with status {status}",
            self.url
        )
    }
}
impl std::error::Error for Refused {}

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

/// What one transfer took from the network, over all of its attempts.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Network {
    /// Received bytes, without a prefix from an earlier command.
    bytes: u64,
    seconds: f64,
    megabytes_per_second: f64,
    /// The highest number of connections that were open together.
    connections: usize,
}

/// The address and connection count that the next attempt uses.
struct Route {
    parts: usize,
    plain_http: bool,
    /// A failed attempt lowers the number of connections for the rest.
    failed: bool,
    share: Share,
    bytes: u64,
    connections: usize,
}

/// ENA serves the same files over both protocols, and some networks reset or
/// drop its HTTPS connections. Remember that for the following files.
static ENA_NEEDS_HTTP: AtomicBool = AtomicBool::new(false);

impl Route {
    fn new(target: &Target<'_>, config: &DownloadConfig) -> Self {
        let own;
        let connections = match target.connections {
            Some(shared) => shared,
            None => {
                own = Connections::new(config);
                &own
            }
        };
        Self {
            parts: config.parts,
            plain_http: Self::may_use_http(target) && ENA_NEEDS_HTTP.load(Ordering::Relaxed),
            failed: false,
            share: connections.join(
                target
                    .expected_bytes
                    .is_none_or(|bytes| bytes >= target.split.minimum),
            ),
            bytes: 0,
            connections: 1,
        }
    }

    fn limit(&self) -> usize {
        let share = self.share.limit();
        if self.failed {
            share.min(self.parts)
        } else {
            share
        }
    }

    fn network(&self, started: Instant) -> Network {
        let seconds = started.elapsed().as_secs_f64();
        let round = |value: f64| (value * 1000.0).round() / 1000.0;
        Network {
            bytes: self.bytes,
            seconds: round(seconds),
            megabytes_per_second: round(self.bytes as f64 / 1e6 / seconds.max(1e-6)),
            connections: self.connections,
        }
    }

    /// Plain HTTP is acceptable only for bytes checked against an MD5 that was
    /// obtained separately.
    fn may_use_http(target: &Target<'_>) -> bool {
        target.md5.is_some() && target.url.starts_with("https://ftp.sra.ebi.ac.uk/")
    }

    fn url(&self, target: &Target<'_>) -> String {
        match target.url.strip_prefix("https://") {
            Some(rest) if self.plain_http => format!("http://{rest}"),
            _ => target.url.to_owned(),
        }
    }

    fn after_failure(&mut self, target: &Target<'_>) {
        // A server that limits connections gets fewer of them.
        self.parts = (self.parts / 2).max(1);
        self.failed = true;
        if Self::may_use_http(target) {
            self.plain_http = !self.plain_http;
            if self.plain_http {
                tracing::warn!(
                    url = target.url,
                    "HTTPS failed; trying HTTP. The MD5 from ENA is still checked"
                );
            }
        }
    }
}

/// Whether two addresses name the same file, apart from HTTP or HTTPS.
fn same_location(left: &str, right: &str) -> bool {
    let location = |url: &str| url.split_once("://").map(|(_, rest)| rest.to_owned());
    left == right || location(left).is_some_and(|left| Some(left) == location(right))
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

fn response(
    url: &str,
    config: &DownloadConfig,
    control: &Transfer<'_>,
    offset: u64,
    previous: Option<&Checkpoint>,
) -> Result<Response> {
    let remaining = control.deadline.saturating_duration_since(Instant::now());
    if remaining.is_zero() {
        bail!("HTTP transfer deadline reached");
    }
    let mut request = identity_request(Method::GET, url, config, remaining)?;
    if offset > 0 {
        request = request.header(RANGE, format!("bytes={offset}-"));
        if let Some(validator) = previous.and_then(Checkpoint::validator) {
            request = request.header(IF_RANGE, validator);
        }
    }
    control.poll()?;
    let response = request.send();
    control.poll()?;
    response.with_context(|| format!("failed to request {url}"))
}

#[derive(PartialEq, Eq)]
struct ClientSettings {
    origin: String,
    connect: Duration,
    read: Duration,
}

thread_local! {
    static TRANSFER_CLIENT: RefCell<Option<(ClientSettings, Client)>> = const { RefCell::new(None) };
}

fn identity_request(
    method: Method,
    url: &str,
    config: &DownloadConfig,
    remaining: Duration,
) -> Result<RequestBuilder> {
    let url = Url::parse(url).with_context(|| format!("invalid HTTP source URL {url}"))?;
    let settings = ClientSettings {
        origin: url.origin().ascii_serialization(),
        connect: Duration::from_secs(config.connect_timeout_seconds).min(remaining),
        read: Duration::from_secs(config.read_timeout_seconds).min(remaining),
    };
    TRANSFER_CLIENT.with_borrow_mut(|cached| {
        // A shorter remaining deadline needs its own blocking read timeout.
        if cached
            .as_ref()
            .is_none_or(|(current, _)| *current != settings)
        {
            let client = crate::http::client()?
                .connect_timeout(settings.connect)
                .timeout(settings.read)
                .pool_max_idle_per_host(1)
                .pool_idle_timeout(Duration::from_secs(10))
                .no_gzip()
                .no_brotli()
                .no_deflate()
                .no_zstd()
                .build()?;
            *cached = Some((settings, client));
        }
        let (_, client) = cached.as_ref().expect("HTTP client is initialized");
        Ok(client
            .request(method, url)
            .header(ACCEPT_ENCODING, "identity"))
    })
}

fn prove_completed_range(
    response: &Response,
    etag: Option<&str>,
    target: &Target<'_>,
    saved: Checkpoint,
    mut state: TransferState,
    budget: &mut TransferBudget<'_>,
    control: &Transfer<'_>,
) -> Result<CompletedTransfer> {
    let offset = saved.committed_bytes;
    let total: Option<u64> = response
        .headers()
        .get(CONTENT_RANGE)
        .and_then(|value| value.to_str().ok())
        .and_then(|value| value.strip_prefix("bytes */"))
        .and_then(|value| value.parse().ok());
    let unchanged = same_location(response.url().as_str(), &saved.effective_url)
        && saved.strong_etag().is_some_and(|tag| Some(tag) == etag);
    if total != Some(offset)
        || target
            .expected_bytes
            .is_some_and(|expected| expected != offset)
        || saved.total_bytes != total
        || (!unchanged && target.md5.is_none())
    {
        reset(target.part, control)?;
        bail!("HTTP 416 did not prove that the partial file is complete");
    }
    if !state.hash.matches_md5(target.md5) {
        reset(target.part, control)?;
        bail!("completed range has the wrong MD5");
    }
    if let Some(output) = &mut state.output {
        output.checkpoint(target.part, offset, control.fence)?;
    }
    CompletedTransfer::finish(saved, state.output, budget)
}

fn response_body_bounds(
    response: &Response,
    (etag, modified): (Option<&str>, Option<&str>),
    previous: Option<&Checkpoint>,
    part: &Path,
    control: &Transfer<'_>,
) -> Result<(u64, Option<u64>, Option<u64>)> {
    if response.status() != StatusCode::PARTIAL_CONTENT {
        let length = response.content_length();
        return Ok((0, length, length));
    }
    let raw = response
        .headers()
        .get(CONTENT_RANGE)
        .context("206 response lacks Content-Range")?
        .to_str()?;
    let range = content_range(raw)?;
    let offset = previous.map_or(0, |saved| saved.committed_bytes);
    if range.start != offset {
        bail!("HTTP range starts at {}, expected {offset}", range.start);
    }
    if let Some(saved) = previous
        && (saved.total_bytes.is_some_and(|total| total != range.total)
            || saved.etag.is_some() && saved.etag.as_deref() != etag
            || saved.etag.is_none()
                && saved.last_modified.is_some()
                && saved.last_modified.as_deref() != modified
            || !same_location(&saved.effective_url, response.url().as_str()))
    {
        reset(part, control)?;
        bail!("HTTP entity changed during resume");
    }
    let length = range.end - range.start + 1;
    if response
        .content_length()
        .is_some_and(|value| value != length)
    {
        bail!("Content-Length disagrees with Content-Range");
    }
    Ok((range.start, Some(range.total), Some(length)))
}

fn request(
    target: &Target<'_>,
    config: &DownloadConfig,
    control: &Transfer<'_>,
    pending: &mut PendingPrefix,
    budget: &mut TransferBudget<'_>,
    route: &mut Route,
) -> Result<Option<CompletedTransfer>> {
    let Target {
        url,
        part,
        md5,
        expected_bytes,
        ..
    } = *target;
    let (previous, mut state) = pending
        .take()
        .context("HTTP request has no prepared prefix")?;
    let offset = previous.as_ref().map_or(0, |saved| saved.committed_bytes);
    let response = response(
        &route.url(target),
        config,
        control,
        offset,
        previous.as_ref(),
    )?;
    if response
        .headers()
        .get(CONTENT_ENCODING)
        .is_some_and(|value| value != "identity")
    {
        bail!("HTTP download requires an unencoded representation for byte verification");
    }
    let etag = response
        .headers()
        .get(ETAG)
        .map(|value| value.to_str().map(str::to_owned))
        .transpose()?;
    let modified = response
        .headers()
        .get(LAST_MODIFIED)
        .map(|value| value.to_str().map(str::to_owned))
        .transpose()?;
    if response.status() == StatusCode::RANGE_NOT_SATISFIABLE && offset > 0 {
        return prove_completed_range(
            &response,
            etag.as_deref(),
            target,
            previous.context("HTTP 416 has no saved checkpoint")?,
            state,
            budget,
            control,
        )
        .map(Some);
    }
    if !matches!(
        response.status(),
        StatusCode::OK | StatusCode::PARTIAL_CONTENT
    ) {
        return Err(Refused::error(url, response.status()));
    }
    let (start, total, expected_body) = response_body_bounds(
        &response,
        (etag.as_deref(), modified.as_deref()),
        previous.as_ref(),
        part,
        control,
    )?;
    if expected_bytes.is_some() && total.is_some() && expected_bytes != total {
        bail!("remote size disagrees with the expected file size");
    }
    if start == 0 {
        state = TransferState::empty(part, md5);
        // A full response replaces the private prefix. Reclaim its actual
        // storage before reserving the replacement's complete future writes.
        if offset > 0 {
            reset(part, control)?;
        }
    }
    budget.begin(start, total.or(expected_bytes))?;
    let saved = Checkpoint {
        schema_version: 1,
        url: url.into(),
        expected_md5: md5.map(str::to_owned),
        expected_bytes,
        effective_url: response.url().to_string(),
        etag,
        last_modified: modified,
        total_bytes: total.or(expected_bytes),
        committed_bytes: start,
        prefix_sha256: digest(&state.hash.sha256),
    };
    let remaining = saved.total_bytes.map_or(0, |total| total - start);
    // Blocks from several responses must belong to one version of the file.
    let parts = if remaining >= target.split.minimum && saved.validator().or(md5).is_some() {
        budget.admit_parts(target.split, route.parts.min(route.limit()))?
    } else {
        1
    };
    let mut body = if parts > 1 {
        Body::parallel(response, &saved, target.split, parts, config, control)?
    } else {
        Body::single(response)
    };
    let written = write_body(
        target,
        (&mut body, expected_body),
        (saved, state),
        budget,
        control,
        pending,
        route,
    );
    route.connections = route.connections.max(body.connections);
    if route.plain_http && matches!(written, Ok(Some(_))) {
        ENA_NEEDS_HTTP.store(true, Ordering::Relaxed);
    }
    written
}

fn write_body(
    target: &Target<'_>,
    body: (&mut Body, Option<u64>),
    (mut saved, state): (Checkpoint, TransferState),
    budget: &mut TransferBudget<'_>,
    control: &Transfer<'_>,
    pending: &mut PendingPrefix,
    route: &mut Route,
) -> Result<Option<CompletedTransfer>> {
    let (response, expected_body) = body;
    let part = target.part;
    let start = saved.committed_bytes;
    if start == 0 {
        control.check_now()?;
    }
    let TransferState { mut hash, output } = state;
    let mut output = match output {
        Some(output) => output,
        None => TransferOutput::open(
            part,
            target.private_output,
            budget.publication_copy(),
            start == 0 && target.track_hfs_writes(),
            control.fence,
        )?,
    };
    let mut durable_offset = None;
    let mut checkpoint =
        |output: &mut TransferOutput, saved: &mut Checkpoint, hash: &Sha256, bytes| -> Result<()> {
            control.fence.poll()?;
            if durable_offset == Some(bytes) {
                return Ok(());
            }
            output.checkpoint(part, bytes, control.fence)?;
            saved.committed_bytes = bytes;
            saved.prefix_sha256 = digest(hash);
            write_json_pretty_fenced(
                &sidecar(part),
                saved,
                Some(CHECKPOINT_METADATA_LIMIT),
                control.fence,
            )?;
            durable_offset = Some(bytes);
            Ok(())
        };
    checkpoint(&mut output, &mut saved, &hash.sha256, start)?;
    let mut buffer = [0_u8; 65536];
    let mut written = start;
    let mut last_checkpoint = Instant::now();
    loop {
        control.poll()?;
        response.tune(route.limit(), budget)?;
        let count = match response.read(&mut buffer, control) {
            Ok(count) => count,
            Err(error) => {
                checkpoint(&mut output, &mut saved, &hash.sha256, written)?;
                keep_private_prefix(pending, saved, hash, output);
                return Err(error).context("HTTP body was interrupted or stalled");
            }
        };
        control.poll()?;
        if count == 0 {
            break;
        }
        let next_written = written
            .checked_add(count as u64)
            .context("HTTP byte count overflow")?;
        if expected_body.is_some_and(|total| next_written - start > total)
            || saved.total_bytes.is_some_and(|total| next_written > total)
        {
            reset(part, control)?;
            bail!("HTTP body exceeds its declared bounds");
        }
        if let Err(error) = budget.before_write(written, next_written) {
            checkpoint(&mut output, &mut saved, &hash.sha256, written)?;
            return Err(error);
        }
        output.write_all(&buffer[..count])?;
        hash.update(&buffer[..count]);
        written = next_written;
        route.bytes += count as u64;
        rnaa_runtime::usage::received(count as u64);
        if written - saved.committed_bytes >= CHECKPOINT_BYTES
            || last_checkpoint.elapsed() >= Duration::from_secs(1)
        {
            checkpoint(&mut output, &mut saved, &hash.sha256, written)?;
            budget.progress(written)?;
            last_checkpoint = Instant::now();
        }
    }
    checkpoint(&mut output, &mut saved, &hash.sha256, written)?;
    if expected_body.is_some_and(|total| written - start != total) {
        keep_private_prefix(pending, saved, hash, output);
        bail!("HTTP body was truncated");
    }
    if saved.total_bytes.is_some_and(|total| written < total) {
        keep_private_prefix(pending, saved, hash, output);
        return Ok(None);
    }
    if !hash.matches_md5(saved.expected_md5.as_deref()) {
        reset(part, control)?;
        bail!("downloaded MD5 differs from the expected digest");
    }
    CompletedTransfer::finish(saved, Some(output), budget).map(Some)
}

fn reset(part: &Path, control: &Transfer<'_>) -> Result<()> {
    control.check_deadline()?;
    if part.exists() {
        control.check_now()?;
        File::create(part)?.sync_all()?;
    }
    remove_checkpoint(part, control.fence)
}

#[cfg(test)]
pub(crate) mod tests;
