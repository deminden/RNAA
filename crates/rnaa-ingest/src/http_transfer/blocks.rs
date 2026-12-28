//! Read one remote file over several connections and return its bytes in order.
//!
//! Workers fetch consecutive blocks into a bounded window ahead of the reader.
//! The transfer still has one writer that appends, hashes and checkpoints a
//! prefix, so resuming and verification do not depend on the connection count.
use super::{
    Checkpoint, DownloadConfig, Transfer, admission::TransferBudget, connections::Tuner,
    content_range, identity_request, same_location,
};
use anyhow::{Context, Result, bail};
use reqwest::{
    Method, StatusCode,
    blocking::Response,
    header::{
        CONTENT_ENCODING, CONTENT_RANGE, ETAG, HeaderMap, HeaderName, IF_RANGE, LAST_MODIFIED,
        RANGE, RETRY_AFTER,
    },
};
use std::{
    collections::{BTreeMap, VecDeque},
    io::Read,
    sync::{Arc, Condvar, Mutex, MutexGuard},
    thread::JoinHandle,
    time::{Duration, Instant},
};

const CHUNK: usize = 64 * 1024;
const BLOCK_RETRIES: u32 = 3;
/// A server that asks for less load gets more time for each block.
const REFUSED_RETRIES: u32 = 8;
const LONGEST_WAIT: Duration = Duration::from_secs(30);

/// The server answered 403, 429 or 503.
#[derive(Debug)]
struct Refused {
    status: StatusCode,
    wait: Option<Duration>,
}

impl std::fmt::Display for Refused {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "block request returned status {}", self.status)
    }
}
impl std::error::Error for Refused {}

/// How a file is divided. Small files are not worth extra connections.
#[derive(Clone, Copy, Debug)]
pub(super) struct Split {
    pub block: u64,
    pub minimum: u64,
    /// Time over which the speed at one number of connections is measured.
    pub probe: Duration,
}

impl Split {
    pub const DEFAULT: Self = Self {
        block: 8 * 1024 * 1024,
        minimum: 64 * 1024 * 1024,
        probe: Duration::from_secs(3),
    };

    /// Blocks kept ahead of the reader. The spare ones let the other
    /// connections continue while the next block to write is still arriving.
    fn window(parts: usize) -> u64 {
        2 * parts as u64
    }

    pub fn memory_bytes(self, parts: usize) -> u64 {
        if parts <= 1 {
            0
        } else {
            self.block.saturating_mul(Self::window(parts))
        }
    }
}

struct Source {
    url: String,
    config: DownloadConfig,
    etag: Option<String>,
    modified: Option<String>,
    validator: Option<String>,
    start: u64,
    total: u64,
    block: u64,
    deadline: Instant,
}

impl Source {
    fn blocks(&self) -> u64 {
        (self.total - self.start).div_ceil(self.block)
    }

    fn range(&self, block: u64) -> (u64, u64) {
        let start = self.start + block * self.block;
        (start, (start + self.block).min(self.total))
    }

    /// `None` means that the server does not serve this version by range.
    fn request(&self, start: u64, end: u64) -> Result<Option<Response>> {
        let remaining = self.deadline.saturating_duration_since(Instant::now());
        if remaining.is_zero() {
            bail!("HTTP transfer deadline reached");
        }
        let mut request = identity_request(Method::GET, &self.url, &self.config, remaining)?
            .header(RANGE, format!("bytes={start}-{}", end - 1));
        if let Some(validator) = &self.validator {
            request = request.header(IF_RANGE, validator);
        }
        let response = request.send().context("block request failed")?;
        if response.status() == StatusCode::OK {
            return Ok(None);
        }
        if matches!(
            response.status(),
            // The file itself was served, so 403 means too many connections. ENA does that.
            StatusCode::TOO_MANY_REQUESTS | StatusCode::SERVICE_UNAVAILABLE | StatusCode::FORBIDDEN
        ) {
            let wait = header(response.headers(), RETRY_AFTER)
                .and_then(|value| value.parse().ok())
                .map(Duration::from_secs);
            return Err(Refused {
                status: response.status(),
                wait,
            }
            .into());
        }
        if response.status() != StatusCode::PARTIAL_CONTENT {
            bail!("block request returned status {}", response.status());
        }
        let headers = response.headers();
        let range = content_range(header(headers, CONTENT_RANGE).context("no Content-Range")?)?;
        if (range.start, range.end + 1, range.total) != (start, end, self.total)
            || header(headers, CONTENT_ENCODING).is_some_and(|value| value != "identity")
            || header(headers, ETAG) != self.etag.as_deref()
            || header(headers, LAST_MODIFIED) != self.modified.as_deref()
            || !same_location(response.url().as_str(), &self.url)
        {
            bail!("block response describes another range or version of the file");
        }
        Ok(Some(response))
    }
}

fn header(headers: &HeaderMap, name: HeaderName) -> Option<&str> {
    headers.get(name)?.to_str().ok()
}

#[derive(Default)]
struct Block {
    chunks: VecDeque<Vec<u8>>,
    complete: bool,
}

#[derive(Default)]
struct State {
    next_fetch: u64,
    next_read: u64,
    blocks: BTreeMap<u64, Block>,
    /// The server answered one block request with exactly that block.
    ranges_work: bool,
    ranges_refused: bool,
    failure: Option<String>,
    stopped: bool,
    /// Connections that should work, and those that do.
    wanted: usize,
    working: usize,
    received: u64,
    /// The server asked for less load since the count was last chosen.
    refused: bool,
}

struct Shared {
    source: Source,
    state: Mutex<State>,
    changed: Condvar,
}

impl Shared {
    fn lock(&self) -> MutexGuard<'_, State> {
        self.state.lock().expect("HTTP block state")
    }

    fn update(&self, change: impl FnOnce(&mut State)) {
        change(&mut self.lock());
        self.changed.notify_all();
    }

    fn work(&self) {
        let _open = rnaa_runtime::usage::Connection::open();
        while let Some(block) = self.claim() {
            if let Err(error) = self.fetch(block) {
                self.update(|state| {
                    state.failure.get_or_insert_with(|| format!("{error:#}"));
                    state.stopped = true;
                });
            }
        }
    }

    /// Ask for a number of connections. Extra ones end after their block.
    fn want(&self, count: usize) -> usize {
        let mut state = self.lock();
        state.wanted = count;
        state.refused = false;
        let missing = count.saturating_sub(state.working);
        state.working += missing;
        drop(state);
        self.changed.notify_all();
        missing
    }

    fn claim(&self) -> Option<u64> {
        let mut state = self.lock();
        loop {
            if state.stopped
                || state.next_fetch >= self.source.blocks()
                || state.working > state.wanted
            {
                state.working -= 1;
                return None;
            }
            if state.next_fetch < state.next_read + Split::window(state.wanted) {
                let block = state.next_fetch;
                state.next_fetch += 1;
                state.blocks.insert(block, Block::default());
                return Some(block);
            }
            state = self.changed.wait(state).expect("HTTP block state");
        }
    }

    fn fetch(&self, block: u64) -> Result<()> {
        let (mut start, end) = self.source.range(block);
        let mut attempt = 0;
        loop {
            let from = start;
            let error = match self.copy(block, &mut start, end) {
                Ok(()) => return Ok(()),
                Err(error) => error,
            };
            // A connection that delivered something is no repeated failure.
            attempt = if start > from { 1 } else { attempt + 1 };
            let refused = error.downcast_ref::<Refused>();
            let retries = if refused.is_some() {
                REFUSED_RETRIES
            } else {
                BLOCK_RETRIES
            };
            let wait = refused
                .and_then(|refused| refused.wait)
                .unwrap_or(Duration::from_millis(250 << attempt))
                .min(LONGEST_WAIT);
            if refused.is_some() {
                self.lock().refused = true;
            }
            if attempt > retries {
                return Err(error.context(format!("bytes {start}-{} failed", end - 1)));
            }
            tracing::debug!(url = self.source.url, start, "HTTP block retry: {error:#}");
            let until = Instant::now() + wait;
            let mut state = self.lock();
            while !state.stopped && Instant::now() < until {
                let wait = until.saturating_duration_since(Instant::now());
                state = self
                    .changed
                    .wait_timeout(state, wait)
                    .expect("HTTP block state")
                    .0;
            }
            if state.stopped {
                return Ok(());
            }
        }
    }

    /// Append the rest of a block. `start` advances with the accepted bytes.
    fn copy(&self, block: u64, start: &mut u64, end: u64) -> Result<()> {
        let Some(mut response) = self.source.request(*start, end)? else {
            let mut state = self.lock();
            if state.ranges_work {
                bail!("the file changed during its transfer");
            }
            state.ranges_refused = true;
            state.stopped = true;
            drop(state);
            self.changed.notify_all();
            return Ok(());
        };
        self.update(|state| state.ranges_work = true);
        while *start < end {
            let mut chunk = vec![0; CHUNK.min(usize::try_from(end - *start)?)];
            let count = response.read(&mut chunk).context("block was interrupted")?;
            if count == 0 {
                bail!("block was truncated");
            }
            chunk.truncate(count);
            *start += count as u64;
            let mut state = self.lock();
            if state.stopped {
                return Ok(());
            }
            // The first response got here before this connection did.
            if block < state.next_read {
                return Ok(());
            }
            let slot = state
                .blocks
                .get_mut(&block)
                .context("HTTP block is not claimed")?;
            slot.chunks.push_back(chunk);
            slot.complete = *start == end;
            state.received += count as u64;
            drop(state);
            self.changed.notify_all();
        }
        Ok(())
    }
}

/// An HTTP body, optionally continued over further connections.
pub(super) struct Body {
    first: Option<Response>,
    /// Bytes of the current block that the open response still has to deliver.
    first_left: u64,
    parallel: Option<Parallel>,
    /// The highest number of connections that this body used.
    pub connections: usize,
}

struct Parallel {
    shared: Arc<Shared>,
    workers: Vec<JoinHandle<()>>,
    chunk: Vec<u8>,
    used: usize,
    split: Split,
    /// Starts when the first response is closed, which competes until then.
    tuner: Option<Tuner>,
}

impl Drop for Parallel {
    fn drop(&mut self) {
        self.shared.update(|state| state.stopped = true);
        for worker in self.workers.drain(..) {
            let _ = worker.join();
        }
    }
}

impl Body {
    pub fn single(response: Response) -> Self {
        Self {
            first: Some(response),
            first_left: 0,
            parallel: None,
            connections: 1,
        }
    }

    /// Keep the open response for the first block, and as the fallback when the
    /// server turns out not to support ranges.
    pub fn parallel(
        response: Response,
        saved: &Checkpoint,
        split: Split,
        parts: usize,
        config: &DownloadConfig,
        control: &Transfer<'_>,
    ) -> Result<Self> {
        let source = Source {
            url: saved.effective_url.clone(),
            config: config.clone(),
            etag: saved.etag.clone(),
            modified: saved.last_modified.clone(),
            validator: saved.validator().map(str::to_owned),
            start: saved.committed_bytes,
            total: saved
                .total_bytes
                .context("parallel transfer needs a known size")?,
            block: split.block,
            deadline: control.deadline,
        };
        let (start, end) = source.range(0);
        let shared = Arc::new(Shared {
            source,
            state: Mutex::new(State {
                next_fetch: 1,
                next_read: 1,
                ..State::default()
            }),
            changed: Condvar::new(),
        });
        let mut parallel = Parallel {
            shared: Arc::clone(&shared),
            workers: Vec::with_capacity(parts),
            chunk: Vec::new(),
            used: 0,
            split,
            tuner: None,
        };
        parallel.connect(parts)?;
        Ok(Self {
            first: Some(response),
            first_left: end - start,
            parallel: Some(parallel),
            connections: parts,
        })
    }

    /// Change the number of connections when that makes the file arrive faster,
    /// or when its share of the budget changed.
    pub fn tune(&mut self, limit: usize, budget: &mut TransferBudget<'_>) -> Result<()> {
        let (None, Some(parallel)) = (&self.first, &mut self.parallel) else {
            return Ok(());
        };
        let (count, received, refused) = {
            let state = parallel.shared.lock();
            (state.wanted, state.received, state.refused)
        };
        let now = Instant::now();
        let Some(next) = parallel
            .tuner
            .get_or_insert_with(|| Tuner::new(parallel.split.probe, now, count))
            .next(now, count, limit, received, refused)
        else {
            return Ok(());
        };
        if next > count && !budget.widen(parallel.split, next)? {
            return Ok(());
        }
        tracing::debug!(url = parallel.shared.source.url, next, "HTTP connections");
        parallel.connect(next)?;
        self.connections = self.connections.max(next);
        Ok(())
    }

    pub fn read(&mut self, buffer: &mut [u8], control: &Transfer<'_>) -> Result<usize> {
        if let Some(response) = &mut self.first {
            let Some(parallel) = &self.parallel else {
                return Ok(response.read(buffer)?);
            };
            if self.first_left == 0 {
                self.first_left = match parallel.ranges() {
                    Some(false) => {
                        tracing::info!("the server does not serve ranges; using one connection");
                        self.parallel = None;
                        return Ok(response.read(buffer)?);
                    }
                    Some(true) => 0,
                    // A server may answer other connections only after this one.
                    None => parallel.skip_block(),
                };
            }
            if self.first_left > 0 {
                let limit = usize::try_from(self.first_left)
                    .unwrap_or(usize::MAX)
                    .min(buffer.len());
                let count = response.read(&mut buffer[..limit])?;
                self.first_left -= count as u64;
                parallel.shared.lock().received += count as u64;
                return Ok(count);
            }
            self.first = None;
        }
        self.parallel
            .as_mut()
            .expect("parallel body has workers")
            .read(buffer, control)
    }
}

impl Parallel {
    fn connect(&mut self, count: usize) -> Result<()> {
        self.workers.retain(|worker| !worker.is_finished());
        for _ in 0..self.shared.want(count) {
            let shared = Arc::clone(&self.shared);
            self.workers.push(
                std::thread::Builder::new()
                    .name("rnaa-http-block".into())
                    .spawn(move || shared.work())?,
            );
        }
        Ok(())
    }

    fn wait<'a>(&'a self, state: MutexGuard<'a, State>) -> MutexGuard<'a, State> {
        // Wake regularly so the caller can observe cancellation and deadlines.
        self.shared
            .changed
            .wait_timeout(state, Duration::from_millis(100))
            .expect("HTTP block state")
            .0
    }

    /// Whether blocks can be fetched, or `None` while no connection has an answer.
    fn ranges(&self) -> Option<bool> {
        let state = self.shared.lock();
        if state.ranges_work || state.next_read >= self.shared.source.blocks() {
            Some(true)
        } else if state.ranges_refused || state.failure.is_some() {
            Some(false)
        } else {
            None
        }
    }

    /// Leave the next block to the open response and return its size.
    fn skip_block(&self) -> u64 {
        let mut state = self.shared.lock();
        let block = state.next_read;
        state.blocks.remove(&block);
        state.next_read += 1;
        state.next_fetch = state.next_fetch.max(state.next_read);
        drop(state);
        self.shared.changed.notify_all();
        let (start, end) = self.shared.source.range(block);
        end - start
    }

    fn read(&mut self, buffer: &mut [u8], control: &Transfer<'_>) -> Result<usize> {
        while self.used == self.chunk.len() {
            let Some(chunk) = self.next_chunk(control)? else {
                return Ok(0);
            };
            self.chunk = chunk;
            self.used = 0;
        }
        let count = buffer.len().min(self.chunk.len() - self.used);
        buffer[..count].copy_from_slice(&self.chunk[self.used..self.used + count]);
        self.used += count;
        Ok(count)
    }

    fn next_chunk(&self, control: &Transfer<'_>) -> Result<Option<Vec<u8>>> {
        loop {
            control.poll()?;
            let mut state = self.shared.lock();
            let block = state.next_read;
            if block >= self.shared.source.blocks() {
                return Ok(None);
            }
            if let Some(slot) = state.blocks.get_mut(&block) {
                if let Some(chunk) = slot.chunks.pop_front() {
                    return Ok(Some(chunk));
                }
                if slot.complete {
                    state.blocks.remove(&block);
                    state.next_read += 1;
                    drop(state);
                    self.shared.changed.notify_all();
                    continue;
                }
            }
            // Bytes that arrived in order before a failure are kept.
            if let Some(failure) = &state.failure {
                bail!("{failure}");
            }
            drop(self.wait(state));
        }
    }
}
