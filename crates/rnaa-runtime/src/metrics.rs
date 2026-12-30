//! Process-wide execution counters and phase timers.
//!
//! Counters observe work and never change it. They are cumulative for the
//! process: a command or stage reports the difference between two
//! [`Snapshot`]s. Stages that run concurrently in one process (for example
//! parallel quantification workers) share the counters, so their deltas
//! overlap; the per-command totals are exact.
//!
//! Counting costs one relaxed atomic add per call. Callers count per buffer or
//! per file, never per byte or per record.

use std::collections::BTreeMap;
use std::io::{self, BufRead, Read, Write};
use std::sync::Mutex;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

use serde::{Deserialize, Serialize};

macro_rules! counters {
    ($($variant:ident => $field:ident: $doc:literal,)*) => {
        /// A named process-wide counter.
        #[derive(Clone, Copy, Debug, PartialEq, Eq)]
        #[repr(usize)]
        pub enum Counter {
            $(#[doc = $doc] $variant,)*
        }

        const COUNTERS: usize = [$(Counter::$variant,)*].len();
        static VALUES: [AtomicU64; COUNTERS] = [const { AtomicU64::new(0) }; COUNTERS];

        /// Values of every counter at one instant, or the difference of two.
        #[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
        #[serde(default)]
        pub struct CounterSnapshot {
            $(#[doc = $doc] pub $field: u64,)*
        }

        impl CounterSnapshot {
            /// Read every counter.
            pub fn now() -> Self {
                Self { $($field: VALUES[Counter::$variant as usize].load(Ordering::Relaxed),)* }
            }

            /// Counter growth since `earlier`.
            pub fn since(&self, earlier: &Self) -> Self {
                Self { $($field: self.$field.saturating_sub(earlier.$field),)* }
            }

            /// Counter names and values in declaration order.
            pub fn fields(&self) -> Vec<(&'static str, u64)> {
                vec![$((stringify!($field), self.$field),)*]
            }
        }
    };
}

counters! {
    Sha256Bytes => sha256_bytes: "Bytes passed through SHA-256 while digesting files or streams.",
    Md5Bytes => md5_bytes: "Bytes passed through MD5 while digesting files or streams.",
    WholeFileDigests => whole_file_digests: "Complete passes over a file to compute or confirm a digest.",
    DigestBytesFastq => digest_bytes_fastq: "Digested bytes of FASTQ files (any algorithm).",
    DigestBytesIndex => digest_bytes_index: "Digested bytes of pseudoalignment index files (any algorithm).",
    DigestBytesHdf5 => digest_bytes_hdf5: "Digested bytes of HDF5 files (any algorithm).",
    Hdf5MetadataBytes => hdf5_metadata_bytes: "Bytes read through the native HDF5 metadata parser.",
    GzipBytesDecompressed => gzip_bytes_decompressed: "Decompressed bytes produced by gzip decoders.",
    FastqDecodePasses => fastq_decode_passes: "FASTQ files opened for a full decode (scan, staging, mapping or trimming).",
    PrivateCopyBytes => private_copy_bytes: "Bytes copied into private temporary copies before reading.",
    TempBytesWritten => temp_bytes_written: "Bytes written to temporary files that are discarded afterwards.",
    CancellationProbes => cancellation_probes: "Calls to a cancellation probe.",
    CancellationProbesReachingDb => cancellation_probes_reaching_db: "Cancellation probes that queried the job catalog.",
    PeriodicOwnershipQueries => periodic_ownership_queries: "Job ownership queries from periodic cancellation polling.",
    SqliteConnectionsOpened => sqlite_connections_opened: "SQLite connections opened on the project or pool catalogs.",
    SqliteStatements => sqlite_statements: "SQL statements started on connections opened by RNAA's catalog layer.",
    SqliteStatementsPrepared => sqlite_statements_prepared: "Successful SQL preparations made by RNAA's catalog calls, excluding internal SQLite recompilation.",
    BootstrapCacheHits => bootstrap_cache_hits: "Runs whose bootstrap samples came from storage.bootstrap_cache.",
    BootstrapCacheMisses => bootstrap_cache_misses: "Runs that were not in storage.bootstrap_cache.",
    BootstrapCacheRefused => bootstrap_cache_refused: "Damaged entries of storage.bootstrap_cache, which were drawn again.",
}

/// Add `amount` to `counter`.
#[inline]
pub fn add(counter: Counter, amount: u64) {
    VALUES[counter as usize].fetch_add(amount, Ordering::Relaxed);
}

/// Add one to `counter`.
#[inline]
pub fn inc(counter: Counter) {
    add(counter, 1);
}

/// Classify a file by name for digest byte totals in benchmarks.
pub fn digest_byte_counter(path: &std::path::Path) -> Option<Counter> {
    let name = path
        .file_name()
        .map(|name| name.to_string_lossy().to_ascii_lowercase())
        .unwrap_or_default();
    if name.contains(".fastq") || name.contains(".fq") {
        Some(Counter::DigestBytesFastq)
    } else if name.ends_with(".index") || name.ends_with(".idx") {
        Some(Counter::DigestBytesIndex)
    } else if name.ends_with(".h5") || name.ends_with(".hdf5") {
        Some(Counter::DigestBytesHdf5)
    } else {
        None
    }
}

pub fn add_digest_bytes(path: &std::path::Path, amount: u64) {
    if let Some(counter) = digest_byte_counter(path) {
        add(counter, amount);
    }
}

/// One file fetched by a command.
#[derive(Clone, Debug, Serialize)]
pub struct TransferRecord {
    pub file: String,
    pub bytes: u64,
    pub seconds: f64,
    pub megabytes_per_second: f64,
    /// The highest number of connections that were open together.
    pub connections: usize,
}

/// Collected only for a command that reports its metrics.
static TRANSFERS: Mutex<Option<Vec<TransferRecord>>> = Mutex::new(None);

pub fn collect_transfers() {
    if let Ok(mut transfers) = TRANSFERS.lock() {
        transfers.get_or_insert_default();
    }
}

pub fn record_transfer(record: TransferRecord) {
    if let Ok(mut transfers) = TRANSFERS.lock()
        && let Some(transfers) = &mut *transfers
    {
        transfers.push(record);
    }
}

pub fn take_transfers() -> Vec<TransferRecord> {
    TRANSFERS
        .lock()
        .ok()
        .and_then(|mut transfers| transfers.take())
        .unwrap_or_default()
}

/// Totals for one named phase.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct PhaseTotals {
    /// Number of completed guards.
    pub calls: u64,
    /// Summed wall time of completed guards, in nanoseconds. Nested or
    /// concurrent guards of the same phase are summed, so this can exceed
    /// the elapsed time of the command.
    pub wall_ns: u64,
}

static PHASES: Mutex<BTreeMap<&'static str, PhaseTotals>> = Mutex::new(BTreeMap::new());

/// Records the wall time between its creation and its drop under a static name.
#[must_use = "a phase is timed until the guard is dropped"]
pub struct PhaseGuard {
    name: &'static str,
    start: Instant,
}

/// Time a named phase until the returned guard is dropped.
pub fn phase(name: &'static str) -> PhaseGuard {
    PhaseGuard {
        name,
        start: Instant::now(),
    }
}

impl Drop for PhaseGuard {
    fn drop(&mut self) {
        let elapsed = u64::try_from(self.start.elapsed().as_nanos()).unwrap_or(u64::MAX);
        if let Ok(mut phases) = PHASES.lock() {
            let totals = phases.entry(self.name).or_default();
            totals.calls += 1;
            totals.wall_ns = totals.wall_ns.saturating_add(elapsed);
        }
    }
}

/// Counters and phase totals at one instant, or the difference of two.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default)]
pub struct Snapshot {
    pub counters: CounterSnapshot,
    pub phases: BTreeMap<String, PhaseTotals>,
}

/// Wall time and process-wide counter deltas for one stage execution.
pub struct Measurement {
    start: Instant,
    before: Snapshot,
}

#[derive(Serialize)]
pub struct Execution {
    /// Stage wall time up to manifest assembly.
    pub wall_ns: u64,
    /// Deltas overlap when several stages run concurrently in one process.
    pub process_delta: Snapshot,
}

impl Measurement {
    pub fn start() -> Self {
        Self {
            start: Instant::now(),
            before: Snapshot::now(),
        }
    }

    pub fn execution(&self) -> Execution {
        Execution {
            wall_ns: u64::try_from(self.start.elapsed().as_nanos()).unwrap_or(u64::MAX),
            process_delta: Snapshot::now().since(&self.before),
        }
    }
}

impl Snapshot {
    /// Read every counter and phase total.
    pub fn now() -> Self {
        let phases = PHASES
            .lock()
            .map(|phases| {
                phases
                    .iter()
                    .map(|(name, totals)| ((*name).to_owned(), *totals))
                    .collect()
            })
            .unwrap_or_default();
        Self {
            counters: CounterSnapshot::now(),
            phases,
        }
    }

    /// Growth since `earlier`; phases absent from `earlier` are reported whole.
    pub fn since(&self, earlier: &Self) -> Self {
        let phases = self
            .phases
            .iter()
            .filter_map(|(name, totals)| {
                let before = earlier.phases.get(name).copied().unwrap_or_default();
                let delta = PhaseTotals {
                    calls: totals.calls.saturating_sub(before.calls),
                    wall_ns: totals.wall_ns.saturating_sub(before.wall_ns),
                };
                (delta.calls > 0).then(|| (name.clone(), delta))
            })
            .collect();
        Self {
            counters: self.counters.since(&earlier.counters),
            phases,
        }
    }

    /// One human-readable line: nonzero counters, then phases by wall time.
    pub fn summary_line(&self) -> String {
        let mut parts = self
            .counters
            .fields()
            .into_iter()
            .filter(|(_, value)| *value > 0)
            .map(|(name, value)| format!("{name}={value}"))
            .collect::<Vec<_>>();
        let mut phases = self.phases.iter().collect::<Vec<_>>();
        phases.sort_by(|a, b| b.1.wall_ns.cmp(&a.1.wall_ns).then_with(|| a.0.cmp(b.0)));
        parts.extend(phases.into_iter().map(|(name, totals)| {
            format!(
                "{name}={:.3}s/{}",
                totals.wall_ns as f64 / 1e9,
                totals.calls
            )
        }));
        parts.join(" ")
    }
}

/// A reader or writer that adds the bytes passing through it to a counter.
///
/// For [`Read`] the bytes returned by `read` are counted; for [`BufRead`]
/// the bytes passed to `consume`; for [`Write`] the bytes accepted by `write`.
#[derive(Debug)]
pub struct Counted<T> {
    inner: T,
    counter: Counter,
}

impl<T> Counted<T> {
    pub fn new(inner: T, counter: Counter) -> Self {
        Self { inner, counter }
    }

    pub fn get_ref(&self) -> &T {
        &self.inner
    }

    pub fn get_mut(&mut self) -> &mut T {
        &mut self.inner
    }

    pub fn into_inner(self) -> T {
        self.inner
    }
}

impl<R: Read> Read for Counted<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let read = self.inner.read(buf)?;
        add(self.counter, read as u64);
        Ok(read)
    }
}

impl<R: BufRead> BufRead for Counted<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        self.inner.fill_buf()
    }

    fn consume(&mut self, amount: usize) {
        add(self.counter, amount as u64);
        self.inner.consume(amount);
    }
}

impl<W: Write> Write for Counted<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let written = self.inner.write(buf)?;
        add(self.counter, written as u64);
        Ok(written)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn deltas_cover_only_work_between_snapshots() {
        let before = Snapshot::now();
        add(Counter::Sha256Bytes, 10);
        inc(Counter::WholeFileDigests);
        {
            let _guard = phase("metrics.test");
        }
        let delta = Snapshot::now().since(&before);
        // Other tests may run concurrently, so assert lower bounds only.
        assert!(delta.counters.sha256_bytes >= 10);
        assert!(delta.counters.whole_file_digests >= 1);
        assert!(delta.phases["metrics.test"].calls >= 1);
        assert!(delta.summary_line().contains("sha256_bytes="));
    }

    #[test]
    fn counted_readers_count_consumed_bytes_once() -> io::Result<()> {
        let before = CounterSnapshot::now().md5_bytes;
        let mut reader = Counted::new(io::BufReader::new(&b"abcdef"[..]), Counter::Md5Bytes);
        let mut line = String::new();
        reader.read_line(&mut line)?;
        let mut rest = Vec::new();
        reader.read_to_end(&mut rest)?;
        assert_eq!(line, "abcdef");
        assert!(CounterSnapshot::now().md5_bytes - before >= 6);
        Ok(())
    }

    #[test]
    fn snapshots_round_trip_through_json() -> anyhow::Result<()> {
        let snapshot = Snapshot::now();
        let text = serde_json::to_string(&snapshot)?;
        let parsed: Snapshot = serde_json::from_str(&text)?;
        assert_eq!(parsed.counters, snapshot.counters);
        Ok(())
    }
}
