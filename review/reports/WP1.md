# Phase 1 — remove self-inflicted overhead

Scientific outputs: unchanged. The output-identity test (44 tables, exact
digests on macOS) passed after every work package; the R-oracle suite
(`scientific_reference`, 16 tests) passed.

## WP1.1 Throttled cancellation probe

`rnaa-runtime::ProbeThrottle` rate-limits the job-ownership probe: a probe that
succeeded within `RNAA_CANCEL_PROBE_MS` (default 50 ms) is reused, a failed one
never is. It is applied inside `Database::check_job`, the single production
probe, and shared by every handle of a lease. Cancellations, completions,
lease expiry and token changes made in-process bump a process epoch, so they
are seen by the very next probe; other processes' changes are seen within one
interval. Transactions are never throttled (a transaction must see its own
state), and every catalog write still validates ownership inside its
transaction, so publication is not weakened. `check_job_now()` probes
unconditionally.

Deviation from the prompt: the 340 `check: &impl Fn() -> Result<()>`
signatures were not migrated to a `Fence` type. Throttling at the one probe
gives the whole performance effect with a 60-line change; the signature
unification belongs with the `StageCtx` work (WP4.1). The hand-rolled cadences
(`Checkpoints`, `ScanControl`) remain and are now merely redundant.

Tests changed: `replacing_the_named_catalog_cannot_keep_an_old_connection_authorized`
uses `check_job_now()` for the external catalog replacement it simulates (the
property is that the next real probe rejects it).

## WP1.2 Hash each file once

`manifest::digest_cache`: a process-wide cache keyed by path and algorithm,
validated by device, inode, length, mtime and ctime. Following git's racy rule,
a digest is remembered only when the file had not changed for 50 ms (2 s on
whole-second filesystems) before reading began, so a same-size rewrite in the
same timestamp tick can never be confused with the cached content; the second
"confirmation" hashing pass now runs only for such recently modified files.
`snapshot*`, `matches_file*`, `compute_sha256` and `compute_md5` use it;
`compute_md5`/`compute_sha256` are one generic function now. `forget_cached_digests()`
clears it for explicit verification.

Not done: persisting the cache in the catalog across processes; computing MD5
in the download stream (a downloaded file is re-hashed once at its first
verification, as the racy rule requires); read-only payload permissions.

Tests changed: `cancellation_cleans_only_owned_staging_and_preserves_original_bytes`
counts checkpoints on a warm second run (a cached file passes fewer
checkpoints); the property, no leaked staging at any checkpoint, is unchanged.
New: `digest_cache::entries_follow_the_file_identity_and_the_racy_rule`.

## New: catalog connection reuse

Not in the prompt, found by the WP0 counters: `Database::read`/`write` opened a
new SQLite connection (open, schema read, four pragmas) for every operation —
about 500 per second during quantification. `db::pool` keeps up to eight idle
autocommit connections per catalog, keyed by the catalog's device and inode so a
replaced catalog is never served by an old connection. Reuse is opt-in: the
`rnaa` binary enables it and closes idle connections when a command ends (so
SQLite checkpoints and removes the WAL as before). Library users keep one
connection per operation, because an idle WAL connection blocks exclusive
operations (such as a journal-mode change) from another connection in the same
process; four `format_migration` tests showed exactly that when reuse was
global.

Test changed: the storage-usage hard-link test takes the observed size of the
catalog's `-wal`/`-shm` files from the report instead of re-measuring them
(the log may grow after the scan).

## WP1.3, WP1.4, WP1.5 (not done)

Single-pass FASTQ validation, trimmed reads without an uncompressed detour, and
HDF5 reads without a private copy were not implemented in this pass. They are
the next speed items once the overheads above are gone; WP1.5 needs a reader
"finish" identity check at every frozen-HDF5 call site, and the existing tests
that rewrite a file in place after authentication must then expect an error.

## WP1.6 Scheduler

The two-second idle sleep in `drive_quant_phase` is replaced by a wait that
returns as soon as any worker's join handle reports completion (checked every
20 ms), still bounded by two seconds for external download progress.
The set-based run-state queries and the benchmark-chosen worker split were not
done.

## WP1.7 Build profile

See the WP1.7 section of WP2.md (measured together with the kernels).

## Test-suite effect

Full `cargo test --workspace --all-features` on the same machine:
`eefa547` 62 min (1,055 passed, 1 failed during a laptop sleep);
after Phase 1 and 2: see the summary below. One integration test
(`abundance_analysis_integration`) went from 452 s to 106 s with WP1.1 and WP1.2
alone.
