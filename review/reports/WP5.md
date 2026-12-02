# Phase 5 — Tests

Branch `hardening/0.4`. Status per work package; numbers measured on the
development Mac (Apple silicon, native toolchain), debug profile.

The follow-up added two generated-case checks for WP5.4. The selection test
compares top-variance results with a stable full sort using exact pairwise
squared differences on 24 matrices. The FASTQ test compares preflight with an
independent line parser over 224 inputs and checks mapping-reader record totals,
including CRLF and missing final newlines. The test exercises preflight and
the production one-pass reader using `MappingMode::Streaming`.

`proptest` now varies the transcript-to-gene assignments and fractional counts
in the pre-rounding mass check. A second property checks that complete DE
offsets and size factors have unit geometric means on partly sparse cohorts.
Correlation tiles vary dimensions and include Kendall in the exact transpose
check. Top-k comparisons decode coefficients and compare their floating-point
bits. The tied PCA property checks the canonical sign with cancelling expression
profiles and both eigensolver dimensions. All 27 focused tests passed, including
the pinned Hellcor and R PCA oracles. The change adds 60 Rust test lines.

The pinned mincorr Hellcor pair API returned different values for 19 of 156
generated pairs when the input order was reversed. The largest absolute
difference was `5.38e-15`. RNAA now evaluates each pair in ascending input
row order. Generated cases compare overlapping tiles with their exact
transpose and the full square. The sparse writer checks top-k and threshold
entries against the dense values.
[Engine API request](../../docs/adr/0002-upstream-requests.md#mincorr)

| Item | Status |
|---|---|
| 5.1 one integration binary per crate | done (see below) |
| 5.2 shared fixtures | done. `TestProject` shares project setup, run cohorts, abundance fixtures, and mock references. CLI tests share command launch, resource waits, paired projects, published output paths, table readers, and recovery diagnostics. Repeated six-line windows fell from 18.7% to 4.9%, meeting the target of less than 5%. |
| 5.3 replace self-oracles | done for the three cases the review named. `legacy_adjust_for_test` (the superseded dense residualisation kept only to compare against) is deleted; its three tests now check the closed-form one-way residual (each value minus its condition-group mean, within 1e-12) and the recorded design matrix, and the no-adjustment case checks decoded values bit for bit instead of TSV bytes. `rowwise_projection_matches_the_original_view_calculation_exactly`, which re-typed the production formula, became a comparison with the normal-equations (LU) residual. The test-only TSV `write_matrices` in `deseq2/output.rs` and its three self-comparison tests are deleted; the production HDF5 writer gets a read-back round-trip test and an invalid-input test instead. Edge-adjustment coverage is described below. |
| 5.4 property tests | Seeded and `proptest` cases cover correlation invariants, exact top-k and threshold output against dense output, residual properties and module score orientation. Import checks cover unrounded mass, permutations, scaled library totals and the geometric mean of length offsets. Generated selection and FASTQ cases check the current kernels and the one-pass reader. |
| 5.5 deterministic concurrency | partly. Crash workers signal readiness, recovery tests use controlled lease expiry, and HTTP and mock SRA fixtures use explicit release points. The fixed-delay helper and shell or pre-exec fixture sleeps are gone. Bounded observation loops still use `rnaa_runtime::test_wait`. |
| 5.6 loosen brittle assertions | done for the Rust workspace. Failure checks use typed conditions or controlled failure and retry. Numerical export comparisons read decoded fields. |
| 5.7 coverage and real-read end-to-end | Done. The CI job uploads per-crate line coverage and the workspace test suite runs an offline public yeast read fixture. |

The WP5.2 migration measurement used the existing duplication script over 92 Rust
files. It found 804 of 16,864 normalized lines in repeated six-line windows.
The final pass verified 134 focused CLI integration tests, including all four
isolated download-worker cases. Formatting and strict Clippy passed for both
CLI integration targets with all features enabled.

Reference and read publication now exercise the same fixture and wait cases.
The shared suite still checks the previous reference head, a one-byte-short
allowance, directory replacement before registration, and preservation of
local files during a blocked batch. The combined capacity and blob test
checks that the blob wait inherits time charged during the capacity wait and
then receives the typed `ResourceRefused` condition. An earlier wall-clock
assertion also counted work outside the wait and was sensitive to test load.

Removing the duplicate fixtures and reference publisher forwarding module
cut 421 physical Rust lines. Across the five audited source trees, normalized
lines in repeated six-line windows fell from 3,201 of 81,718 to 3,028 of
81,360. All 39 focused tests passed, including native reference sharing,
download recovery, and exact scientific output identity. Formatting and
strict Clippy passed for the affected packages.

The current 91-file tree has 835 of 17,046 normalized CLI integration-test
lines in repeated six-line windows (4.9%), below the 5% ceiling. Quantification
admission uses the shared typed metrics reader, and the correlation wait and
cancellation tests share the same network fixture generator. Download,
preprocessing, quantification, DE, and reference recovery now share the
worker that stops at the staged-file, seal, transaction, and commit
boundaries. The stage-specific assertions and recovery clocks stay intact.
QC, retained inputs, and SRA view tests use the shared CLI launch and JSON
checks. Native fixtures share the same gzip writer.

Generation tests reuse project setup, run leases, output registration and
successful commits across download, preprocessing, quantification, DE and
reference fixtures. The binding tests share the same count lease setup.
Crash workers still stop at their original boundaries. Rollback, pruning
and lineage tests still assert their stage-specific outcomes.

Quantification recovery checks the observed interrupted owner in one
function used by both passes. The second pass repeats that check under
the reacquired run lock after looking through history. Together these
changes removed 142 Rust lines. All 136 focused tests passed, including
the exact scientific output check. Formatting and strict Clippy passed.

## WP5.1 One integration binary per crate

Each crate now sets `autotests = false` and declares its integration binaries
explicitly:

| Crate | Before | After |
|---|---|---|
| `rnaa` | 59 binaries, 272 tests | `it` (268 tests) and `isolated` (4) |
| `rnaa-core` | 7 binaries, 73 tests | `it` (57) and `crash` (16) |
| `rnaa-stages` | 9 binaries, 70 tests | `it` (70) |
| `rnaa-formats` | 1 binary | unchanged |

`tests/it/main.rs` loads each former test file in place with `#[path]`, so the
files did not move and their fixture paths resolve as before. Shared support
files are now loaded once at the binary root (`crate::support`,
`crate::representation_support`, `crate::representation_fixture`) and the test
files `use` them instead of each compiling a private copy.

The initial `isolated` binary held only the download-worker tests:
`actual_download_blob_wait_rechecks_current_source_or_cancellation_before_replacing_history`
failed in two of three full runs inside the shared binary when it observed
an extra owner row after refusal. The four download-worker tests now run in
`it` with the synchronized fixture below. The separate target was removed.

`rnaa-core`'s second binary, `crash`, holds the tests that re-run the test
executable as a child process to kill it at a chosen point (publication,
sharing, retained-view and shared-copy crash recovery, subprocess ownership).

Tests that re-execute the harness pass the worker's name to `--exact`; in one
binary the name carries the module path, so those strings now include it
(`guarded_subprocess_integration::workers::…`, `extract::owned::…`,
`subprocess::handoff::…`, and so on). The command in `CONTRIBUTING.md` and in
the output-identity header is now `cargo test -p rnaa --test it output_identity`.

### Build and test time, `rnaa` crate

| | Before (59 binaries) | After (1 binary) |
|---|---|---|
| Rebuild of the crate's targets after `cargo clean -p rnaa` | 21.9 s, 40.6 GiB of artifacts | 13.2 s, 1.8 GiB |
| Integration test run | 546.7 s (sum of per-binary times; binaries run one after another) | 356.6 s |
| `cargo test -p rnaa` wall time | — | 403 s |

`rnaa-core` and `rnaa-stages` integration runs: 56.6 s + 37.8 s across 16
binaries before; 11.2 s + 38.8 s + 32.6 s across 3 binaries after.

The artifact size is the largest practical win: each of the 59 binaries
statically linked its own debug copy of the whole dependency graph.

### Observed while measuring

Two unit tests failed once each under the load of a concurrent full run and
passed on three immediate reruns:
`rnaa::analysis::de_inputs::tests::busy_later_run_releases_earlier_views_and_full_capacity_before_retry_or_cancel`
("bundle did not finish by its deadline") and
`rnaa_core::generations::gc::unpublished::tests::changed_trash_or_catalog_and_transaction_failure_do_not_authorize_deletion`
(ENOENT). Both are wall-clock or ordering sensitive and belong to WP5.5.

## WP5.5 Test waits

The guarded subprocess crash tests now receive native and guardian PIDs
through a Unix socket after the guarded command's output reaches the caller.
The streaming case receives the descendant PID in the same message. This
removes readiness-file polling while still exercising the real process
ownership, streaming, and closed-stdio paths. The tests continue to observe
kernel state when the condition under test is process exit or lock release.
All 14 tests selected by the macOS `guarded_subprocess_integration` filter
passed in 2.44 seconds after compilation.

Before: 158 `thread::sleep` calls in test code (integration tests and
`#[cfg(test)]` modules); 33 more are in production code (bounded retry and
admission waits) and are out of scope.

The initial migration moved sleep-based waits into `rnaa_runtime::test_wait`.
Its module notes explain the remaining waits:

| Kind | Calls | What it is |
|---|---|---|
| `poll()` | 132 | one 10 ms step inside a loop that has its own deadline assertion, observing a child `rnaa` process, a re-executed test worker, an HTTP peer, or a production wait that has no hook |
| `hold(d)` | 25 | time that has to pass on purpose: a stalled or slow HTTP peer (100 ms to 2 s), mtime granularity (1 s, 1.1 s), crash workers that sleep until killed, and "nothing happens within the window" checks |

`clippy.toml` disallows `std::thread::sleep` and each integration-test binary
root denies `clippy::disallowed_methods`, so a new direct sleep in an
integration test fails the clippy gate. The lint is allowed elsewhere in the
workspace because production code still has its bounded waits.

The job ownership tests now inject time into lease renewal and recovery. They
check renewal, cancellation, and recovery immediately before and at the lease
expiry without waiting for the wall clock. The crash worker reports the lease
identifier over piped stdout after acquiring its writer lock. The parent
waits for that message before testing exclusion and killing the process.
Other production wait loops still need deterministic synchronization points.

The SRA restart tests exercise the stored 45-second lease boundary with an
injected recovery clock. The restarted CLI must first observe the old attempt
and finish the independent run. The test then verifies that recovery preserves
the attempt just before expiry and interrupts it at expiry. The restarted CLI
continues its work after the transition. Killed analysis workers, reference
planners, and abandoned exports use the same recovery clock without editing
the stored deadline. The analysis crash worker also signals readiness on
stdout and parks. The HTTP body cancellation fixture releases its response
only after the cancellation command succeeds.

The five focused CLI integration cases passed in 6.91 seconds, including
both SRA restart cases. The 12 storage job tests and the export recovery test
also passed. Formatting and strict Clippy passed for the changed packages.

Generation producers, file and generation cleanup workers, shared-store
workers, and the reservation crash fixture now use the shared stdout
readiness protocol. The workers park while holding their actual locks.
Generation recovery checks the stored lease boundary using the injected
clock after reaping the child. The HTTP deadline fixture now keeps the server
open until the client returns, with a server watchdog longer than the
assertion's deadline. This prevents an early server EOF from satisfying
the timeout assertion. This pass verified 26 focused storage tests, three
CLI crash and restart tests, and the HTTP deadline test. Formatting and strict
Clippy passed for the changed packages.

A debug trace identifies the active dependency owner captured by a restarted
quantification command. The download crash tests wait for that trace, check
that an unexpired lease was not stolen, and inject the stored expiry time.
The successful retry must claim a higher fencing token after the recovery
event. The two competing recovery tests use the same trace to release a
paused HTTP response only after the follower has observed the producer.
The mock SRA decode tests now block on a FIFO during cancellation or source
changes. Thirteen focused CLI tests and strict Clippy passed. The six
download crash and contention tests finished in 11.91 seconds.

The extractor fixture also receives decoder readiness through a FIFO. If
preflight returns before decoding, closing the writer ends the wait and the
test reports the original extraction error. The focused early-failure test
fell from 5.52 to 0.70 seconds. All 29 ingestion integration tests passed.

The download publication test acquires the only CPU in its private pool after
the worker reports a blob wait. This guarantees the full publication claim
has dropped and freezes its control-only state during inspection. In the
refusal cases it retains the foreign blob lock until the worker joins, so a
retry cannot prepare an incoming owner before rechecking the source change
or cancellation. The worker preserves the typed cause across the batch
boundary, and the test requires `InputChanged` or `Cancelled` as appropriate.
The release case still verifies a successful publication. All four tests
from the old binary passed alongside the HTTP history, resource and job
ownership tests in `it`. Twenty focused integration tests and nine ingestion
unit tests passed, and the worker tests passed two more runs with concurrent
download tests. Formatting and strict Clippy passed. Cargo now lists `it` as
the package's sole integration target.

An overlapping workspace run exposed two tests that did unnecessary catalog
reads while waiting for a handoff. The HTTP readmission fixture stops polling
once it has observed that only the blocker remains. The reference publication
fixture inspects the catalog only after full admission and until it observes
the drop to the control claim. Their deadline and publication assertions are
unchanged. The digest-cache rewrite test now advances the file's modification
time explicitly and exercises the original witness without sleeping.
The file-trash crash fixture waits for actual cleanup and maintenance-lock
acquisition before exercising each crash point. If a child exits early, the
failure includes its exit status and stderr.

Download and recovery fixtures share a blocking loopback listener that
signals when it accepts a socket and reads the request line. The request
tests wait for those signals before sending the remaining bytes. Recovery
responses resume through a condition variable. The HTTP crash test sends
enough data to trigger a byte-based checkpoint and waits for the durable
offset before killing the worker. The native streaming crash test waits for
the descendant to open a FIFO and checks that the FIFO has no reader after
shutdown. These changes removed six fixed-delay calls. Seventy-five focused
tests passed across HTTP transfer, download history, recovery, cleanup, and
native subprocess supervision.

The last three uses of the fixed-delay helper were replaced by a signal from the
actual maintenance-lock refusal, a parked writer in the supervised group, and
observed child termination while guarded output consumption is paused. The
pre-exec fork holds its inherited descriptors until the test closes a Unix
socket. Three additional extractor tests release the fake decoder over a FIFO.
The shared-result tests now observe actual admission denial before cancelling
or dropping the competing bundle. The unpublished-trash test waits for actual
maintenance access before it asserts a rollback or a purge, avoiding a false
failure when an unrelated fork temporarily retains the lock. The 23 selected
cases passed across guarded subprocesses, extraction, catalog maintenance,
unpublished cleanup and shared results.

Resource-pool contention tests now synchronize on claimed reservations.
Threads hand reservations to the test over a channel. Process workers
report an actual refusal while a blocker holds capacity, then report when
their claims are live. The parent checks the pool after all six refusals,
verifies each two-owner wave, and closes the workers' control pipes to
release those claims. A denied bundle can fit its smaller claim but must
leave no partial row in the pool.

The preprocessing cancellation fixture tracks the source-capture and exact
sizing reservations by ID. It sends its handoff only after the exact sizing
reservation has been released. Cancellation asserts the typed condition and
the absence of published output.

The guardian startup and inherited-lifeline fork fixtures now send readiness
over the same Unix socket that controls their release. The parent checks the
resource claim after killing the owner and before releasing the paused worker.
Silent native fixtures block on a FIFO instead of running a busy loop. All 14
guarded subprocess tests passed. This batch removes three Rust lines.

Shared blob copies and retained-view migrations now announce their observed
handoffs over stdout before parking. The legacy importer also signals
immediately before the live SQLite transaction commits. The parent kills
the process on either side of commit and checks the receipt, ownership
rows, and recovery against the durable witness. Project-open tests signal
both lock refusal and completed migration. Unix sockets coordinate the late
writer test, which verifies the actual exit signals for both the sentinel
and the writer. The batch removes six polling sites from storage tests.
The 11 legacy tests and 14 crash and subprocess tests passed, along with
formatting and strict storage Clippy.

Correlation selection and adjustment tests now receive a signal from the
actual admission refusal. A shared fixture bounds both the wait and worker
completion, uses the production resource owner, and verifies the blocker is
the only outstanding claim. This removes five polling sites.
The tests distinguish input changes, cancellation, and disk refusal by
their typed conditions. The selected-row reader also preserves cancellation
through its I/O error. All 30 focused tests passed, including the committed
scientific output digests. Formatting and strict Clippy passed.

The CLI contention tests for download, reference preparation, quantification,
correlation annotation, and shared quantification now receive the actual
wait trace through a pipe. They check catalog ownership and resource claims
at that boundary. The fixture keeps draining the pipe and records diagnostics
through exit. Ten focused CLI tests passed, along with formatting and strict
CLI integration Clippy.

The preprocessing contention fixture also waits for the actual CLI resource
trace. It verifies that only the external claim remains, then exercises
cancellation and release. It checks the terminal catalog state and exact
decoder counts for both commands.

The shared-result fixtures for normalization, correlation, and quantification
now wait for the trace of the specific request. The two-consumer correlation
fixture receives its producer and source-inspection traces in order.
DE, correlation, module, and export admission fixtures use the same pipe
reader for the requested phase. The checks still verify catalog ownership,
active claims, and the published heads before and after each wait. Twenty-two
focused CLI tests passed.

The CLI storage gate tests now advance when the download worker reports that
it has released its inspection claim and is waiting for capacity. The storage
service retry test drives the production worker with a test-only idle wait.
It checks the requested 30-second interval, then frees capacity and observes
a successful retry after a real storage refusal. The isolated test fell
from 32.67 to 1.40 seconds.

Restarted quantification follows the exact observed dependency attempt through
its terminal outcome. Startup reconciliation and scheduler dispatch defer
that run until the outcome is known. Ready peers can progress while the
dependency is pending. A cancelled or failed attempt stays a failure for the
invocation, and its prior count generation stays sealed. The recovery and
download batch passed 55 CLI tests, and all 15 focused ingestion tests passed.

Download restart, SRA source selection and SRA bundle contention now consume
trace notifications through a shared child-process fixture. The source
selector signals only after recording the precise owner attempt. Recovery
and download cancellation receive the loopback server's paused-body signal
before the test releases the body, requests cancellation, or observes a
durable partial file. The 33 focused recovery, worker and SRA cases passed.

The direct and private APFS transfer crash workers now announce the saved
offset through the existing readiness pipe and park. The parent compares
that offset with the synced receipt and checks that resume discards an
injected uncommitted tail. The forever-download cleanup test waits for the
joined batch trace, then applies cleanup while the service remains live.
The finite queue uses the shared bounded exit helper. These changes remove
three fixture polling loops. The two crash cases and 14 download and file
cleanup integration cases passed.

Four in-process publication tests now wait on the actual reservation refusal
for DE, correlation, projection validation, and quantification. They share
the admission fixture with correlation selection and adjustment. Once the
worker signals, each test checks that the competing claim is the only
reservation and exercises its existing cancellation, input change, or
publication path. The worker reports an early exit through the same channel.

Loopback and guardian fixtures now wait for socket readiness with their
existing deadlines. Reference planner tests wait for the capacity grant or
the first written sort run before cancelling or killing the process. The
whole-command recovery fixture serves a truncated body and waits for the
transfer's retry event before killing the producer. It verifies that the
checkpoint records exactly the bytes sent and restores the fixture's original
retry configuration before restarting. The two focused runs passed 56 and
32 tests, both including the frozen scientific outputs. The CLI integration
fixtures measured 4.8% duplicated lines. Bounded process-exit, lock and
independent-run completion observations remain.

The shared catalog test observes the failed initialization lock attempt
before it checks that the database file is absent. Download shutdown
tests observe entry into the idle wait and the wait for in-flight
cancellation. The cancellation fixture holds a catalog writer, waits
for the worker to reach the cancellation boundary, then releases the
writer. The worker verifies that cancellation was recorded before it
finishes its lease.

The HTTP regression uses the shared polling interval to pace the peer
while exercising the actual transport deadline. It checks that the slow
transfer consumed bytes before stopping. The Rust source audit found
one test sleep, inside `rnaa_runtime::test_wait`, and 17 production sleeps.
The change added 13 Rust lines. All 32 focused tests passed, including
the exact scientific output test. Formatting and strict Clippy passed.

The generation cleanup and shared blob tests use the same isolated fork
handshake. Each still checks its own pinned-lock behavior before and after
the child executes. The helper uses a scoped thread and closes the release
stream on failure so the child can exit. The consolidation removes 35 Rust
lines.

The ingest tests and qualification examples share one run record fixture.
Download, publication, preprocessing, quantification and extraction retain
their own layouts, state and test-specific fields. The consolidation removes
77 Rust lines. All 170 ingest unit tests and 23 extractor integration tests
passed, and strict Clippy passed.

## WP5.6 Typed conditions

Native-process supervision now carries resource refusals through the
guardian reply and reports an authenticated exit with its code, signal,
and captured stderr. The tests assert conditions for cancellation, memory
limits, deadlines, and incompatible child-reaping policies. SRA discovery
reports capacity, oversize descriptors, and cancellation as typed failures.
The descriptor reader inspects at most the limit plus one byte of the
response body. The sparse edge export test compares decoded labels,
coefficients, and row count. All 54 focused tests passed on macOS,
including the exact scientific output fixture. Formatting and strict Clippy
passed for the affected crates.

Retained-view admission reports typed changes to catalog, payload and
configuration, and carries resource refusal through SQLite's text limits.
The retained-view and HTTP tests check the typed failures and still verify
that refused operations preserve their prior payloads and checkpoints.
All 18 retained-view and 25 HTTP transfer tests passed.

Verified artifact and HDF5 readers report `InputChanged` for size, digest
and file identity mismatches. Once a native reader sees a changed file
identity, it rejects further reads from that descriptor. The native quant,
table, matrix and edge data readers carry the condition across HDF5 reads.
Historical reattachment reports the same condition for a changed payload,
selected head, candidate inventory or lineage. The quant index cache and
payload publication checks report it for a changed index or destination.
All 63 focused tests passed, including exact scientific output identity.
Formatting and strict Clippy passed.

Extraction tests check `ResourceRefused` for the execution deadline and
insufficient CPU or memory. A reservation from the wrong pool, project, or
run and an incompatible archive selection report `InvalidInput`. Generation
reattachment reports that same condition when the caller's job cannot
publish the requested generation. CLI cleanup tests verify
`InvalidConfiguration` for missing custom references with both cleanup
schedules. The publication and typed-error changes removed 78 Rust lines.
All 64 focused tests passed, including scientific output identity, along
with formatting and strict Clippy.

Normalization records `InputChanged` in the diagnostic for each run whose
quantification no longer verifies. The CLI test checks the stored condition
and the run's demotion, and the three normalization fixtures now share their
design rejection check. This removed 16 more Rust lines. All 10 selected
normalization, typed design, and output identity tests passed.

Bounded JSON, native matrix and sparse-edge writers report `ResourceRefused`
when they exceed their byte allowances. The shared runtime I/O adapter
preserves that condition and cancellation across buffered writes without
requiring a storage dependency in the native formats crate. Correlation
adjustment distinguishes invalid design input from a model changed after
admission. CLI tests read typed run failure events for missing mates and
for aggregate FASTQ limits, and check the typed CLI result for confounded
and non-nested models. All 57 focused tests passed, including the frozen
scientific outputs.

Resolution reports `InvalidInput` for missing accession sources and malformed
filters. Superseded cohort publication, stale membership, and metadata merge
conflicts report `InputChanged`. Tests check the condition, the preserved
cohort and metadata heads, and the resolver's durable failed attempt. The
archive lookup fixture distinguishes a stale selector from an unavailable
publisher by matching each error's type. All 62 focused resolver, metadata,
cohort and CLI tests passed. Across both changes, the workspace lost nine
Rust lines. Formatting and strict Clippy passed for the affected crates.

Analysis input verification and scientific configuration checks now report
`InputChanged` for a stale request. The producer-wait fixtures distinguish
stale settings or metadata from `Cancelled`. The correlation model fixture
checks these conditions when cancellation or a same-size matrix edit occurs
during fitting admission. All 27 analysis-request tests passed.

Current export tests use `InputChanged` for changed gene lists, correlation
settings and contrasts. Resource and numerical oracle tests decode sparse HDF5
edge tables before comparing order, coefficients and row counts.

The normalization fixture asserts `InvalidInput` and confirms the failure
occurred in the DESeq2 fit. The current-export fixture asserts `InputChanged`
for stale native quantification settings and missing lineage. The unused
module gene-set fixture was removed.

The export and survey suites now assert conditions for changes to cohort,
abundance, reference, QC, and model inputs, as well as resource refusal and
invalid format or survey selections. The tests still check that failures
preserve previous exports and catalog state. Cohort and reference verification
pass the condition through to callers. `Condition::with_message` keeps the
specific diagnostic for a new error. This pass removed 20 Rust lines. All 31
focused tests passed, including scientific output identity, along with
formatting and strict Clippy for the affected packages.

The storage unit tests share local run and artifact builders and the
two-project shared-result setup. Across the CLI, ingestion, storage, stages
and analysis `src` trees, including unit fixtures, repeated six-line windows
fell from 4,558 to 4,246. The API, ownership and fixture changes together
removed 239 Rust lines across the workspace.

`rnaa_storage::error` provides a `thiserror` enum with `Cancelled`,
`ResourceRefused`, `InvalidConfiguration`, `InputChanged`, and `InvalidInput`.
`tag(error, condition)` attaches the condition and `condition(&error)` reads it.
Tagging keeps the displayed message and cause chain exactly (unit-tested), so
CLI output does not change. Tagged today:

* `Cancelled` — the job lease check (`job … lost ownership, expired, or was
  cancelled`), which every cancellation probe goes through;
* `ResourceRefused` — any `ResourceAdmissionError` in the chain and FASTQ
  line, decoded group, and staging byte limits. Direct waits on the resource
  pool also report this condition on timeout. Cancellation keeps priority.
* `InvalidConfiguration` — TOML parse and project configuration validation
  failures, including invalid FASTQ line-limit settings.
* `InputChanged` — changed reference sources, FASTQ source and streamed
  preflight checks, and artifact reader byte and file identity mismatches.
* `InvalidInput` — malformed or truncated FASTQ records, corrupt gzip streams,
  invalid FASTQ lane layouts, mate counts or identifiers, and malformed
  transcript-to-gene tables.

In-process tests that tested these by wording or by `is_err()` now match the
condition (job lease loss, reference admission refusal, future config schema,
FASTQ preflight, staging and streaming failures, and verified artifact digest
mismatches). The reused DE model design test compares parsed JSON to the
freshly prepared design contract. The shared condition lookup can recover
conditions carried through standard I/O and CSV reader errors without changing
the displayed diagnostic. The native mapper preserves the condition on
preflight input changes and cancellation when converting Kallistors errors.
Exact paired mapping retains each reader's original failure until both
producers join. A regression test exercises both growth and early EOF in
one mate through the threaded engine.
The tests for transcript-to-gene import and correlation metadata consumption
also assert the types for errors that cross those reader boundaries.

Verification includes focused tests for FASTQ admission, artifact reads,
mapping, and analysis inputs, plus CLI admission tests for quantification
and preprocessing. Strict Clippy passed for `rnaa-ingest`, `rnaa-storage`,
and `rnaa-stages`.

The optional `--metrics-json` report includes `error_condition` on tagged
application failures. CLI integration tests read the enum for cancellation,
changed DE inputs, invalid project TOML, malformed GMT data, and resource
limits on DE, correlation, and modules. A worker whose request digest changes
after it was recorded reports `InputChanged`. The recomputation test for
shared correlation compares decoded edge records, including the header.
Eight focused CLI tests and four storage unit tests passed. Strict Clippy
passed for `rnaa`, `rnaa-storage`, and `rnaa-stages`.
Review of other error producers and file comparisons remains open.

The invalid ingest override tests now identify the rejected `--engine` and
`--prefer` flags in clap's diagnostics. They still check that the original
configuration, catalog state and retained payloads are unchanged.

Correlation metadata preparation retries with resource admission when its
startup allowance returns `ResourceRefused`. That condition survives SQLite
row conversion, output writer errors, and generation lineage verification.
The CLI regression exercises the retry on a real catalog limit and verifies
reuse of the same correlation generation. Publication checks for changed
quantification, DE, or correlation inputs now return `InputChanged`, and
their tests check the type. Fifty-six focused tests passed, including the
scientific output identity check.

Correlation reports `InputChanged` for stale DE producer inputs, including
reference, cohort, QC, and metadata changes. Project reports use the same
condition when a selected generation fails integrity verification. Custom
matrix checks report `InvalidInput` for inactive or QC-ineligible columns and
ambiguous or repeated biological sample identifiers. The metadata admission
tests distinguish cancellation, input changes, and capacity refusal using the
CLI metrics report. Reuse and rejection tests check the published generation
and its seal, while recomputation tests check the scientific request identity.
Twenty distinct focused tests passed, including the golden pipeline output
check. Strict CLI Clippy passed.

The shared error conditions now live in `rnaa-runtime`, which lets the
scientific library classify invalid metadata and designs directly. The
storage error adapter still recognizes reader errors and resource refusals.
Six CLI scenarios now assert `InvalidInput` for rank deficiency, missing
values or columns, insufficient contrast replication, and a cohort reduced
by invalid counts. They retain their checks for generation preservation,
run state, and exclusion of bad count inputs. Analysis unit tests still check
the specific preflight diagnostics. All 15 focused tests passed, including the
committed scientific output identity check. This batch adds 24 Rust lines.

The storage gate also verifies `InputChanged` when an owned download's
source is changed during the capacity wait.

Preprocessing and quantification now record the typed condition in each
run failure event alongside the diagnostic. The resource fixtures verify
`ResourceRefused` for every failed run in the current invocation and check
that previous outputs remain reusable. The QC fixture checks the recorded
mode, filter counts, job outcome and decoded report across reuse. All 19
focused integration tests passed, including exact scientific output identity.

Generation publication and verification share the bounded payload traversal.
The affected tests compare `InputChanged` for altered producer bytes, missing
witnessed files and substituted payload roots, and `ResourceRefused` for
tree, catalog and JSON limits. Correlation and input publication fixtures
also check the condition directly while verifying that failed publication
leaves the current generation and shared ownership intact.

Correlation annotation and module admission now verify typed cancellation,
input change and capacity refusal while preserving the selected generations.
The dense correlation case also checks that publication planned a claim
and never admitted it. Biological sample metadata conflicts now return
`InvalidInput`. The 13 focused stage tests and 17 CLI cases passed, including
the scientific output identity test.

Ingest override tests distinguish parser rejection from typed
`InvalidConfiguration`. Download failure events and dependency recovery
retain the originating condition. Recovery tests check the recorded plan
when inputs are unavailable and `ResourceRefused` when restaging reaches
the storage limit. The downloader shares one FASTQ group validator with
source selection.

The CLI fixtures now share bounded HTTP request parsing, expired file-trash
checks, and the paired FASTQ setup for the high-cardinality mapping case.
The batch removes 98 Rust lines. The six-line duplication audit covers
17,091 normalized CLI test lines, with 833 in repeated windows (4.87%).

Correlation and module preflight share validation for resource settings.
Their tests distinguish invalid limits, malformed or nonoverlapping GMT
inputs, oversized requests and cancellation. Frozen model tests classify
incompatible DE outputs and stale configuration as input changes, and
excessive formula expansion as a resource refusal. The top-k
determinism test compares decoded gene labels and exact floating-point
values, including p- and q-values, across tile and thread counts.
All 59 focused tests passed, including exact macOS pipeline output identity.

Matrix readers now distinguish invalid text and native axes from a changed
admitted file. A managed generation input without a current producer reports
`InputChanged`, and a noncanonical alias reports `InvalidInput`. Replacing
the catalog revokes the owning job with `Cancelled`. Reservation recovery
and shared reuse report `InputChanged` for missing or replaced ownership
proofs, growing metadata, and ambiguous trash. The tests still check that
these failures preserve existing outputs, holds, and catalog rows.

Scientific libraries and storage tests use typed cancellation across the
reader and writer paths. The focused tests covered design, matrix formats,
annotation, selection, quantification preflight, shared publication, and
exact macOS pipeline output identity.

Reference preparation reports invalid FASTA or GTF input, exhausted decoded
byte limits, and changes from the planned sources as separate conditions.
Malformed reference locks report invalid configuration, and an upstream
release change reports changed input while preserving the pin. SRA extraction
uses the same executable validation across preflight, reuse, and freezing.
Tests distinguish malformed biological records, unsupported tool versions,
occupied output directories, exhausted output limits, and cancellation.
Restoring a pinned shared blob returns a resource refusal until the lock
is released. All 90 focused tests passed, including rollback checks against
previous generations and exact scientific output identity on macOS ARM64.

DE and correlation reuse tests share the checks for copied payload digests,
registered artifact roles, committed shared owners, read-only permissions,
and distinct file identities. The retained-read quantification test now
compares the complete lineage with the preprocessing producer's witnesses.

Metadata publication and refresh distinguish malformed tables, edited identity
fields, changes to frozen sources or receipts, cancellation, and contention
for the project writer. Committing a prepared revision in another project
fails before changing its catalog. Tests check the typed failures and compare
decoded sample rows through refresh, conflict resolution, and view recovery.

Analysis, metadata, reference, resolution, extraction, preprocessing, and
quantification share job finalization. If recording the outcome fails, the
error retains the original stage condition and includes the finalization
failure. The regression checks both without depending on diagnostic text.

## WP5.7 Coverage and real reads

CI writes the per-file LLVM line coverage summaries as JSON and publishes
per-crate covered and instrumented line counts and percentages in the job
summary and an artifact. The reporter discovers crate roots from Cargo
metadata, includes `rnaa-analysis`, and labels crates with no coverage data.
The aggregation was verified locally using an actual LLVM export. The
workspace coverage run is part of CI.

The standard offline workspace suite now runs reference preparation, native
quantification, DE, VST, correlation and export on 3,200 public yeast reads
over 38 transcripts. Counts match an exact independent assignment of the
retained reads. The R comparison covers normalized counts, Wald base means,
result masks and significance calls, and dense Spearman correlations. Source
digests and regeneration commands are in the [scientific reference guide](../../validation/scientific/README.md#public-yeast-read-panel).

## Edge statistics and matrix fixtures

The correlation tests use a hand-calculated eight-pair BH fixture. It
checks that unwritten pairs can lower a published q-value and that a tie
uses its largest rank. A separate 5,009-pair fixture checks every emitted
probability bit for bit across in-memory sorting, a disk merge, and a
multi-level disk merge. It also checks monotonic adjusted values and exact
ties. The zero-degrees-of-freedom case checks decoded undefined values, and
merge cancellation checks the typed condition.

The matrix readers and gene selection share TSV numeric parsing, axis ID
validation, and CSV error handling. Malformed values report `InvalidInput`
through the CLI with or without gene selection. A selected row that exceeds
its recorded shape reports `InputChanged` through the I/O layer. Survey and
analysis progress tests reuse the existing command and JSON helpers.

The batch removed 28 Rust lines. All 111 focused tests passed, including
exact pipeline output identity, and the final edge tests checked the
monotonicity and tie properties. Formatting and strict Clippy passed.

## Diagnostic and cleanup conditions

Doctor reports the first classified failure through `--metrics-json` and
prints every check in its normal report. The diagnostics distinguish invalid
configuration from corrupt or unsupported catalog input. The engine assertion
used the built version, rsdeseq2 0.6.1. Both builds produced byte-identical
doctor JSON for an initialized and an uninitialized project. The diagnostic
runs preserved the database and configuration digests.

Cleanup distinguishes blocked maintenance, unavailable restore targets, and
changed files. Tests verify the typed condition for a pinned reader, a restore
collision, and a purged result, alongside their existing file and receipt
checks. The shared-correlation and metadata-refresh fixtures inspect decoded
TSV fields. The batch adds 94 Rust lines.

All 60 selected tests passed, including exact macOS scientific output.
Formatting and strict Clippy passed.

### Failure classification and decoded exports

Exact file capture, correlation sample metadata preparation, and retained-view
lookup now report `InputChanged` for a changed file, matrix, or catalog
association. Download worker tests match a typed panic result. Cancellation
tests check the condition through HTTP, native HDF5 readers, and cached
analysis input verification. The extract isolation fixture checks for the
missing entry receipt, and the SRA configuration case uses a valid TOML
document with an invalid extraction limit.

The retained-view rollback test checks SQLite's trigger error code. DE and
correlation unit tests match the injected error type. The CLI failure test
verifies rollback while a trigger blocks the head write, then runs the same
command after removing the trigger. Metadata reuse checks the generation
and source data in the event.

DE and size-factor exports are compared with the decoded HDF5 labels,
annotations, validity, and floating-point values in both TSV and CSV.
The sparse edge export compares parsed records, including quoted and
annotated fields. Sealed payload and rollback tests retain byte checks
where preserving the exact file is the contract.

This pass added 85 Rust lines. All 107 selected unit and integration tests
passed, including exact scientific output identity. Formatting and strict
Clippy passed for the affected crates.

## Share matrix fixtures and cleanup command checks

Stage and CLI tests share one reader for TSV and native matrices and one
expression fixture writer for native matrices with or without annotations.
The frozen adjustment tests check the expected residual values directly
for both the four-gene TSV and the single-gene native matrix. The cleanup
tests share their JSON command checks with the reference-planning tests.

The batch removed 169 Rust lines. The CLI test duplication audit counted
643 of 16,807 normalized lines in repeated six-line windows, or 3.8%.
Formatting, strict workspace Clippy, and all 160 selected tests passed,
including the exact scientific pipeline replay.

## Share module, import, and reference fixtures

The module resource tests share temporary project setup, plan capture, and
typed failure checks. The canceled publication still compares every prior
output byte for byte. The split-library import check compares normalization
factor presence, length, and values. PCA tests call the analysis crate
directly, and the stages crate uses the configured module-neighbor constant
from its defining crate.

Normalization, retention, and restart tests use one generator for the
one- and two-transcript references. The generated FASTA and GTF contents
match the previous fixtures. The CLI duplication audit counted 631 of
16,771 normalized lines in repeated six-line windows, or 3.8%.

The batch removed 99 Rust lines. Formatting, strict workspace Clippy,
and 61 focused tests passed, including 23 scientific reference tests and
the exact pipeline replay.

## Share FASTQ witness and admission fixtures

The FASTQ fixtures construct input plans through the production witness
lookup and codec probe. The contention tests share a reference, pool, and
reservation setup across their single- and paired-end cases. They still
check the exact decoded inputs, the competing reservation, and the typed
refusal for paired prefixes that cannot fit. Preprocessing tests share gzip
output decoding and verify the execution model when reading each manifest.

The batch removed 100 Rust lines. Formatting, strict workspace Clippy, and
251 tests passed across ingest, focused CLI integration, scientific
references, and exact output replay. The test suite lists archive-lookup
calibration separately under `bench/calibrate.py --archive-lookup`.

## Share export and recovery fixture assertions

The four strict export tests share the command for their validation level
and the corresponding typed input-change check. Correlation cancellation
tests share the reservation check and retry, while still observing their
individual compute, network and model boundaries. Admission fixtures use
one generator for a lane with a late oversized description. Storage
binding and retained-view tests share their fixture setup and repeated
cleanup checks.

The CLI duplication audit counted 613 of 16,700 normalized lines in
repeated six-line windows, or 3.7%. The production and fixture changes
together removed 81 Rust lines. Formatting, strict workspace Clippy,
and 231 focused tests passed, including exact scientific output replay.
[Production changes](WP4.md#share-raw-fastq-roles-and-cancellation-dispatch)

## Share remote recovery and correlation fixtures

Recovery and retained-view suites reuse the temporary project and HTTP
origin setup in 20 places. They still check old and replacement generations,
network request counts, leases, and cleanup. HTTP receipt tests share the
valid input witness and vary the response, receipt or cancellation fence.
Correlation tests share the native formula frame and run the same writer
with each resource limit.

The CLI duplication audit counted 577 of 16,638 normalized lines in
repeated six-line windows (3.5%). The production and fixture changes
together removed 110 Rust lines. Formatting, strict workspace Clippy and
183 focused tests passed on macOS ARM64. The focused tests cover exact
scientific output replay, strict export, and recovery after process death.
[Production changes](WP4.md#share-project-root-and-export-inspection-checks)

## Share temporary project and input fixtures

Native analysis, reference and download tests reuse their own
temporary project setup. The download fixture keeps its resource
pool and retry settings. HTTP transfer tests use one fixture for
a partial file with a strong checkpoint. Grouped import tests
share table creation, strict export tests share manifest loading,
and retained-view tests check the same generation selection in
preview and apply modes.

The batch removed 63 Rust lines. The CLI duplication audit measured
587 of 16,582 normalized lines in repeated six-line windows (3.5%).
Formatting, strict workspace Clippy and 145 focused tests passed on
macOS ARM64. These included exact scientific output replay, interrupted
shared copies, HTTP range resumption and retained-view publication.
[Shared copy change](WP4.md#share-the-ownership-values-for-a-resumed-shared-copy)

## Share CLI command checks and output parsing

Reference, retained-view, QC recovery, generation cleanup, export, and
shared-result tests reuse the command helpers for successful commands,
JSON output, and printed directory paths. Historical lineage tests build
the same command arguments for successful and rejected requests. The
parallel quantification fixtures keep their existing synchronization.
Failures from direct commands report the arguments, output and log tail.
[Job finalization](WP4.md#share-job-finalization-for-export-retention-and-reuse)

## Share retained-view file checks

Input, reference and numerical migration fixtures use the same checks for
matching bytes and independent read-only files. A repeat migration must
return each expected path once and preserve its original inode. Role,
permission, generation and ownership checks remain in their own fixtures.
[Retained-view publication](WP4.md#reserve-each-retained-view-owner-once)

Retained-view tests share the default migration call. Admission and crash
probes still supply their own cancellation fence and resource limits where
the fixture exercises those controls.

## Share subprocess readiness in crash tests

Storage, ingest and analysis tests launch a named worker through the same
readiness helper. The helper owns the child from launch and reaps it on a
failed readiness check. Each test specifies the expected boundary, deadline
and diagnostic streams. The pool contention test reads multiple readiness
events from each worker as reservations pass between waves. The CLI test
duplication check measured 587 of 16,450 normalized lines in repeated
six-line windows (3.6%).
[Matrix planning and verification](WP4.md#derive-native-matrix-plans-from-actual-labels)

## Share the owned extraction fixture

The extraction tests and archive calibration example share project and
lease setup and the publication of the synthetic download generation. The
example holds its download reservation through sealing and publication.
The invalid-run test passes a deliberately different run record under the
fixture's existing lease so it exercises the extractor's rejection.

The CLI crash tests share process termination and wait for child release.
The large threshold and top-k probes use one benchmark entry point. This
batch removed nine Rust lines. Formatting, strict workspace Clippy and 65
selected tests passed on macOS ARM64.

Paired runs of the extraction example used synthetic single-end and paired
archives with three seeded historical generations each. Both builds
produced the same three FASTQ digests, reused the selected generation, and
left the seeds intact. Source observation returned the same read set.
Both builds refused a same-size change to the initial archive and released
their resource reservations.

## Share transfer and compute-wait fixtures

The two loopback origins use one partial-request driver. It verifies that
connections and request lines alone do not count as a completed request.
Download mutation before response headers and cancellation after a partial
body share a paused-transfer fixture. Each still checks its own durable job
state and artifact outcome. Concurrent references and downloads use the
same subprocess guard and collect output in temporary files. Both
correlation compute-wait cases assert that only the external claim remains,
then cancel and retry.

Payload verification uses a typed probe for its borrowed directory authority.
It uses the existing time interval for periodic checks and rechecks paths
when called forcibly or after a successful read. The replacement fixture
exercises both checks with an already successful periodic probe. Catalog
fences continue to recognize an equivalent owner and check independent
scopes separately.

Formatting, strict workspace Clippy and 38 focused tests passed, including
exact scientific output replay. CLI integration-test duplication is now
527 of 16,398 normalized lines, or 3.2% in six-line windows. The typed probe
and additional replacement case brought the net batch change to 21 added
Rust lines.

## Share ingest HTTP fixtures and isolate reference builds

Download transfer, origin validation, ENA retry, and SRA descriptor tests
share three loopback operations for binding, reading a complete request,
and writing response headers. Header and query assertions, response bodies,
checkpoint ordering, and cancellation stay in the individual fixtures.
The consolidation removed 59 Rust lines.

Four reference-build tests passed in isolation and failed in both the
earlier and revised parallel ingest runs. The publication tests charge the
whole process's resident memory, which can include allocations from unrelated
fixtures in the same executable. The five cases that build references now
run in fresh child processes with the original assertions and resource
limits. The isolation added 51 Rust lines.

Formatting and strict workspace Clippy passed. The parallel ingest run
passed 190 tests, with the manual archive calibration probe ignored by
default. Both output identity tests passed, including the exact tiny
pipeline replay.

## Reuse catalog and capacity checks across CLI fixtures

The CLI fixtures share the existing lookups for current generation paths
and run state, and one assertion reports any reservations left in an
already open pool. Configuration setup uses the shared writer for the test
file and catalog. The retention fixture creates its sample through
`TestProject`, and retention and SRA fixtures use the same read registration.

The workspace is 46 Rust lines smaller. Repeated six-line windows in the
CLI tests fell from 463 of 16,206 normalized lines to 437 of 16,135,
or 2.7% after rounding.

Formatting, strict linting of the RNAA targets, and all 187 selected CLI
integration tests passed on macOS ARM64.

## Share HTTP responses and download retry fixtures

The failed download and FASTQ retention tests use the shared loopback
origin. The failed download test checks the ordered GET and HEAD requests
and closes the origin before checking offline reuse. The origin responds
with 304 when the conditional request carries its current ETag. The
concurrent ownership and interrupted transfer cases share a one-request
origin while keeping their separate pause points and catalog assertions.

The job ownership tests also use the existing command and raw FASTQ
registration helpers. Sharing response headers across these cases and the
dependency recovery fixture removed 110 Rust lines.

Formatting, strict workspace Clippy, and all 82 focused CLI integration
tests passed, including conditional origin validation, recovery after
interruption, and exact scientific output replay.

## Share the typed-model and publication test fixtures

Likelihood-ratio, typed-factor, survey, and current-export tests use the
same eight-sample age fixture. The callers specify their treatment labels,
changed covariates, or extra notes. Export and survey share an assertion
that requires a 64-character hexadecimal digest. The generation failure
tests share the check that the in-memory seal and its disk file are both
absent after refusal. The retention fixtures share the command that
preprocesses and prunes both read sets.

Normalization and DE enter the owned stage through the same interrupted
work recovery and launch method. Their validation and output remain tied
to the invoking command. Overall the batch removed 24 Rust lines. The
six-line audit over 89 CLI test files fell from 437 of 16,041 normalized
lines to 396 of 16,016, or 2.5%.

Formatting, strict workspace Clippy, 46 CLI integration tests, and eight
generation publication tests passed. The integration suite included the
exact tiny-pipeline scientific output replay.

## Share import oracle comparisons and ingest fixtures

The single-run, pooled-technical-run, and public yeast import tests use
the same comparison for external count and length-factor tables. The
comparison checks all gene and sample dimensions before checking values.
The single-run tests also use it for completed offsets and normalized
counts. The R fixtures, numerical tolerances, and optional diagnostic
tables are preserved.

The FASTQ publication test shares its paired staging and rollback
assertions across capacity refusal, cancellation, a changed source, and
incompatible mate IDs. The QC parser and rejection test now use one
fasterp report with different gate thresholds. The batch removed 69
Rust lines.

Formatting, strict Clippy for the affected crates, and 18 focused tests
passed. A separate run with diagnostic export enabled matched all four
public yeast import tables against the external fixtures.

## Share FASTQ and resource fixtures across ingest tests

The streaming and quantification tests use one fixture for writing one or
two mates with their catalog roles. The ingest tests share resource pool
configuration and reservation ownership setup, while each test specifies its
capacity, timeout, and owner. Reference planning also uses the shared gzip
fixture.

The late-growth quantification test now releases its competing claim when
the admission loop reports that the reader is waiting for CPU. It requires
that event and still checks that the open decoder delivers the original
records and the reader regains its CPU slot.

The batch removed 72 Rust lines. Formatting, strict workspace Clippy,
190 ingest unit tests, 27 storage resource tests, and both CLI
output-identity tests passed. The archive lookup calibration remains opt-in.

## Share scientific snapshots and result fixtures

The migration tests share a snapshot of committed registries, inventories,
scientific requests, active generation heads, and the original seal bytes.
The retained-input, fresh-input, SRA, and analysis tests use one check for
the expected checksums and independent, read-only ownership of project
files and shared blobs. The recovery tests use a common origin request
counter. Shared-store tests reuse project and lease setup while keeping
the reservation limits and publication paths specific to each case.

The batch removed 51 Rust lines. Formatting, strict Clippy for the two
affected crates, 39 CLI integration tests, and 14 storage unit tests
passed. The CLI run reproduced the exact tiny-pipeline scientific outputs.

## Isolate the tight-pool index reuse test

The workspace run evicted the idle index while the 160 MiB fixture was
admitting its next FASTQ scan. The allowance included resident pages from
other fixtures running in the same test process. The test now uses the
same subprocess helper as reference preparation, so the RSS reading covers
the workload under test. It still requires one successful index load, two
identical abundance files, and an empty pool after eviction.

The complete macOS ARM64 rerun passed formatting, strict workspace Clippy,
and 1,134 workspace tests. The 23 scientific-reference tests, the exact tiny
pipeline and the public yeast fixture passed. The archive lookup calibration
is opt-in and was skipped by the default Rust suite. The two debug
`micro-ci` counter gates, workflow syntax check, 21 packaging tests, and two
benchmark driver tests also passed.
[Local worktree verification](../../bench/baselines/2026-11-26-worktree-qualification.json)

## Build index fixtures directly for external count declarations

The external declaration test builds two valid indices directly. It still
checks target names and lengths, malformed abundance inputs, reference
changes, and a reference mutation during a batch. The fixture no longer
runs reference publication, whose process-wide memory readings could
include allocations from unrelated tests in the same binary.

The macOS ARM64 rerun after the correlation handoff and mincorr test
updates passed formatting, strict workspace Clippy, and 1,138 workspace
tests. These include 23 scientific-reference tests, the exact tiny-pipeline
replay, and the public yeast read test. The default run skipped the opt-in
archive lookup calibration.

## Verify the accumulated reservation and cache changes

The macOS ARM64 workspace snapshot passed formatting, strict workspace
Clippy, and 1,136 tests. These include the 23 scientific-reference tests,
exact tiny-pipeline replay, and the public yeast read test. The default test
command skipped the opt-in archive calibration, which passed separately
on all seven fixtures. The 21 packaging tests passed with Python 3.14.
`cargo tree` confirmed that `rnaa-analysis` builds without a database
dependency. A Rust syntax-tree audit found zero production functions above
120 lines in workspace crates and one 125-line function in the benchmark
driver.

This integrated run covered the worktree through the paired quantification
disk-credit change. The retained-view report allowance was corrected after
this snapshot and had its own focused verification and scaled calibration.
[Integrated verification and follow-up](../../bench/baselines/2026-11-26-integrated-retained-validation.json)

## Share correlation design and module admission fixtures

The correlation design tests reuse one model fixture across design engines
and memory limits. Residualization input tests share the condition formula
and metadata schema. Module admission tests share the default settings and
keep each parameter override and expected error explicit. The cases still
cover budget limits, cancellation, changed inputs, and rejection before
output publication.

The batch removed 106 Rust lines from three test files. Formatting and
all 27 focused tests passed. On macOS ARM64 the run took 50.53 seconds,
including 9.29 seconds reported by Cargo for compilation and 0.48 seconds
reported by the three test harnesses. System logs recorded Gatekeeper scans
for the new executables before the harnesses ran.

## Share generation selection, retained-view and worker ownership fixtures

Generation tests share request-bound DE leases and compare the full selected
head at the original group and subject. Retained-view tests share the checks
for private file bytes and inodes and for live blob ownership during
collection. Worker-crash fixtures check reservation and lock ownership with
the same helpers. Correlation admission checks still assert the expected
failure category and the absence of output for each case.

The batch removed 67 Rust lines. All 103 selected tests passed on macOS
ARM64. The grouped run took 60 seconds, including seven seconds of
compilation. The CLI duplication check counted 374 of 16,029 normalized
lines in repeated six-line windows, or 2.3%.

## Share native count and read fixtures

The strict native export test uses the same eight-run, 100-transcript FASTQ
fixture as the HDF5-only workflow test. It still checks a current export,
rejection after a fragment length change, and rejection when the selected
quantification generation has no lineage. The native and supplied-count
fixtures read a common count table. Reference and restart tests share
registration of single-end reads.

The batch removed 95 Rust lines. Formatting and all 25 selected CLI tests
passed on macOS ARM64, including the exact 45-table scientific replay.

## Share storage crash workers and recovery assertions

Storage tests launch their named child workers through the same readiness
and diagnostic capture code. The parents still check the reported boundary
or durable identifier before killing the worker. Publication recovery
shares checks for the selected generation, registered paths, payload bytes,
checksums, attempts, and completion events. Input-binding tests share
request-bound leases and authenticated pruning setup.

Formatting and 105 focused storage tests passed on macOS ARM64. They
include all four publication boundaries for five producer stages, cleanup
and retention handoffs, and the isolated retained-view and shared-copy
crash cases. The batch removed 73 Rust lines.

## Share recovery projects, HTTP assertions and input cleanup

Local and remote recovery tests share project setup. The fixture generates
the reads once and calculates a publisher checksum only for an origin that
supplies one. Tests count complete HTTP requests through the origin and
report recent events and attempts when the count differs. File cleanup
tests share the preview, trash and purge command setup and retain their
checks for verified heads, active files and retained input evidence.

The batch removed 42 Rust lines. All 56 selected CLI integration tests
passed, with 2.76 seconds of compilation and 46.36 seconds in the test
harness on macOS ARM64. The CLI duplication scan found 348 of 15,951
normalized lines in repeated six-line windows, or 2.2%.

## Share cohort, analysis and export fixtures

Native analysis, cohort, historical reuse and export tests share the
normalized top-k correlation setup and the workflow matrix location.
Tests that publish a narrower initial cohort share the catalog setup.
The metadata tests use the same age values for inputs and assertions
while exercising row reorder and decimal formatting. The export mutation
uses the matrix fixture writer to change one expression value. The exact
pipeline maps export paths to run IDs with a single generation query.

All 45 targeted CLI tests passed, including failed publication, historic
reuse, strict export, and the exact 45-table scientific replay. Compilation
took 2.87 seconds and the harness ran for 39.15 seconds on macOS ARM64.
The batch removed 158 Rust lines. The CLI duplication scan found 292 of
15,808 normalized lines in repeated six-line windows, or 1.8%.

## Share resource admission worker checks

The CLI admission fixtures share measured command construction, waiting
for named phases, and failed worker diagnostics. A single claim assertion
checks both the reservation record and the CPU and memory totals. The
cancellation check also confirms that the external claim persists through
worker exit. Source and catalog mutation cases retain their separate
changes and typed failure checks. The shared test deadlines are 20 seconds
to observe a capacity wait and 30 seconds for the worker to exit.

All 32 selected tests passed, covering normalization, correlation,
annotations, enrichment, export, download, references, and quantification.
Compilation took 2.66 seconds and the harness ran for 23.64 seconds on
macOS ARM64. The batch removed 129 Rust lines. CLI duplication remains
under the 5% target at 292 of 15,697 normalized lines, or 1.9%.

## Share ingest generation and payload checks

The ingest fixtures share selected-generation assertions, index metrics
and the default four-run quantification setup. Retention tests capture
registered output files once and compare their bytes after failed
replacement, pruning, and recovery. Preprocessing cancellation and retry
use the shared capacity wait and worker diagnostics.

All 67 targeted tests passed, including one-pass reader cases, restart
and index digest checks, prevention of publication after failed download,
and retained-input proofs. Compilation took 2.86 seconds and the harness
ran for 32.65 seconds on macOS ARM64. The batch removed 153 Rust lines.
The CLI duplication scan found 271 of 15,555 normalized lines in repeated
six-line windows, or 1.7%.

## Share resource and recovery fixtures

Single and bundled resource tests share temporary pool setup. Single
reservation tests use the pool's local directory as the fixture project
root. Shared-store and gene selection tests reuse their file and directory
setup. CLI recovery tests share checksum calculation, read mutations, and
checks for generation history and payload validity.

Formatting and 116 focused tests passed on macOS ARM64, including all 23
scientific reference cases and the exact replay of 45 output tables. All 19
single-pool tests passed again after simplifying the reservation helper.
The workspace build configuration reused the dependency cache. Cargo
reported 17.57 seconds for the initial build and 4.79 seconds for the
storage test rebuild. The batch removed 52 Rust lines, all from test code
and fixtures. The CLI duplication scan found 271 of 15,553 normalized
lines in repeated six-line windows, or 1.7%.

## Share reference, artifact, and crash-worker fixtures

Reference selection and generation recovery tests use the same reference
bundle fixture and enumerate its typed payload roles. Storage tests share
witnessed file creation. The catalog counter, interrupted restore, late
process-group writer, and guardian tests use the existing test command
launcher. The batch removed 49 Rust lines from tests and fixtures.

Formatting and 136 focused tests passed on macOS ARM64, including 119
storage tests and 17 CLI tests. The scientific replay matched all 45
tables exactly. The CLI duplication scan found 271 of 15,550 normalized
lines in repeated six-line windows, or 1.7%. The unused package-only
stages test executable took 86.5 MiB. It was removed after confirming
the workspace build has a newer executable for the same tests.

## Share configuration and HTTP response fixtures

CLI fixtures use a common helper for user edits to the configuration
file, and another helper for tests that also set the effective catalog
configuration. Shared-store setup configures the store on the project it
just created. HTTP tests build valid full and range responses from the
body and range bounds. Cases for malformed headers and truncated bodies
keep their explicit response definitions.

The batch removed 44 test and fixture lines. The cached build took 4.55
seconds. The CLI duplication scan found 271 of 15,497 normalized lines in
repeated six-line windows, or 1.7%. All 54 selected CLI tests passed in
50.98 seconds and all 19 HTTP tests passed in 3.14 seconds. The scientific
replay matched all 45 tables exactly.

## Share extractor and SRA test fixtures

Extractor source-observation cases share the setup for a configured tool.
Source-selection cases use the same lease helper and verify that a cache
miss preserves run state, generation head, and the absence of a binding.
SRA workflow cases share the assertions for retained count and extraction
heads. The batch removed 14 Rust lines from test files.

Formatting passed on macOS ARM64. Eight extractor tests passed in 3.14
seconds and five CLI tests passed in 11.90 seconds. The cached test build
took 3 minutes 17 seconds. The compiler processes waited while macOS
logged repeated notarization errors, and both eventually completed.

## Share HTTP origin and SRA recovery assertions

Download and recovery origins record complete requests in the listener's
shared log. Tests use the same log to count requests and include them in
failure diagnostics. Publisher checksums use one temporary-file helper.
Download history fixtures share their digest-cache query and use the
typed metrics reader. SRA tests share archive alias setup, low-resource
settings, and assertions for pruning and verified input bindings. The
pruning assertion requires the extraction to name at least one read file.

The batch removed 60 Rust lines. The CLI duplication scan found 241 of
15,438 normalized lines in repeated six-line windows, or 1.6%. The
cached CLI test build took 2.65 seconds. Formatting and 61 focused CLI
tests passed on macOS ARM64. The tests covered download history, worker
cancellation, dependency and QC recovery, and the SRA workflow.

## Use one worker for CLI trace boundaries

Admission, cancellation, and recovery tests use the same worker to record
stderr and signal ordered trace boundaries. The worker keeps the selected
log path for readiness failures and exit diagnostics. Tests can still
request debug tracing for a named subsystem. Existing readiness checkpoints
and explicit exit timeouts remain in use.

The batch removed 97 Rust lines from CLI tests. The duplication scan found
241 of 15,368 normalized lines in repeated six-line windows, or 1.6%. The
cached test build took 2.93 seconds. Formatting and 34 focused CLI tests
passed on macOS ARM64. The selected tests ran in 35.74 seconds and covered
two-step correlation admission, reference and SRA cancellation, interrupted
download recovery, and export refusing a changed matrix during admission.

## Wait for maintenance access before checking cleanup results

The 0.4.0 tagged coverage job failed at the assertion that cleanup returns
an error for a mismatched catalog payload index. The test log omitted the
returned report. Cleanup can return a busy report before it validates the
catalog, so the fixture now uses the existing bounded wait for maintenance
access. It requires the typed input-changed error for each of the three
catalog mutations and checks that the original payload and retirement state
survive. Tests of busy behavior still inspect the immediate response.
[Tagged coverage job](https://github.com/deminden/RNAA/actions/runs/46044528337/job/140660335624)

Formatting and all 19 generation cleanup tests passed on macOS ARM64. The
targeted build used 0.76 GB of Cargo output.

The mismatched-index case also takes a read pin before the first cleanup
attempt. It requires a busy report while the pin is held and the typed
input-changed error after release. Both paths preserve the original payload
and authorize no retirement. On macOS ARM64, Rust 1.99.0 compiled the storage
test binary with `-C instrument-coverage`. All 88 selected generation,
cleanup and shared-store tests passed with eight test threads. The run
produced 41 LLVM raw profiles. The instrumented build used 383 MiB and was
removed after verification. Formatting and strict storage Clippy passed.
The regression added four Rust test lines. Hosted coverage remains open.

## Compare planted modules by membership

The synthetic module test compares the exact partition of the planted
genes, ignoring noise genes and community label order. It retains the
tile-size replay. The NetworkX fixture retains its adjusted Rand threshold
because its partition differs slightly, and still checks modularity.
This removed six Rust lines. Formatting and all 42 analysis library tests
passed on macOS ARM64.

## Share publication crash fixtures across stages

Download, preprocessing, quantification, DE, and reference tests use one
routine to publish an initial result and recover after terminating a producer
at each of the four publication boundaries. Worker and parent fixtures use
the same stage preparation and completion rules. Per-stage assertions check
the selected head, complete registry, prior reader and progress state where
applicable. The consolidation removed one test line. All 57 generation tests
passed on macOS ARM64.

## Share archive extraction and recovery fixtures

The SRA CLI tests now capture quantification and extraction heads together
after a completed run. The ingest tests share setup for an already extracted
archive and verify that an alias binding identifies the selected download
in both extraction execution and source selection. The cases still check
single-end and paired-end reads, pruned inputs, cancellation, and recovery
from killed workers and unavailable tools.

The batch removed 18 Rust test lines. Formatting, strict Clippy for the
integration targets, and all 46 selected tests passed on macOS ARM64.

## Share download history and storage admission fixtures

The three download integration suites share the temporary project and its
loopback origin. History cases use one fixture to select, download and read
the resulting generation. The storage cases share setup for a full project
and use the measured worker's typed result for refusal and source-change
assertions. Existing checks still cover origin request counts, generation
identity, immutable seal bytes and reservation release.

The batch removed 11 Rust test lines. Formatting, strict Clippy for the
integration targets, and all 17 selected tests passed on macOS ARM64.

## Share publication wait and formula bound checks

DE and correlation publication tests share how they cancel an owned job,
rewrite a payload, or change the catalog during a blocked reservation.
Each stage keeps its own commit, rollback, output-permission, and resource
release assertions. Quantification, gene selection, and adjustment use the
same typed failure check.

Formula fixtures use one check for the reported and expanded native
matrices. It tests column counts, coefficient-name lengths, and matrix
bytes against the preflight estimates. The generated operator combinations
and long-label cases now check memory alongside their existing assertions.

The batch removed 12 Rust lines, including counts for test-only support
files. All 45 focused tests passed on macOS ARM64, including 23 independent
scientific references and exact replay of all 45 pipeline tables.
Formatting and strict Clippy passed for the affected crates.

## Measure coverage on the December 1 worktree

The local macOS ARM64 worktree passed workspace formatting and strict
Clippy across all targets and features. The coverage run used Rust 1.99.0,
LLVM 23.1.1 and cargo-llvm-cov 0.9.2 with the same workspace and feature
selection as the CI coverage job. It passed 1,146 tests across 15 targets
with four test threads. The two ignored tests are opt-in calibration
commands for reference source caching and archive lookup.

The storage unit tests included the catalog-index cleanup regression from
the tagged coverage failure. The run passed all 282 CLI integration tests,
the exact 45-table pipeline replay, and 23 independent scientific
reference tests. The source and fixture manifest matched before and
after the checks.

| Workspace crate | Covered lines | Instrumented lines | Line coverage |
| --- | ---: | ---: | ---: |
| rnaa | 14,242 | 15,315 | 92.99% |
| rnaa-analysis | 3,481 | 3,609 | 96.45% |
| rnaa-bench | 490 | 1,524 | 32.15% |
| rnaa-formats | 2,424 | 2,516 | 96.34% |
| rnaa-ingest | 14,894 | 16,129 | 92.34% |
| rnaa-runtime | 997 | 1,054 | 94.59% |
| rnaa-stages | 6,865 | 7,217 | 95.12% |
| rnaa-storage | 19,190 | 20,640 | 92.97% |

[Current workspace coverage evidence](../../bench/baselines/2026-12-01-current-workspace-coverage-macos-arm64.json)

## Share CLI outcome assertions and publication failure fixtures

The CLI tests use the shared command assertions when exit status is the
only command outcome they inspect. The shared-store tests install one
kind-specific registration trigger through a common fixture. Assertions
about the previous head, unchanged payloads, released capacity, and
recoverable shared owners still run while the trigger is active.

The batch removed 40 Rust lines. Thirty-one focused integration tests
passed, including the exact 45-table scientific replay. Strict Clippy
passed for the integration target. Seven superseded RNAA executables
totaling 1,001,381,856 bytes were removed from the local build directory.

## Reuse SRA and dependency recovery assertions

The archive, shared-store and dependency recovery cases share the catalog
assertions for retained generations, input bindings and seal bytes. The
archive cases also share the replacement quantification arguments and
the assertion that every resource reservation was released. The tests
still check HTTP request counts, selected heads, retained count proof,
and recovery after cancellation or worker death.

The batch removed 61 Rust test lines. CLI test duplication measured 0.8%
in six-line windows. All 44 focused integration tests passed on macOS
ARM64, including exact replay of all 45 scientific tables. Formatting and
strict Clippy for the integration target passed.

## Share temporary projects and measured CLI commands

The CLI fixtures share temporary project setup and extraction of the
configured project parts. Measured commands use the same path handling
and invocation helper. Recovery, publication and SRA tests share
stage-filtered job assertions, and look up a published generation's
attempt by its exact ID.

The batch removed 110 Rust test lines. The six-line duplication scan
found 90 repeated lines out of 15,115 normalized CLI test lines, or 0.6%.
All 282 CLI integration tests passed on macOS ARM64, including exact
replay of all 45 scientific tables. The suite took 243.63 seconds with
four test threads. Formatting and strict CLI Clippy passed.

## Share reservation and crash-recovery fixtures

Single and bundled resource reservations use one admission assertion. The
denied-reservation test exercises timeout and cancellation for both entry
points and compares the surviving reservation record after each attempt.
Interrupted generation collection, unpublished cleanup, and input-file
trash use the same maintenance acquisition fixture. Each worker retains
its actual lease or maintenance lock through the existing process handshake.

The batch removed 80 Rust test lines. All 121 focused storage tests passed
on macOS ARM64, including actual child process termination, partial
cleanup recovery, and single and bundled resource contention. Formatting
and strict storage Clippy passed.

## Reuse CLI setup, configuration edits, and waits

The CLI integration suite uses the existing temporary-project fixture for
download, cleanup, quantification, and restart cases. Configuration helpers
continue to distinguish user file edits from changes that also update the
effective catalog. CLI workers and storage recovery fixtures use the same
bounded wait for an observed value, with diagnostics evaluated on timeout.
The eight streaming-admission variants remain individually named tests.

The batch removed 37 Rust lines overall. All 94 storage generation tests
and 156 focused CLI integration tests passed on macOS ARM64, including
exact replay of all 45 scientific tables. Strict Clippy and formatting
passed. The focused CLI run took 117.40 seconds with four test threads.

## Share disk-pressure and shared-analysis fixtures

HTTP transfer, reference planning, preprocessing, and quantification tests
use the same disk-pressure reservation fixture. Each test still chooses
the competing CPU and memory claim and checks its own refusal, continuation,
or release boundary. Shared DE and correlation cases use one paired-project
fixture and check the consumer's notes in its own metadata.

Ingest uses the common publication-control allowance calculation for read
source descriptors. Both staged artifact copy paths share the same verified
reader and atomic publication routine. The batch removed 16 Rust lines
overall. On macOS ARM64, 45 focused ingest unit tests, 19 storage unit tests,
23 extraction integration tests, and 40 CLI tests passed, including exact
replay of the 45 scientific tables. The 13 shared-analysis and correlation
cases also passed after the final fixture consolidation. Formatting and
strict Clippy for the touched targets passed.

Cargo fingerprints identified 18 superseded local executables built with
the removed HTTP compression features. Removing those files freed
1,588,875,320 bytes of executable storage.

## Reuse correlation admission and reference planning fixtures

The correlation tests share TSV column expansion, generation counts, and
planned-memory assertions. The model test still counts every generation,
and the metadata test still counts correlation generations. The reference
tests share the large input and resource pool setup. They check for sort
files without collecting a list of paths.

The batch removed four Rust test lines. All 42 analysis unit tests and 16
focused CLI integration tests passed on macOS ARM64, including exact
replay of the 45 scientific tables. Strict CLI integration Clippy and
formatting passed. Removing two superseded debug executables reclaimed
262,261,584 bytes. [Dependency changes](../../validation/dependencies/README.md)

## Share restart assertions and recovery setup

The four whole-command restart cases share checks for the original
attempt, replacement count, HTTP requests, preserved count bytes, live
peer ownership, and released capacity. Successful restarts also check
the replacement's claim order and the quantification outcome. Failed
and cancelled restarts check that no attempt remains active for the run.

QC and dependency recovery share project setup for sources with and
without publisher checksums. The CLI tests share the fixture operation
that makes a sealed payload writable and overwrites it. The concurrent
history case uses scoped worker threads and a start barrier.

The batch removed 55 Rust test lines. All 127 selected CLI integration
tests passed on macOS ARM64, including exact replay of all 45 scientific
tables. The test run took 118.20 seconds with four test threads. Formatting
and strict CLI integration Clippy passed.

## Share the typed design test fixture

Four design tests now prepare models through one fixture that owns the
sample IDs, rows, headers, and metadata schema. Cases still supply their own
formulas and DE contrasts, including the shortened samples for replication
and rank refusal. The batch removed 68 Rust test lines.

All 43 focused checks passed on macOS ARM64. They covered 12 model unit
tests, 23 scientific reference tests, and eight CLI tests including exact
replay of all 45 scientific tables. Formatting and strict analysis Clippy
passed.

## Verify the combined development worktree

The macOS ARM64 workspace passed formatting, strict Clippy for all targets
and features, and 1,151 tests with four test threads. Two calibration tests
remain ignored by default. The run included all 282 CLI integration tests,
23 scientific reference tests, and exact replay of 45 scientific tables.

The first run saw a CLI child exit silently during the module-admission
fixture's reference setup, while a benchmark build was replacing the debug
CLI. Fixture failures now print the child exit status. The workspace passed
when tested without the overlapping build. The diagnostic added one Rust
test line.

Both local `micro-ci` gates passed with the debug build. Quantification
decoded each of the 12 FASTQ files once, hashed one input-sized volume,
and wrote no temporary FASTQ bytes. DE wrote zero private HDF5 copy bytes
and recorded four periodic ownership queries within its budget of 52.
The syntax audit covered 3,146 functions in 371 production source files
and found no functions over 120 lines, argument-count allowances, or uses
of closure-based cancellation fence constructors in that scope.

Local cleanup removed 47 superseded executables and 3,822 older Rust
codegen objects, reclaiming 5.23 GiB. The retained CLI and benchmark
executables still start. The target directory occupies 13 GiB.

## Share correlation admission and preprocessing pressure fixtures

Gene selection and adjustment tests start a correlation worker through the
same job and memory reservation fixture. Both use a typed job fence and
keep their existing wait, cancellation, input-change and publication checks.
The preprocessing growth test shares setup across eight cases, covering
memory held throughout, memory released during resizing and CPU contention.

The batch removed 32 Rust lines. All 42 selected tests passed on macOS ARM64,
including seven admission and preprocessing tests and 35 format tests.
Formatting, strict Clippy for the CLI and ingest targets, and the diff
whitespace check passed. The locked dependency graph contains one
`hdf5-pure` 0.48.0 package used by both RNAA and Kallistors 0.6.3.

## Audit duplicated Rust blocks across the workspace

The December 1 scan used `scripts/duplication.py` on `eefa547` and the
development worktree. The six-line metric counts each line covered by a
repeated block after trimming whitespace and omitting comments, imports,
and standalone delimiters.

| Scope | `eefa547` | Current |
| --- | ---: | ---: |
| Rust files under `crates` | 11,191 of 113,478 (9.9%) | 728 of 107,360 (0.7%) |
| Crate `src` trees, including inline tests | 5,195 of 83,435 (6.2%) | 476 of 87,267 (0.5%) |
| Crate `tests` trees | 5,603 of 29,425 (19.0%) | 118 of 19,745 (0.6%) |
| CLI `tests` tree | 4,387 of 21,129 (20.8%) | 90 of 15,071 (0.6%) |

The CLI tests are below the plan's 5% threshold. Across all 597 current
Rust files in `crates` and `bench`, 728 of 108,988 normalized lines occur in
repeated six-line windows. The 12-line scan found zero current matches,
down from 2,472 baseline lines in `crates`. A secondary 12-line scan that
also normalized string and numeric literals marked 267 current lines (0.25%).
Those matches concentrated in fixture setup, test data, and declarative
lists. The high-frequency exact matches included test fixture destructuring
and platform-specific file-operation setup.

Denis Demin accepted the measured reduction and duplication results as
completing the code reduction work for this approach. The workspace
contained 142,969 Rust lines, 201 fewer than at `eefa547`.
