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

The initial rollout throttled the catalog probe while the stage signatures
still took callbacks. `rnaa-runtime::Fence`, re-exported by `rnaa-storage`, now
carries the retained catalog probe across native DE, tx2gene and abundance
decoding. Parallel import workers share one timed probe. The reader checks
ownership by time on I/O chunks. Tight loops consult the clock every 256 calls
and also see in-process invalidation at the next check. A forced probe failure
expires any cached success. DE forces a probe before finishing its matrix
writers, sealing the generation and committing it.

Download, preprocessing, and reference publication now use the owning fence
directly while measuring view metadata and verifying payload digests. A separate
path probe limits periodic directory identity checks to once per 50 ms and
rechecks them before accepting the result. Copy and publication boundaries keep
their location and ownership checks. All 11 focused tests passed, including
directory replacement after the last read poll, shared publication rollback,
and scientific output identity. Three fresh and three warm shared reference
preparations per build produced matching SHA-256 digests for all five payloads.
Fresh builds used 90–91 cancellation probes and 131–132 database ownership
queries in both builds. The fixture measures a typical small reference and the
counters have the same range across both builds.
[Benchmark results](../../bench/baselines/2026-11-23-payload-read-fences.json)

Download storage admission and traversal share the same deadline on the owning
fence. Ordinary capacity polls reuse the job's cached ownership probe. A grant
still forces a fresh ownership check. A timeout reports a typed resource refusal
with the configured limit and the last complete observation when available.
The storage gate tests verify the refusal after a complete scan and while
waiting for inspection capacity. They also verify cancellation, retry, and
preservation of historical generations. Across the fence, HTTP, SRA, and CLI
checks, all 38 focused tests passed, including large-import cancellation and
scientific output identity. The production callers now use typed fences for
cancellation. A fresh debug `micro-ci` DE run made eight periodic ownership
queries over 634 ms with a 50 ms interval and a budget of 34. The counter
gate passed.
[DE counter record](../../bench/baselines/2026-11-23-de-fence-gate.json)

The witnessed-byte reader now borrows the caller's fence directly. This
covers abundance and transcript mapping, metadata and correlation tables,
FASTQ copy, archive extraction, and admitted configuration reads. It
removes the boxed callback from the correlation TSV reader. JSON cache
decoding recovers the exact probe error, including one-shot errors that
would be lost by polling again. Admitted configuration and shared metadata
reads keep the catalog's existing probe cadence. Shared result copies force
an ownership check before publication. Shared blob verification, resumable
copies, and view materialization use the same typed reader. The copy loops
retain bounded location checks and the publication paths force current job
ownership. The reader's temporary callback adapter was removed.
Retained-view maintenance shares a fence across resource waits, planning,
copying, and durable handoffs. It forces a probe before updating project
receipts or finalizing shared owners. The CLI routes SIGINT and SIGTERM
through the maintenance fence.

Manifest capture, admitted-size capture, inspected capture, and digest
verification now take a fence. The same operation's fence covers the first
digest pass and any confirmation pass, including the initial check on a
cache hit. Callers whose catalog probes already throttle keep that cadence.
Generation sealing and commit now carry the stage fence through payload
inventory, input revalidation, and seal encoding. The generation still
checks its catalog ownership, including for callers without a stage fence.
Both checks are forced before replacing the seal and before catalog
publication. A cancellation during commit rehashing leaves the previous
head current and the sealed candidate available for a live retry.
Verification passed 86 focused storage tests and five CLI integration tests,
including exact yeast assignments, historical reuse, and shared publication
rollback. Formatting and strict Clippy passed for the affected packages.

Historical generation checks now poll a fence while waiting for read pins,
reading admitted seal documents, traversing payloads, and authenticating
bound inputs. Reattachment forces job ownership and caller cancellation
checks immediately before its catalog transaction. The cancellation
regression checks the current head and artifact registry, then retries
selection with a live caller. Analysis, owned ingest reuse, reference
selection, retained-view migration, and export feed their fences into these
checks.
Verification passed 35 focused storage tests and 10 CLI integration tests
covering historical analysis, reference and download reuse, retained
inputs, export, and exact yeast assignments. Formatting and strict
Clippy passed for the affected packages.

Scratch maintenance shares a fence across capacity waits, journal
inspection, payload hashing, and recovery. It forces a check before each
journal replacement, directory handoff, and owned unlink. Cancellation
before purge preserves the payload and leaves a durable intent for the next
cleanup. Shared-store digest verification uses a fence and still validates
location authority throughout hashing. Both raw manifest digest adapters
were removed. Verification passed 41 focused storage tests, two shared-view
integration tests, the scratch status CLI smoke check, formatting, and
strict Clippy for the affected packages.

JSON size measurement, hashing, and bounded encoding now use a fence.
The encoder returns the original probe error even when serde wraps a failed
write. Atomic file publication forces a fresh probe after syncing the staged
file and before replacement. The regression tests interrupt a large encoding
and a synced replacement, and verify that the destination and existing
hardlinks keep their original bytes. Guarded subprocess startup and output
supervision use the same fence as the JSON launch envelope.
Verification passed 63 focused tests, including guarded subprocess
cancellation, retained-view migration, exact yeast assignments, and the
committed scientific digests from the tiny pipeline. Formatting and strict
workspace Clippy also passed.

Export now passes one fence through table conversion, survey validation,
manifest encoding, and directory publication. Text and provenance outputs
authenticate the bytes consumed by the shared artifact reader. Native
projections use their authenticated HDF5 readers. The separate source
digests around each conversion were removed. Survey TSV reads poll during
large records, and the final rename forces a fresh caller probe and
transactional ownership check. Bounded export JSON retains its final
newline. Regression tests cover cancellation within a large survey record
and before the final rename.
Verification passed 18 export unit tests, 20 CLI integration tests, and the
shared output-budget test. The publication, survey, and exact scientific
output checks passed again after adding the probe inside the transaction.
Formatting and strict Clippy passed for the affected packages.

Single and bundled capacity waits now take a fence directly. They force a
probe after a grant and before reporting a timeout. A cancellation after
admission drops the new guards, including every guard in a bundle. Admission
errors still carry their resource context and retain the explicit
cancellation condition. HTTP admission shares the transfer deadline, and
active-storage inspection shares its cumulative wait deadline. Shared
result inspection runs its pressure-relief hook on denied admission.
Verification passed 42 focused storage tests, 11 ingest tests, and seven
CLI integration tests. The CLI checks cover cancellation during capacity
waits, the cumulative storage deadline, concurrent shared analysis, and
the committed scientific digests. Formatting and strict workspace Clippy
passed.

The test with 250,000 abundance rows cancels the owned DE lease after
4,096 records, requires the typed cancellation error and checks that it is
observed within 256 further rows and 200 ms. The quantification reader fixtures
use `Fence::never()`. Mapping tests inject cancellation or byte changes through
a zero-interval fence and assert the parser outcome.
See [ADR 0008](../../docs/adr/0008-de-cancellation-fence.md) for Rust callers.

Interleaved release benchmarks on the Apple M5 used two threads and the
default 50 ms interval. Tests were running during the first three comparisons.

| dataset | calls into the catalog cancellation check | SQLite ownership queries | import wall time |
| --- | ---: | ---: | ---: |
| `micro-ci`, five trials per build | 8,014 → 1,395 | 100 → 109 | 8.79 → 5.79 ms |
| `matrix-ci`, five trials per build | 120,831 → 2,096 | 143 → 146 | 34.17 → 32.23 ms |
| `matrix-48`, three trials per build | 2,561,975 → 9,327 | 261 → 267 | 718 → 762 ms |
| `matrix-48` after tests, five trials per build | 2,562,248 → 9,670 | 232 → 233 | 322 → 315 ms |

In the final comparison, median DE wall time was 1.795 s before and 1.777 s
after. CPU time was 2.275 s before and 2.276 s after. The call reduction
measures work handled inside the fence. SQLite queries also include forced
publication and transaction checks. [Raw timings and counters](../../bench/baselines/2026-11-20-de-fence.json)

Tests changed: `replacing_the_named_catalog_cannot_keep_an_old_connection_authorized`
uses `check_job_now()` for the external catalog replacement it simulates (the
property is that the next real probe rejects it).

`JobIdentity::check` now uses SQLite's prepared statement cache. Casts preserve
the bound text and integer types and prevent STAT4 from recompiling a statement
when the cache clears its bindings. On the bundled SQLite build the direct
cached query recompiled 1,999 times in 2,000 executions. The typed query had
zero recompiles and kept the two indexed seeks. Seven interleaved release
trials over 50,000 probes each gave a median of 307 ms with fresh prepares
and 20 ms with the typed cached query. Each trial exercised both live and
expired leases on one retained connection. The timing covers the query path.
[Raw results](../../bench/baselines/2026-11-20-job-query.json)

Native quantification and preprocessing now hand the same fence to FASTQ
planning, normalization and source revalidation. FASTQ validation for
download, extraction and recovery also uses the typed plan. Removing
`ScanControl` moves periodic checks into `Fence`. The reader polls every
64 KiB while consuming a long line and during source hashing. Quantification
checks its fence as the mapper consumes buffered input and while encoding
abundance HDF5. Quantification, preprocessing and download force ownership
checks at the seal and commit boundaries.

The staging mutation and cancellation fixtures now react to the creation of
private staging files. They check cleanup and the byte-limit error instead of
counting callback invocations. Added cases cover cancellation during one
1 MiB FASTQ line and while the mapping reader has buffered data. The existing
native readers and the fixture from the previous HDF5 library release passed.
See [ADR 0009](../../docs/adr/0009-fastq-cancellation-fence.md) for Rust callers.

Five interleaved release trials per build on the Apple M5 used four CPU
threads and the default 50 ms interval. Both workloads reproduced all six
abundance digests across trials. The quantification-only timing below is from
a repeat after the workspace tests finished. Tests were still running during
the preprocessing comparison.

| dataset and workload | catalog cancellation calls | SQLite ownership queries | CPU time | wall time |
| --- | ---: | ---: | ---: | ---: |
| `micro`, quantification | 18,253 → 1,505 | 467 → 505 | 3.106 → 3.014 s | 1.259 → 1.167 s |
| `micro-ci`, preprocessing and quantification | 7,408 → 4,020 | 875 → 892 | 1.432 → 1.383 s | 7.190 → 6.105 s |

SQLite query totals include ownership checks at publication. FASTQ decode
counts stayed at 24 and 48, respectively.
[Raw timings and counters](../../bench/baselines/2026-11-20-fastq-fence.json)

Native matrix readers and writers now use the shared fence in place of
`Checkpoints`. Selection, adjustment and correlation network computation
use one fence from admission through writing. The export execution uses one
fence for all projections. Short rows use sampled checks, large numerical
and UTF-8 windows poll by time, and the writer probes ownership before its
HDF5 commit. Selection, adjustment and correlation force the probe before
file replacement. Owned correlation also rechecks before sealing and
committing the generation. Other stage callbacks still need migration.

Matrix regression coverage includes interrupted reads inside long row IDs and
biotype strings, poisoned writers, and a forced writer probe after a cached
success. Cancellation fixtures check the returned error and, for tile output,
that the interrupted result cannot open as a complete matrix. The retained
0.47 fixtures check exact values and UTF-8 labels.
See [ADR 0010](../../docs/adr/0010-native-matrix-cancellation-fence.md) for Rust callers.

Five interleaved release trials per build used an Apple M5 with four CPU
threads and the default 50 ms probe interval. The three sealed HDF5 file
digests and both TSV export digests matched across all trials for each
dataset. Median wall and CPU times stayed close to baseline. SQLite counts
include the forced checks before publication.

| dataset and workload | catalog cancellation calls | SQLite ownership queries | CPU time | wall time |
| --- | ---: | ---: | ---: | ---: |
| `matrix-ci`, dense correlation | 14,766 → 1,838 | 134 → 147 | 0.165 → 0.165 s | 0.361 → 0.361 s |
| `matrix-ci`, correlation TSV export | 448 → 227 | 14 → 15 | 0.152 → 0.149 s | 0.197 → 0.193 s |
| `matrix-48`, dense correlation | 39,157 → 4,952 | 276 → 288 | 0.396 → 0.397 s | 0.616 → 0.614 s |
| `matrix-48`, correlation TSV export | 462 → 235 | 14 → 15 | 0.152 → 0.149 s | 0.191 → 0.189 s |

[Raw timings, counters and output digests](../../bench/baselines/2026-11-20-matrix-fence.json)

Native DE result tables and size factors use the fence for bounded column
reads, row decoding, long labels and HDF5 encoding. Quantification and result
tables share the same output adapter. It preserves the original cancellation
error across the encoder's I/O boundary and refuses further writes after a
failure from the fence. Numerical masks and the payload layout stay the same.
The regression stops the sink after a short write and checks the returned
error type. The long-label regression verifies that no canceled row is delivered.

The remaining cancellable format entry points now take the shared fence. This
includes abundance header inspection and text-matrix validation. The DE job
shares its fence from abundance admission through fitting and output. Manifest
hashes use the existing cache with checks between read chunks. DE and
correlation force ownership checks at analysis manifest and descriptor
replacement. The staged manifest test cancels based on the staging file's
presence and checks preservation of the previous metadata.
See [ADR 0011](../../docs/adr/0011-numeric-table-cancellation-fence.md) for Rust callers.

Release trials on the Apple M5 used four CPU threads and the default 50 ms
interval. DE produced byte-identical result and size-factor HDF5 files, and
both TSV result projections matched. The first five `matrix-48` trials ran
alongside a separate CPU-heavy workload. In that comparison the DE wall
median rose from 1.531 to 1.773 s. Six more interleaved trials on each build
restored the same seeded project before every run. The table uses that repeat
for `matrix-48` and the five fresh-project trials for `matrix-ci`.

| dataset and workload | catalog cancellation calls | SQLite ownership queries | CPU time | wall time |
| --- | ---: | ---: | ---: | ---: |
| `matrix-ci`, DE | 2,208 → 1,705 | 112 → 122 | 0.215 → 0.214 s | 0.324 → 0.325 s |
| `matrix-ci`, DE TSV export | 124 → 124 | 13 → 13 | 0.038 → 0.037 s | 0.077 → 0.077 s |
| `matrix-48`, DE repeat | 10,344 → 5,574 | 230 → 238 | 2.323 → 2.355 s | 1.488 → 1.499 s |
| `matrix-48`, DE TSV export repeat | 349 → 349 | 15 → 15 | 0.121 → 0.120 s | 0.163 → 0.163 s |

[Raw timings, counters and output digests](../../bench/baselines/2026-11-20-numeric-table-fence.json)

HTTP transfer, prefix hashing and origin validation now use the ownership
fence. The transfer still checks its deadline independently of the probe
interval. Prefix hashing propagates a failed ownership probe before it can
enter the invalid-prefix recovery path. A fresh probe guards truncation and
checkpoint replacement and deletion during transfer. The writer lock protects
post-commit cache cleanup after the job lease finishes. Checkpoint JSON is
written once within its existing byte allowance. The download fence also
reaches FASTQ validation, and reference transfers and source copying share the
reference build's fence.

The prefix fixture now fails a single probe and checks the original error and
unchanged files. A second fixture revokes ownership after the server receives a
range request and before it returns a full replacement response. Both the
partial file and checkpoint remain intact. The existing tests still cover
crash recovery, stall deadlines and reservation handoffs.
See [ADR 0012](../../docs/adr/0012-http-transfer-cancellation-fence.md).

Reference planning also uses the build fence through FASTA and GTF decoding,
distinct k-mer counting, decoded FASTA staging, and annotation output. The
reference readers reuse the FASTQ reader's bounded line I/O. The reference
line test cancels partway through a 1 MiB record and verifies that the parser
has consumed at most 64 KiB and emitted no record.

Six interleaved release trials per build transferred the same 3,194,340-byte
FASTQ on loopback. Every published file reproduced its SHA-256. The resume
trials first interrupted the response halfway through and checked that the
retry requested exactly the verified remaining range.

| workload | catalog cancellation calls | SQLite ownership queries | CPU time | wall time |
| --- | ---: | ---: | ---: | ---: |
| Fresh transfer | 718 → 471 | 52 → 63 | 0.090 → 0.091 s | 0.312 → 0.309 s |
| Resumed transfer | 717 → 520 | 52 → 62 | 0.082 → 0.085 s | 0.247 → 0.270 s |

The resumed transfer took longer in this comparison. SQLite ownership counts
include the forced checks around checkpoint replacement. [Raw results](../../bench/baselines/2026-11-20-http-fence.json)

SRA extraction and cache selection share the owning job's fence. The adapter
adds its deadline to the same fence for resource waits, archive freezing,
native decoding, and final FASTQ validation. Fresh checks guard manifest
replacement and catalog publication. An admission test holds all CPU
capacity and verifies that the extraction deadline expires with no FASTQ
output, even when the cached ownership probe is still fresh.
See [ADR 0013](../../docs/adr/0013-sra-extraction-cancellation-fence.md).

The metadata resolver shares one fence through ENA retry backoff, SRA archive
lookup and response chunks, override processing, selector filtering, and
cohort publication. The resolver checks live ownership before committing a
cohort and replacing its samplesheet schema and manifest. View recovery also
checks ownership immediately before renaming the staged samplesheet. A test
revokes ownership after staging and verifies that the previous view remains
readable and the committed receipt can still be installed on recovery.

Correlation shares its command fence through native and TSV header inspection,
residualization planning and preparation, selection, adjustment, annotation,
and generation sealing. TSV and annotation scans poll by bounded input chunk.
Short row operations use sampled checks. The model input test cancels after
reading part of a long quoted field and verifies the read stopped within a
64 KiB block. Sidecar replacement forces ownership even when a recent probe
is cached. [ADR 0014](../../docs/adr/0014-correlation-preparation-fence.md)

Module enrichment uses the correlation fence through input admission, graph
construction and community detection, PCA, ranking, pathway testing, and
table encoding. Parallel graph workers can return a cancellation error during
tile processing. The six tables and manifest are staged under a shared byte
allowance that includes ranked enrichment scratch. The previous module files
remain intact if the fence fails after staging and before the first rename.
The correlation generation commits the complete owned output set.
See [ADR 0015](../../docs/adr/0015-module-enrichment-fence.md).

Three interleaved release trials per build ran the `corr-modules` scenario
with `topvar:1000` and residualization for `~ condition`. Both datasets
reproduced the SHA-256 digests of all 13 scientific outputs. The comparison
starts at the HTTP fence release build and covers correlation preparation
and module enrichment together.

| workload | catalog cancellation calls | SQLite ownership queries | CPU time | wall time |
| --- | ---: | ---: | ---: | ---: |
| `matrix-ci` | 12,902 → 1,541 | 167 → 178 | 0.287 → 0.295 s | 0.528 → 0.561 s |
| `matrix-48` | 16,057 → 4,557 | 307 → 322 | 0.668 → 0.685 s | 0.933 → 1.025 s |

SQLite ownership counts include the fresh probes before publication. Median
wall time increased in both workloads. [Raw trials and output digests](../../bench/baselines/2026-11-20-corr-module-fence.json)

Frozen normalization, DE, and correlation requests use the job's fence
through serialization, verification, reuse, and removal. A single streaming
write emits and fingerprints the pretty JSON within its admitted byte
allowance. Fresh ownership checks guard replacing and removing the private
request, installing retained metadata witnesses, and reattaching a generation.
An interrupted cache descriptor read returns the probe error. The codec
fixtures verify exact floating-point and descriptor round trips.
See [ADR 0016](../../docs/adr/0016-analysis-request-fence.md).

The sample metadata fence reaches shape inspection, biological sample
grouping, model planning and construction, producer verification, and
metadata reconstruction during shared reuse. The filtered and grouped
samplesheet writers check current ownership after staging. The grouped
samplesheet fixture checks exact output bytes and confirms a revoked owner
cannot replace an existing file even with a fresh cached probe.
See [ADR 0017](../../docs/adr/0017-sample-metadata-fence.md).

Download, extraction, trimming, and reference publication share the job's
fence across payload inspection, admission, and shared blob and view creation.
Path identity checks run on their own schedule. Blob installation, view
replacement, and copy cleanup check current ownership, then confirm file
identity before mutation. Cancellation before blob installation leaves the
copied prefix resumable. Cancellation before view replacement preserves the
producer file. Post-commit finalization uses the committed project record
under the publication lock. See [ADR 0018](../../docs/adr/0018-payload-publication-fence.md).

Index preflight, reference index inspection, and quantification admission now
receive the caller's `&Fence`. Index preflight uses the shared cadence for
small fields and scans transcript names in buffered ranges. Native loading
checks ownership before the engine call and checks the index witness after
the call. Cancellation while holding bundled claims releases both claims and
prevents the graph from becoming resident. Rust callers pass `&Fence` to
`QuantIndexPlan::inspect` and `QuantIndexGroup::preflight`.

The edge table passes and populated BH bins share the network fence. Empty
bins take the fixed-cost scan path. Download storage scans apply the owner's
fence and the storage deadline while observing the active roots. The timeout
keeps the last successful usage observation and the configured limit.

The two-thread release `micro-ci` run recorded 487 catalog ownership queries
for quantification, 112 for DE, and 141 for top-k correlation. These totals
include forced and transactional ownership checks. The tiny pipeline's
scientific digests matched, and the release quantification run still recorded
two FASTQ decode passes per input file. [Raw counters](../../bench/baselines/2026-11-20-stage-fence-micro-ci.json)

DE and correlation now use the caller's fence for artifact verification and
shared-view planning. View preparation reuses one payload capture to check
the admitted plan and prepare blob owners. The store still verifies each
producer output before replacing it with a shared view.

Three interleaved debug trial pairs per command restored the same seeded
`matrix-ci` project and used two threads and an empty shared store per trial.
Median calls into the catalog cancellation check fell from 1,497 to 1,437
for DE and from 1,956 to 1,908 for dense correlation. Median ownership
queries held at 240 and 251 respectively. The APFS digest cache already
served the redundant capture, so hash volume held steady. The recorded
HDF5 digests matched in every trial.
[Raw counters and digests](../../bench/baselines/2026-11-21-analysis-view-fence.json)

Seven publication unit tests and 15 integration tests passed, including
shared-result reuse, rollback, and the committed scientific output digests.
Formatting and strict Clippy for the CLI crate passed.

Quantification carries the owning fence through native run metadata, request
attachment, final capacity admission, producer-witness checks, and shared
blob preparation. The engine writes provisional run information to a private
file before RNAA publishes the complete JSON with a forced check. The
quantification, DE, and correlation planners pass their fences through the
payload inventory. A cancellation from the caller while quantification is
waiting for its publication allowance leaves the old head and producer files
in place. Producer digest mismatches and document-size refusals have typed
conditions. The reconciliation path uses one abundance witness for both
shared blob preparation and catalog registration.

Eleven focused publication tests and 14 CLI integration tests passed.
The debug `micro-ci` counter gate measured one decode per FASTQ, zero
temporary bytes and all six prior abundance digests. Formatting and strict
Clippy passed for the affected crates.
[Counter run](../../bench/baselines/2026-11-21-quant-publication-fence.json).

Shared-result lookup now carries the consumer's fence through producer-lock
waits, source inspection, phase changes, metadata reads, staged copies, and
final source verification. Quantification, DE, and correlation use the same
fence for these operations and for their local publication. JSON reader
cancellation keeps its typed condition. The copy forces a fresh check
immediately before replacement, including after a cached success during
transfer. Compact source-proof hashing streams the previous encoding and
reuses its digest format. Shared quantification carries the authenticated
source digests into the local manifest for verification at publication.

Nineteen targeted storage tests and 22 integration tests passed, including
cancellation during a producer wait, JSON parsing, and a staged replacement.
The scientific output-identity fixture matched its committed digests.

Shared-result producer claims and lookup now each have one entry point
taking the consumer's fence. The removed wrappers supplied separate
cancellation probes or no-op callbacks. Index eviction remains a separate
pressure-relief action. Lookup invokes it after memory admission is denied,
so immediate admission leaves an idle index available for another run.
The source-validation test now observes an actual refused claim and also
checks that immediate admission leaves the callback untouched.
Thirteen storage tests and 17 CLI integration tests passed, including the
producer waits, cancellation, shared-result reuse, and exact scientific
output identity. Formatting and strict Clippy passed. The changes removed
49 physical Rust lines.

The DE counter gate now measures periodic SQLite ownership queries separately
from the aggregate ownership counter. Forced publication and transactional
checks remain in the aggregate. The limit scales with elapsed command time
at the configured 50 ms interval and includes a fixed startup allowance.
The debug `micro-ci` run made six periodic queries with a budget of 38. The
larger `matrix-ci` run made eight with a budget of 58, and its five DE HDF5
digests matched the earlier run. The gate rejected an injected over-budget
result. The 250,000-row cancellation test and exact pipeline identity passed,
along with formatting and strict Clippy.
[Counter run](../../bench/baselines/2026-11-21-de-ownership-probe-budget.json).

Generation verification, publication planning, sealing and commit now borrow
the caller's fence and use the catalog's existing ownership throttle directly.
The delegated check passes forced probes to both sources. Seal encoding and
atomic file replacement share one fence, and catalog writes still check the
lease inside their transaction. Removing the zero-interval wrappers eliminates
their extra clock and lock work on each delegated check.

In `micro-ci` debug DE, periodic ownership queries were six before and seven
after, both within the elapsed-time budget of 38. Total ownership queries were
130 and 131. The rerun used 64 MiB of disk headroom in its temporary project
because free space fell below the default 1 GiB. The synthetic count and
scientific identity fixtures now use the same smaller headroom.
All 118 focused tests passed, including cancellation rollback, historical
generation reuse, and exact scientific output identity. Formatting and strict
Clippy passed for the affected packages.
[Counter comparison](../../bench/baselines/2026-11-21-generation-ownership-fence.json).

Managed job fences now share one serialized polling interval with direct
catalog probes. Fresh fences for the same lease reuse the latest successful
poll. Forced checks still reach SQLite, and publication transactions verify
their own ownership. Linux release DE went from 17 periodic queries to one
with this change alone.

On ext4 with subsecond change times, digest reads capture the kernel's
coarse realtime clock before opening or reading the file. Recent digests
can be cached once that clock is strictly newer than the file's change
time. Observations in the same tick still need the existing verification.
This cut release quantification index hashing from 900,642 bytes to zero
in five `micro-ci` runs and preserved every abundance digest.
[Linux kernel timestamp implementation](https://github.com/torvalds/linux/blob/v6.8/fs/inode.c#L2337-L2367)
[Linux counter results](../../bench/baselines/2026-11-23-linux-arm64-counter-gate.json)

Owned analysis and ingest stages now use a fence tied to the job lease. A
generation operation reuses the caller's authority when both handles refer
to the same lease and query session. Independent sources and transaction
contexts remain separate checks. The transaction regression cancels a job
inside an uncommitted write and observes the cancellation through the
combined fence. DE passes the same stage fence through publication admission.

With the same `micro-ci` debug setup and 64 MiB of temporary disk headroom,
DE cancellation probes fell from 737 to 436. SQLite ownership queries fell
from 131 to 125, including five periodic queries against a budget of 38.
The quantification counter gate also passed with one decode and one hash
pass per FASTQ. Forty-five focused tests passed, including cancellation,
historical reuse, final DE publication, and exact output identity. Formatting
and strict Clippy passed for the affected packages.
[Counter comparison](../../bench/baselines/2026-11-21-shared-stage-ownership-fence.json).

Download history verification, storage admission, transfers and publication
now share the owning attempt's fence. Extraction uses its fence through
storage admission, source verification and binding checks. Current-design
export uses the export fence for DE and correlation model preparation, sample
metadata serialization and source revalidation.

In debug runs with 64 MiB of headroom in temporary projects, cancellation
probes fell from 138 to 41 for a 3.2 MB loopback FASTQ and from 997 to 913
for `micro-ci` current-design export. SQLite ownership queries were 80 and
76 for download, and 48 and 50 for export. All 13 checked TSVs and the
downloaded FASTQ reproduced their SHA-256 digests. The download decoded and
hashed the FASTQ once in each run. Thirty-two focused CLI tests passed,
including SRA extraction, download history, export cancellation and exact
scientific output identity. Formatting and strict Clippy passed for the
affected packages.
[Counter comparison](../../bench/baselines/2026-11-21-export-download-stage-fence.json).

Shared blob preparation, view replacement, and shared-result lookup, copy,
and resume now use the caller's fence and catalog ownership together.
Analysis passes its stage fence through view publication. A shared source
still validates path authority and authenticated payload bytes. When the
caller and catalog handle share the same lease and query session, they
reuse a single ownership check. Independent authorities remain checked.

In debug `micro-ci` normalization with a shared store, cancellation probes
fell from 776 to 482 for fresh publication and from 1,089 to 605 for
cross-project reuse. SQLite ownership queries fell from 175 to 173 and
from 164 to 151. All four numerical HDF5 files matched their original
SHA-256 digests in both projects. The benchmark and recovery fixtures used
64 MiB of temporary disk headroom. Fifty-eight storage tests and 26 focused
CLI tests passed, including rollback, corruption refusal, and scientific
output identity.
[Counter comparison](../../bench/baselines/2026-11-21-shared-store-stage-fence.json).

## WP1.2 Hash each file once

Direct MD5 and SHA-256 helpers now share the bounded manifest reader and
digest cache. The reader checks the original size and identity through the
end of hashing. A cleanup preview checks the registered MD5 and computes
the cleanup SHA-256 in one pass. Custom references capture the gzip signature
with the checksum of the same file observation.

In a debug APFS `micro-ci` comparison, cleanup of a pair registered by MD5
hashed 1,418,559 FASTQ bytes, down from 2,837,118. Both previews approved the
same two files. Quantification and DE passed their existing counter gates,
and all six abundance digests matched. Focused tests passed for hash
mutation, cleanup, history, references, and scientific output identity.
[Checksum measurements](../../bench/baselines/2026-11-23-stable-file-checksums.json)

`manifest::digest_cache`: a process-wide cache keyed by path and algorithm,
validated by device, inode, length, mtime and ctime. The initial implementation
required that a file be unchanged for 50 ms before reading began (2 s for
whole-second observations). The APFS follow-up accepts a recent subsecond
observation once the read starts after its last change. Other filesystems keep
the existing margins because the timestamp representation can be finer than
the clock that stamps writes. An unwitnessed snapshot still confirms bytes
when the observation may share a change tick. The read checks both the open
descriptor and the named file before reusing the new digest.
[APFS timestamp granularity](https://developer.apple.com/library/archive/documentation/FileManagement/Conceptual/APFS_Guide/VolumeFormatComparison/VolumeFormatComparison.html),
[Linux multigrain timestamps](https://origin.kernel.org/doc/html/v6.17/filesystems/multigrain-ts.html).
`snapshot*`, `matches_file*`, `compute_sha256` and `compute_md5` use it;
`compute_md5`/`compute_sha256` are one generic function now. Explicit
verification reads with the digest cache disabled.

On Ubuntu ARM64, the digest-cache tests passed on ext4. The two cache tests
and the manifest corruption test also passed with their temporary files on
a 64 MiB FAT32 loopback volume. The volume reported zero fractional seconds
for mtime and ctime. The tests checked the reuse boundary, same-size rewrites
and inode replacement on artifact files.

Sequential witnessed readers reuse a matching cached digest for the opened
descriptor. They bound the bytes delivered to the parser and verify the
descriptor and named path again when parsing finishes. Cache misses and
explicit uncached reads authenticate the byte stream with SHA-256. A
regression checks reuse, explicit uncached reading, and rejection of a
same-size rewrite after the reader has opened the file.

Three interleaved debug trial pairs per command restored a seeded
`matrix-ci` project on APFS. Each trial used two threads and an empty
shared store. In DE, SHA-256 volume fell from 37,638,492 to 22,655,191
bytes and full-file digests from 178 to 98. Dense correlation went from
128,523,188 to 84,244,477 bytes and from 106 to 72 full-file digests.
The five DE and three correlation HDF5 digests matched in every trial.
[Raw counters and digests](../../bench/baselines/2026-11-21-witnessed-reader-digests.json)
Twenty focused unit tests and 16 CLI integration tests passed, including
the committed scientific output checks. Formatting and strict storage
Clippy passed.

Reference preparation now persists the selected index's settled identity and
SHA-256 in the project catalog. It restores the entry when the selected
generation, canonical path, digest and live file identity agree. The cache
write runs after reference publication. `lineage --verify` bypasses the
cache throughout verification, including dependency checks. Native workers
use the group index digest for the scientific request and seal that same
request at publication. See [ADR 0006](../../docs/adr/0006-verified-reference-index-digest.md).

HTTP transfers supply SHA-256 and, when available, MD5 from the same chunks.
A resumed transfer rebuilds both hash states during the existing prefix read.
The SHA-256 from the completed attempt binds the bytes read from disk before
download or reference publication. Resume checkpoint format is unchanged.

When a reference download is already in the transfer cache, one verified
read checks the publisher MD5 and gives planning its SHA-256 witness.
The two digests cover the same file observation. A subsequent change still
fails the checked copy. In three paired APFS debug trials of an 8 MiB cached
source with a cold digest cache, acquisition went from two full reads to one.
Both digests covered all input bytes and the accepted SHA-256 matched in
every trial. Median acquisition time was 141 ms before and 143 ms after.
All 48 focused tests passed, including exact macOS pipeline output identity.
[Reference cache measurements](../../bench/baselines/2026-11-23-reference-cache-digests.json)

| Apple M5 measurement | Before or cache cold | After or cache warm |
| --- | ---: | ---: |
| `micro-ci` quant-only, index bytes hashed | 450,321 | 0 |
| `micro-ci` quant-only, median wall time | 0.969 s | 1.403 s |
| `refs prepare`, 43,291,811-byte index, bytes hashed | 43,291,811 | 0 |
| `refs prepare`, same binary and index, median wall time | 41.4 ms | 25.7 ms |
| Loopback download, median total FASTQ digest bytes per input byte | 22 | 16 |
| Loopback download, MD5 bytes per input byte | 2 | 1 |

Quant-only wall times were collected during other work on the host. The
pseudoalignment phase itself was slower in the later runs. All six abundance
digests matched between versions. The larger reference check alternated cold
and warm cache entries with the same binary. The local HTTP comparison
published the same checksummed 3,194,340-byte payload in every trial.
Raw counters and timings are in `bench/baselines/2026-11-20-digest-cache.json`.

Fresh downloads verify the expected SHA-256 while copying into the
generation. FASTQ preflight, publication planning, sealing and commit use
known digests where available. Every file remains covered by the inventory.
Cancellation and same-size source changes leave any previous output intact.
[ADR 0021](../../docs/adr/0021-download-publication-digests.md)

Three interleaved loopback trials per release build downloaded the same
3,194,340-byte yeast FASTQ archive. All published bytes and catalog SHA-256
digests matched. The total bytes hashed per input byte fell from 19 to 10,
and MD5 still consumed one pass. Median wall times were 0.251 and 0.247
seconds. [Benchmark trials](../../bench/baselines/2026-11-20-download-publication-digests.json)

The follow-up combined FASTQ decoding and verified copying. The parser
validates the raw stream while it is copied to a private directory under the
publication claim. RNAA installs that directory only after it validates every
lane and compares every transfer digest. The copy preserves the original
encoding. Paired tests cover concatenated gzip, mixed line endings, missing
final newlines, incorrect mate IDs, the aggregate cap, same-size changes and
cancellation after staging begins.

Three interleaved release trials per build on the same loopback fixture
reduced hash volume from 10 to 8 bytes per input byte. Each build decoded
one FASTQ per trial and read one payload's worth of bytes for MD5. Published
bytes and catalog digests matched. Median wall time was 0.245 s before and
0.232 s after. [Benchmark trials](../../bench/baselines/2026-11-20-verified-fastq-copy.json)

On macOS and Linux, sealing now removes write permissions from private
payload files and publication checks them again. Permission changes use a
descriptor rooted in the generation directory. Writable hardlinks are
rejected, and existing read-only aliases keep their modes. The tests exercise
same-size tampering, a substituted directory, and hardlink isolation.
[ADR 0022](../../docs/adr/0022-readonly-generation-payloads.md)

Three interleaved release trials per build on the same loopback fixture
preserved all published bytes and SHA-256 digests. The new build left every
payload read-only, with eight hashed bytes per input byte on both builds.
Median wall times were 0.251 and 0.245 seconds.
[Benchmark trials](../../bench/baselines/2026-11-20-readonly-generation-payloads.json)

Fresh or changed files can still require separate reads under the timestamp
rules. Persisted entries cover selected indexes. The one-pass end-to-end
download target remains open.

Completed APFS snapshots are protected after moving out of the resumable
partial path. On a retry, the cache is hashed against the publisher's MD5
or checked against its saved origin version. A clone can carry its SHA-256
into the installed generation when the read-only source still has the same
cached identity and the clone remains unchanged. Other cases follow the
existing byte verification path.

Three interleaved debug trials per build on the same Mac completed transfer
under a 72 MiB pool, increased the limit to allow publication, and retried
using the retained cache. No retry needed an HTTP GET. Each retained input
was decoded once and had the same published SHA-256 in both builds.

| Fixture | Encoded bytes | SHA-256 passes before / after | Median retry before / after |
|---|---:|---:|---:|
| 40,000 single-end reads | 1,664,923 | 2 / 1 | 0.329 / 0.312 s |
| 100,000 paired fragments | 8,323,995 | 2 / 1 | 0.991 / 0.930 s |

All 12 focused tests passed, including scientific output identity and refusal
to inherit a digest from a modified source. Formatting and scoped strict Clippy
passed. This batch adds 108 Rust lines, including the regression test.
[Benchmark trials](../../bench/baselines/2026-11-23-download-completed-cache-digests.json)

For completed caches without publisher MD5, RNAA now checks the saved strong
origin validator before reading the payload. A current origin response still
requires the local file to match the saved SHA-256 and byte count. A changed
validator goes directly to a new transfer. Checksummed sources still verify
the publisher MD5 and compare the resulting SHA-256 to the saved receipt.

In eight paired-build debug measurements on APFS, stale single-end and paired
caches dropped from two SHA-256 passes to one. Current caches used one pass
and only a HEAD request per file in both builds. The fixture sizes were
8.1 and 24.2 MiB. Before and after, each case published the same payload
digests. The focused tests also cover a current origin with a same-size
corrupt cache. All 17 focused tests passed, including scientific output
identity. Strict Clippy passed for the ingest crate.
[Cache retry measurements](../../bench/baselines/2026-11-23-unchecksummed-cache-validation.json)

Generation verification uses the sealed SHA-256 for each file, and sealing
uses prepared output digests where available. Each known digest is checked
against the file bytes. Reference source copies authenticate the input
stream while writing the payload and retain those witnesses for
publication. A stale prepared record is rejected during sealing.

On the synthetic `micro-ci` fixture, debug reference preparation went from
52 whole-file digest passes to 42 and from 7,855,002 SHA-256 bytes to
6,705,105. The five scientific files, the request digest, and the normalized
manifest witnesses matched between builds. Explicit verification of the
same six-file generation went from 12 passes to six and from 1,414,334
SHA-256 bytes to 707,167. The verification fixture advanced mtime to
exercise the recently modified branch and returned identical lineage
JSON. [Benchmark counters](../../bench/baselines/2026-11-20-known-generation-digests.json)
The 33 focused storage, ingestion, and CLI tests passed, including exact
scientific output comparisons. The historical verification checks passed
again after tightening path comparison. Formatting and strict Clippy
passed for the affected packages.

Fresh HTTP transfers destined for a generation check the completed part's
type and size before installing it in the private cache. Generation copies
then authenticate the exact bytes against the streaming HTTP SHA-256,
including while validating FASTQ. Standalone downloads verify bytes before
installing the file they return to the caller. Checksummed cache lookups
compute MD5 and SHA-256 in one pass, and unchecksummed historical reuse takes
its payload digest from the verified seal. Corrupt cached FASTQ and archive
payloads fail the generation copy even when their lengths agree with the
receipt.

Three interleaved debug trials per build on the same 3,194,340-byte
loopback FASTQ reduced the median hash volume from eight to seven bytes
per payload byte. All trials decoded FASTQ once, hashed one payload's worth
of bytes for MD5, and published identical data and catalog digests.
[Benchmark counters](../../bench/baselines/2026-11-20-download-deferred-verification.json)
All 41 focused tests passed, including download history, interrupted
recovery, and exact scientific output checks. The final history and
scientific identity checks passed again after requiring regular private
cache files of the expected size. Formatting and strict Clippy passed for
the affected packages.

Payload admission and shared-view planning use producer digests to size
known outputs. They inspect regular-file type and size during both
planning passes and authenticate the bytes under the granted publication
allowance. Download and reference manifests contribute their digests from
the JSON write. The capacity-wait regression changes a payload's bytes
while preserving its inode and length. Admission still finishes, and
verification rejects the bytes before shared-store registration or head
selection.

Three interleaved debug trials per build on the loopback fixture reduced
hash volume from seven to five bytes per payload byte in every trial.
Published bytes and catalog SHA-256 matched, and each trial still decoded
the FASTQ once. All 33 focused tests passed, including publication waits,
history reuse, and exact scientific output. Formatting and strict Clippy
passed for the affected packages.
[Benchmark counters](../../bench/baselines/2026-11-20-publication-plan-digests.json)

Local publication now uses producer digests to prepare artifact records and
authenticates those digests during sealing under the same allowance. Shared
views still authenticate staged bytes before replacing files. A local
regression rewrites the FASTQ after capacity is granted and verifies that
sealing returns `InputChanged` without selecting a generation.

Three interleaved debug trial pairs on the same loopback fixture reduced
hash volume from five to four bytes per payload byte in every pair. Every
trial decoded the FASTQ once and reproduced the published payload and
catalog checksums. [Benchmark counters](../../bench/baselines/2026-11-20-local-payload-seal.json)
Forty-two focused tests passed, including the scientific output identity
check. Formatting and strict Clippy passed for the affected crates.

On APFS, a checksum learned during sealing is reusable at commit when the
file's identity still matches. In three interleaved debug trial pairs, FASTQ
hash volume fell from four to three bytes per payload byte. Median elapsed
time was 0.471 s before and 0.453 s after. Each run decoded the FASTQ once and
published identical payload bytes and catalog checksums. The loopback server
served the repeated yeast fixture with fixed length, MD5 and ETag. Each trial
used a fresh local project and one download worker.
[Benchmark counters](../../bench/baselines/2026-11-21-apfs-fresh-digests.json).
Forty-one focused tests passed, including same-size rewrites after admission,
uncached verification after restart, the scientific output digests, the public
yeast workflow and the frozen airway and GTEx references. Formatting and
strict Clippy for the storage crate passed.

Fresh FASTQs on APFS can be cloned from the resumable transfer cache into the
unpublished payload. RNAA makes the clone read-only before decoding it and
checks the HTTP SHA-256 against the exact bytes read from the clone. The
checksum is reusable at sealing while the file identity matches. Cancellation
or an invalid group discards the staged clone. The physical transfer cache can
still be reused after a failed attempt. Other volumes use the existing verified
streaming copy. [Darwin clone API](https://github.com/apple-oss-distributions/xnu/blob/main/bsd/man/man2/clonefile.2).

Three interleaved debug trial pairs reduced hashing from three to two payload
bytes per input byte. Median wall time moved from 0.441 s to 0.430 s. Each run
decoded once and published a read-only copy with the same payload and catalog
checksum. The HTTP stream and the staged clone each contribute one hash pass.
[Raw counters](../../bench/baselines/2026-11-21-apfs-fastq-clone.json).
Eighteen focused tests passed, covering cancellation after the clone was staged,
same-size tampering, download history and shared-view publication, the public
yeast workflow, and scientific output identity. Formatting and strict Clippy
passed for the affected crates.

Fresh HTTP FASTQs on APFS now write to an anonymous inode. At a checkpoint
RNAA syncs that inode and publishes a CoW snapshot before recording the
committed length and prefix digest. The read-only clone used for publication
comes from the completed private writer. Its identity binds the streaming
SHA-256 to the installed file so FASTQ validation can reuse it.
Filesystems without cloning and files beyond the private descriptor
budget use the existing verified paths.

Three interleaved debug trial pairs for each of two loopback FASTQs, about
3.2 MB and 12.8 MB, reduced hashing from two payload passes to one. The
larger file crossed the 8 MiB checkpoint threshold. Each trial recorded
one FASTQ decode, checked the same authoritative MD5, and published the
same read-only payload bytes and catalog digest.
[Raw counters](../../bench/baselines/2026-11-21-anonymous-fastq-transfer.json)

Eleven storage tests, 25 ingestion tests and 14 CLI integration tests
passed, including interrupted-transfer recovery, clone tampering, worker
cancellation, and scientific output identity. A loopback run with nine
FASTQ lanes and a 64-descriptor soft limit verified mixed private and
standard copies. Formatting and strict Clippy passed for the affected crates.

An APFS resume clones the durable checkpoint into an unlinked file, trims
any uncommitted tail, and hashes the prefix from that descriptor before
appending the remaining response. A full replacement response discards
the private prefix. A proven HTTP 416 publishes the verified complete
prefix. The existing prefix length and SHA-256 remain the authority for
recovery after a process exit.

Three interleaved debug trial pairs at each of two interruption points
reduced hashing from two payload passes to one in the successful resumed
command. Counting the interrupted process as well, the total fell from
2.5 to 1.5 passes for a 3.2 MB FASTQ and from 2.75 to 1.75 for a 12.8 MB
FASTQ. Every run resumed at the recorded offset, decoded once, and
reproduced the read-only payload and catalog digest.
[Raw counters](../../bench/baselines/2026-11-21-apfs-resume-digests.json)

The 25 focused ingestion tests and 14 CLI tests passed, including an
actual killed writer, complete-range validation, resource accounting,
and scientific output identity. Formatting and strict ingestion Clippy
passed.

Historical download selection now reads the producer manifest through its
generation witness. A completed receipt binds the publisher MD5, URL, byte
count, and SHA-256 to the payload authenticated by the seal. If the receipt
lacks matching evidence, RNAA verifies the publisher MD5 against the file.
Unchecksummed history still needs its current strong origin validator.

In three before-and-after trials each with 2.1 MB of single-end and 8.3 MB of
paired-end FASTQs on APFS, reselection fell from two passes over every FASTQ
to one. All trials selected the original generation, made no new GET, and
matched the payload SHA-256s. The 30 focused tests covered offline
reattachment, same-size corruption, cancellation, and exact scientific
output identity. Formatting and strict Clippy passed for the affected crates.
[Raw counters](../../bench/baselines/2026-11-21-download-history-digests.json)

A short HTTP range or interrupted body can continue from the same
checkpointed private descriptor and digest states while the process lives.
The retry reserves only future writes, and the on-disk snapshot still
supports recovery after process exit. A regression replaces the named
checkpoint between ranges and checks that the retained private prefix
still produces the original result.

Three interleaved debug trial pairs per case measured one payload hash
pass across a single command. The 3.2 MB transfer with a truncated
response fell from 1.5 passes. The 12.8 MB transfer with a short HTTP 206
range fell from 1.75 passes. The before and after builds requested the
same range offsets and published identical read-only FASTQs and digests.
[Raw counters](../../bench/baselines/2026-11-21-apfs-retry-digests.json)
The 26 ingestion and 14 CLI tests passed, along with formatting and strict
ingestion Clippy.

SRA downloads on APFS now use the private transfer writer and protected
clone. Both archive and FASTQ publication use the same staged-directory
handoff. The archive path checks the expected SHA-256 against the installed
file's evidence before sealing. It uses a verified streaming copy when
cloning is unavailable.

A debug loopback run with a 9 MiB synthetic opaque archive reduced fresh
download SHA-256 volume from roughly three archive lengths to one. A second
command resumed a separately interrupted transfer at its 8 MiB checkpoint
and hashed one archive length during the successful command. Both commands
verified one MD5 pass and published identical bytes and catalog SHA-256
with the run ready for extraction. The temporary projects reserved 64 MiB
of disk headroom. Five ingestion unit tests and 32 focused CLI tests passed,
including SRA workflows, corrupt copy refusal, rollback, and scientific
output identity. Formatting and strict Clippy passed for the affected packages.
[Raw counters](../../bench/baselines/2026-11-21-apfs-archive-transfer.json).

When the private HTTP writer and generation live on different APFS volumes,
RNAA copies from the unlinked read-only writer to an anonymous file on the
generation volume. A local clone installs the copied bytes under a protected
name. The checksum follows the copied descriptor and the final identity is
checked before the digest can be reused. Publication admits space for the
streamed copy and the local clone shares its data blocks.

Three debug trials per build used a loopback HTTP server, one worker, and
`.rnaa_transfers` on a temporary APFS disk image. Generations lived on the
host APFS volume. The 50,000-pair FASTQ fixture from `bench/calibrate.py`
went from 2.003 to 1.003 SHA-256 passes, and a 9 MiB synthetic SRA body went
from 3.001 to 1.001. Both layouts matched the origin and registered digests,
and the installed files were read-only. Each paired run opened two decoders
and each run computed MD5 once per input byte. Median paired wall time moved
from 0.915 to 0.961 seconds. Archive time moved from 0.645 to 0.586 seconds.
All 68 focused tests passed, including cancellation, download recovery,
SRA workflows, and exact scientific outputs. Formatting and strict Clippy
passed for storage and ingestion.
[Cross-volume transfer counters](../../bench/baselines/2026-11-23-apfs-cross-volume-download.json)

When cloning is unavailable, SRA archives and FASTQs use the same streamed
staging and rollback path. The archive digest is checked on the read-only
file under its final generation name, where sealing can reuse qualified
identity evidence. The unused single-file verified-copy API was removed.

Three debug trials per build downloaded the same 9 MiB opaque SRA body with
the transfer cache on journaled HFS+. With the generation on APFS, hashing
fell from 3.001 to 2.001 passes and median elapsed time fell from 0.566 to
0.539 seconds. With the generation on HFS+, the four passes include
revalidation after whole-second filesystem observations. Median elapsed time
moved from 0.974 to 1.017 seconds. Every trial used one GET, checked the
publisher MD5, and reproduced the same read-only archive and catalog digest.
The shared staging path removed 93 Rust lines. All 56 focused tests passed,
including cancellation, modified archive and FASTQ copies, download recovery,
and exact scientific outputs. Formatting and strict Clippy passed.
[Streamed archive measurements](../../bench/baselines/2026-11-23-portable-archive-download.json)

Local archive publication now checks the installed bytes against the HTTP
digest at sealing and rechecks the sealed generation at commit. This
removes the duplicate staging hash when the filesystem cannot reuse
fresh digest evidence. The shared-store path still checks bytes before
preparing shared views. FASTQ still authenticates the installed copy
during layout validation.

Three paired debug trials with the same 9 MiB archive and HFS+ transfer
cache reduced HFS+ destination SHA-256 work from four payload passes to
three and median wall time from 0.790 to 0.729 seconds. The APFS
destination used two passes in both builds. All trials used one GET and
one publisher MD5 pass and installed the same read-only archive with the
same catalog checksum. A same-size change between transfer and staging
was rejected at sealing before registration. All 56 focused tests passed,
including exact scientific output identity. Formatting and strict ingestion
Clippy checks passed.
[Archive sealing measurements](../../bench/baselines/2026-11-23-archive-seal-verification.json)

With the transfer cache on a non-APFS volume and generations on APFS, RNAA
can reserve writes to both volumes during a fresh download. It feeds the
named checkpoint and an anonymous generation-volume file from the same HTTP
chunks. Publication clones that file with its transfer digest, and a retry
in the same process retains the descriptor and running hashes. A new process
resumes from the durable named checkpoint. If capacity or the private copy
fails, the named checkpoint still supports the checked publication path.

Three paired debug trials transferred the same 9 MiB SRA fixture from
journaled HFS+ to APFS. Fresh downloads fell from two SHA-256 payload passes
to one and from 0.531 to 0.469 seconds. An 8 MiB in-process range retry fell
from 2.89 SHA-256 passes to one and from 0.727 to 0.522 seconds. Every trial
matched the publisher MD5 and the installed read-only archive digest. Fresh
transfer admission accounted for up to 22 MiB of pending writes, up from
13 MiB. With about 19 MiB available, RNAA used the checked two-pass path and
published the same archive. The final build passed 42 focused tests,
including crash resume, exact scientific output, and clone isolation.
Formatting and strict ingestion Clippy passed.
[Cross-volume publication measurements](../../bench/baselines/2026-11-23-hfs-apfs-transfer-copy.json)

On process restart, the saved prefix now feeds the anonymous APFS copy
during checkpoint authentication. Only the verified prefix and new HTTP
bytes enter that copy. If either transfer or publication cannot admit the
optional copy, RNAA releases it before waiting for the ordinary path.

Three paired trials killed the original process after it checkpointed 8 MiB
of the 9 MiB archive on journaled HFS+. Each restarted command ignored an
uncommitted tail, sent the same range request, and published the identical
read-only archive on APFS. SHA-256 fell from two payload passes to one and
median elapsed time fell from 0.490 to 0.429 seconds. A constrained disk run
used the two-pass path. A same-size corruption within the saved prefix forced
a full GET and published the origin's checksum. All 47 focused tests passed,
including exact scientific output identity. Formatting and strict ingestion
Clippy also passed.
[Restarted archive transfer measurements](../../bench/baselines/2026-11-23-hfs-apfs-restart-copy.json)

APFS staging keeps successful clones when another file in the same download
group needs a streamed copy. Both files still go through one group validation
before publication. A failure rolls back the whole group.

Three paired debug trials placed the transfer cache on journaled HFS+ and
the generation on APFS. Disk pressure admitted the anonymous copy for the
2,163,890-byte mate and required the 10,663,890-byte mate to use the named
cache. Median SHA-256 work fell from 25,669,549 to 23,505,641 bytes, one
pass over the smaller mate plus a small difference in manifest bytes.
Median runtime was 0.786 seconds before and 0.763 after. Each trial opened
two FASTQ decoders, made two GET requests, verified one MD5 pass per mate,
and published the same read-only files and checksums. All 53 focused tests
passed, including exact scientific output identity. Formatting and strict
Clippy passed.

APFS download staging now reserves clone metadata space for bytes already
held in a verified private file on the generation volume. A file admitted
under this allowance must clone locally. If cloning is unavailable, the
unpublished group is discarded and staging waits for the full copy allowance.
The existing digest and file identity checks still apply.

Three paired debug trials transferred a 40 MiB opaque archive through a
journaled HFS+ cache to APFS with 86 MiB initially free on the destination.
The transfer could afford the private destination copy. At publication the
future copy allowance fell from 40 MiB to 640 KiB. SHA-256 work fell from two
payload passes to one and median wall time fell from 1.96 to 1.41 seconds.
With 82 MiB initially free, the transfer used the named cache and both
builds took two hash passes. Every trial made one GET, verified the publisher
MD5, published the same read-only archive and left no reservations. All
47 focused tests passed, including rollback and scientific output identity.
Formatting and strict Clippy passed.
[Constrained APFS publication trials](../../bench/baselines/2026-11-23-apfs-clone-publication-admission.json)

Shared view publication authenticates the planned input group before creating
the shared store and rechecks each target just before replacing it. Record
assembly and the start of materialization no longer repeat those digests.
Verification follows the regular digest cache and still checks location
authority during a fresh hash. The macOS view writer now uses the common
clone helper, which selects a verified copy after an HFS+ clone refusal.

Three paired debug trials per layout used a 9 MiB loopback archive. With an
HFS+ project and an APFS shared store, SHA-256 work fell from 15.004 to
12.004 payload passes and median elapsed time fell from 1.642 to 1.441 s.
With both locations on HFS+, the earlier build failed with `ENOTSUP` and
all three updated runs published a verified copy. APFS-only SHA-256 volume
was unchanged to the measured precision. Median time was 0.960 s before and
1.020 s after. Every successful run made one GET, verified one MD5 pass, and
published the same digest in independently owned read-only files. Focused
copy, view, retained migration and scientific output tests passed.
[Shared view trials](../../bench/baselines/2026-11-23-shared-view-copy-verification.json)

### Shared blob digest verification

Shared blob verification authenticates the opened descriptor and compares
its observation with the named file at both ends of the check. A reusable
digest avoids a payload read. A fresh hash checks location authority
throughout the read. Existing blobs are authenticated once when an owner is
prepared. New and recovered copies check the installed file around intent
completion.

Three paired debug trials reused a 9 MiB loopback archive on journaled HFS+.
Median SHA-256 work fell from 122,709,219 to 113,272,035 bytes, exactly one
archive pass. Median wall time was 1.56 and 1.53 seconds. Fresh HFS+ and
existing APFS controls used the same hash volumes in both builds. Their
wall times were 1.82 and 1.87 seconds, and 0.613 and 0.626 seconds,
respectively. Each run verified the publisher MD5 and preserved matching
content in independent read-only inodes.

The 79 selected tests included interrupted-copy recovery, digest-cache
eligibility, same-size corruption, inode substitution and exact scientific
output identity. Formatting and strict Clippy passed. The batch added 20
Rust lines.
[Shared blob digest measurements](../../bench/baselines/2026-11-24-shared-blob-digest.json)

Native DE protects its completed outputs through the owned generation
directory before it computes the producer manifest digests. The seal syncs
and verifies the complete payload inventory. On APFS the digest cache can
reuse the producer hashes because sealing no longer changes those files'
permissions or identities.

In a debug `matrix-ci` DE run on APFS, HDF5 bytes hashed fell from 2,114,886
to 1,057,443, and whole-file digests fell from 61 to 54. All five numerical
HDF5 files matched their previous SHA-256 digests. Fourteen focused CLI tests
and four storage tests passed, including publication rollback, historical and
cross-project reuse, and exact scientific output identity. Formatting and
strict Clippy passed for the affected packages.
[Raw counters and digests](../../bench/baselines/2026-11-21-native-de-protected-outputs.json).

Native correlation protects its selected matrix, adjusted matrix, and network
after each reaches its final path in the private generation. The producer
digests are then available for input validation and final sealing. In a debug
`matrix-ci` dense run with residualization and `topvar:250` on APFS, HDF5 bytes
hashed fell from 2,191,059 to 1,512,482 (31%). Whole-file digests fell from 52
to 49, and SHA-256 matched for all three output matrices. The selection
admission test and 15 CLI tests passed, including scientific output identity,
rollback, and shared correlation. Formatting and strict Clippy passed for
the affected packages.
[Raw counters and digests](../../bench/baselines/2026-11-21-native-corr-protected-outputs.json).

Native module enrichment installs six completed tables in the private
generation and protects them before capturing their manifest digests.
Publication still verifies the module inputs and seals the complete group.
On the same APFS `matrix-ci` fixture with `edges:topk=20` and module
enrichment enabled, whole-file digests fell from 76 to 64 and SHA-256 bytes
hashed fell by 74,706. The network, all six module tables, and the other
five scientific outputs had identical digests. The scoped module and CLI
tests passed, including cancellation before standalone module publication,
shared publication rollback, and scientific output identity.
[Raw counters and digests](../../bench/baselines/2026-11-21-native-module-protected-outputs.json).

Native quantification protects the completed abundance and run information
files before their producer digests. Publication protects the final manifest
after writing its reference binding. Sealing still checks the full inventory.
In a debug `micro-ci` run on APFS, HDF5 bytes hashed fell from 329,424 to
164,712 and whole-file digests fell from 62 to 44. All six abundance HDF5
files retained their SHA-256 digests. FASTQ hashing stayed at one pass per
input byte, with one decode per file and zero warm index digest bytes.
Registry snapshots and quantification policy hashing now use the caller's
fence. Focused tests covered cancellation, producer witness validation,
rollback, pruned-input reuse, shared publication, and exact scientific output
identity. Formatting and strict Clippy passed for the affected packages.
[Raw counters and digests](../../bench/baselines/2026-11-21-native-quant-protected-outputs.json).

The first native quantification manifest for an owned run now records the
scientific request, verified inputs, and preprocessing lineage. This removes
one manifest write and the read and parse that previously preceded request
attachment. The final reference binding remains part of admitted publication.
On `micro-ci`, all six abundance digests and all six normalized request and
lineage digests matched before and after. The retained-trimmed-input test
checks that the manifest still records both the consumed reads and their
original FASTQ ancestry. Five focused tests passed, including shared reuse,
producer witness checking, and scientific output identity.
[Raw counters and digests](../../bench/baselines/2026-11-21-quant-manifest-binding.json).

Admitted quantification now reads and decodes the producer manifest once,
down from three manifest reads and decodes. It verifies the abundance and
run information against that manifest, then streams the final compact JSON
and records the SHA-256 of the bytes written. The seal verifies that digest
and the complete payload. A same-size replacement of the final manifest
fails with `InputChanged`. On debug `micro-ci`, all six abundance digests and
all six normalized request and lineage digests matched. Whole-file digests
stayed at 44, with one FASTQ decode and hash pass per input file and zero warm
index digest bytes. Seven focused tests passed.
[Raw counters and digests](../../bench/baselines/2026-11-21-quant-manifest-finalization.json).

Correlation publication now decodes the admitted producer manifest once and
uses the verified network, adjustment, annotation, and module witnesses in
both the final manifest and the catalog records. The final manifest's digest
comes from the atomic JSON write. Sealing checks those expected bytes. The
publication test now rejects a same-size manifest rewrite after the records
are prepared and asserts a typed condition for changed module output.
Seven focused tests passed, including complete shared correlation reuse and
the scientific identity harness. On debug `matrix-ci`, all three HDF5 files
matched byte for byte. SHA-256 input fell from 11,477,672 to 11,471,134 bytes
and full-file digest count stayed at 50. The single runs took 0.572 s and
0.577 s. The Rust change added a net 143 lines, including the test extension.
[Raw counters and digests](../../bench/baselines/2026-11-21-corr-manifest-finalization.json).

Native correlation protects its completed annotation sidecars before taking
their producer digests. On debug `matrix-ci` with top-k edges and module
enrichment, HDF5 bytes hashed fell from 1,606,024 to 1,386,008. Whole-file
digests fell from 66 to 63. All 12 science output digests matched, including
the annotated edge HDF5 and both annotated module tables. The four focused
tests passed, covering annotation admission and cancellation, producer
witnesses, shared correlation reuse, and scientific output identity.
[Raw counters and digests](../../bench/baselines/2026-11-21-native-corr-protected-sidecars.json).

Reference selection, QC evidence, current read sources, and on-disk policy
checks now receive the caller's verification fence. The reference test checks
that caller cancellation propagates and that a later uncancelled check reports
the changed reference. In debug `micro-ci`, fence probes fell from 340 to 49
for design-checked export and from 601 to 235 for quantification. The export
issued 51 ownership queries, down from 56. Quantification issued 525 in both
runs. The 13 exported tables and all six abundance HDF5 files matched byte
for byte. The 31 focused tests also covered extraction source admission,
historical reads, and scientific output identity.
[Raw counters and digests](../../bench/baselines/2026-11-21-current-verification-fence.json).

Reference preparation keeps the parent's fence while resolving source digests
and joins it to the reference lease's fence for owned work. Source selection,
bundle verification, and selection digest reads use those existing fences.
Forced checks cover both leases before publication, and the reference
selection transaction checks the parent again. The regression test warms the
parent's fence before cancelling its lease and requires the previous head to
survive. All 35 focused tests passed, including current and historical reuse,
capacity waits, and the committed scientific output digests.

Three fresh and three warm debug trials per build used 3,200 custom
transcripts and two threads. Median probe calls for a fresh build fell from
254 to 35, ownership queries from 73 to 70, and SQLite statements from 393 to
390. Warm calls fell from three to zero. All five reference payload digests
matched across the 12 runs. Median fresh wall time was 1.25 s before and
1.30 s after, so these trials establish a probe reduction.
[Raw counters and digests](../../bench/baselines/2026-11-21-reference-owner-fences.json).

Export admission reads the registered outputs with the same decoded seal and
generation pin used for payload verification. The inspection reuses output
sizes to budget HDF5 design validation, including the upstream DE matrix in
correlation-only current-request checks. Both inspections around the resource
wait and the publication-time payload check still run. On debug `micro-ci`,
design-checked export issued 868 SQLite statements, down from 880. Both runs
hashed 2,574,590 bytes in 57 whole-file digests. All 13 exported analysis
tables and six source abundance HDF5 digests matched. Ten focused tests
covered current-request validation, bounded catalog reads, stale inputs after
capacity waits, inventory disagreement, and scientific output identity.
[Raw counters and digests](../../bench/baselines/2026-11-21-export-verified-inventory.json).

The FASTQ fallback for unavailable cloning copies the admitted encoded
bytes to private read-only files on Unix. It then checks the expected
SHA-256 while decoding the installed files, so sealing can reuse the
digest when the file identity qualifies. The download head advances only
after validation. Cancellation, a decoded-size refusal, an invalid mate
pair, and same-size replacement of an installed file all discard the
unpublished group. An ambiguous timestamp triggers a fresh seal digest.
On APFS a forced fallback with cold digest entries hashed all 133 bytes
of a mixed gzip and plain pair exactly once. The run measured two decode
opens, one for each file. Two subsequent witness checks per file hashed
zero additional bytes. This measurement starts at group publication, after
HTTP transfer. The targeted download history, resource and worker tests and
the direct-FASTQ workflow transition passed on macOS.

On Unix, preprocessing protects newly written generation FASTQs before
capturing their digests. The same digests populate the producer manifest,
trimmed FASTQ records and publication plan. Reuse derives trimmed records
from the verified producer manifest, including legacy plain outputs.
On APFS, final sealing retained the identity of the protected files.
The paired `micro-ci` run with preprocessing reduced FASTQ bytes hashed
from 25,241,942 to 16,860,754, saving one pass over 8,381,188 compressed
trimmed bytes. Both runs opened 24 decoders and wrote zero temporary decoded
bytes. All 12 decoded trimmed FASTQ and six abundance digests matched.
Fourteen ingestion tests and 11 CLI tests passed, including exact pipeline
identity and shared-input publication. Formatting and strict Clippy passed.
[Counter run](../../bench/baselines/2026-11-21-preprocess-output-digests.json).

Tests changed: `cancellation_cleans_only_owned_staging_and_preserves_original_bytes`
counts checkpoints on a warm second run (a cached file passes fewer
checkpoints); the property, no leaked staging at any checkpoint, is unchanged.
`digest_cache::entries_follow_the_file_identity_and_the_racy_rule` controls
the file timestamp and read time directly. It also checks that the original
artifact rejects a same-size rewrite and that rename invalidates the cache.

### Authenticate retained downloads after screening

Historical download selection now reads the committed inventory and verifies
the download manifest before checking publisher or origin evidence. It verifies
the complete payload and pruning authorizations once after that screening and
then selects the generation in the existing catalog transaction. Other callers
that hold a prepared reuse token across validation retain the final recheck.
The regression test changes the bytes at the original path during screening
and confirms that the transaction is never entered.

Three paired trials per build on journaled HFS+ reselected 80,000 read pairs
with a combined encoded length of 6,659,220 bytes. After refreshing the
retained files' timestamps, SHA-256 volume over FASTQ went from 13,318,440 to
6,659,220 bytes. The request and both FASTQ digests matched and no HTTP
request was needed. In the checksumless case with a changed origin ETag and
an unavailable replacement, historical FASTQ hashing went from 6,659,220
bytes to zero, and the other generation stayed selected. Eighteen focused
tests passed, including exact scientific output replay. Formatting and strict
Clippy for storage and ingest passed. The batch added 110 Rust lines.
[Historical download measurements](../../bench/baselines/2026-11-24-historical-download-hashing.json)

### Linux download staging copies

Download staging and shared views use the same Linux reflink operation.
On Ubuntu ARM64, a Btrfs probe cloned 3,145,737 bytes into a separate
read-only inode. On ext4, the bounded fallback used four `copy_file_range`
calls. The tmpfs fallback also preserved the staged bytes after the source
was rewritten. Download publication still authenticates the installed payload.

Three interleaved debug comparisons on journaled HFS+ exercised the
64 KiB buffered copy. The paired 40,000-fragment FASTQs matched both
published digests and decoded two files in each run. The 32 MiB opaque
archive matched its digest. Focused staging, shared-view, download and
scientific identity checks passed along with formatting and strict Clippy
for the affected crates. Linux qualification covered the copy operations
in isolation. The whole-download SHA-256 passes on HFS+ remain open.
[Copy measurements](../../bench/baselines/2026-11-24-download-linux-copy.json)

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

Resource reservations now use the same idle connection pool. A cold
connection configures WAL and initializes the schema under the resource
catalog lock. Each checkout checks the current schema version and file
identity, and caches the fixed queries that read or update reservations.
An unsupported or missing version on a cached connection fails checkout.

Three paired APFS debug trials used all six `micro-ci` libraries, a 512 MiB
pool and four CPU slots with two threads per run. Median connection opens
fell from 178 to 115, statement preparations from 2,578 to 2,022 and
statement starts from 3,202 to 2,817. Median wall time went from 1.53 to
1.46 seconds. Both builds opened 12 FASTQ decoders, produced the same six
abundance digests and left no reservation rows. The 66 focused tests covered
warm schema validation, process contention, ownership after process exit,
rollback, and scientific output identity. Formatting and strict Clippy passed.

Read-only project catalogs now have a separate idle connection per path and
a 256 KiB page-cache setting. Every checkout checks the consumer's
ownership, the producer's identity, and its current migration history.
Connections return to the pool in autocommit mode. The opener resolves
directory aliases and rejects symlinks at the catalog file itself.

Three paired APFS debug trials reused all six `micro-ci` quantifications
from one fixed producer. Median SQLite connection opens fell from 577 to
216, preparations from 4,544 to 3,362, and starts from 5,198 to 4,640.
Median wall time fell from 2.09 to 1.25 seconds. Median peak RSS moved
from 43.8 to 44.5 MiB. All six abundance digests matched, both builds
opened zero FASTQ decoders, and each trial left the resource pool empty.
All 39 focused tests passed, including source changes, read-only and
writable connection separation, directory aliases, rollback and
scientific output identity. Formatting and strict Clippy passed.

Generation reuse reads the candidate seal, retirement status, artifact
registrations and selected head in one catalog snapshot. It decodes the
seal once when the candidate is already selected. Verification closes the
catalog read before checking payloads. Historical reattachment still checks
the captured head and artifact registrations before updating the catalog.

In three paired APFS debug trials reusing the six `micro-ci` quantifications
from a fixed producer, median SQLite preparations fell from 3,366 to 3,206
and statement starts from 4,642 to 4,309. Median wall time was 1.20 seconds
before and 1.04 seconds after, with peak RSS of 44.5 and 44.1 MiB. Every
trial reproduced the six abundance SHA-256 digests, opened zero FASTQ
decoders and released all reservations. The 49 focused tests passed,
including historical reattachment, corruption, cancellation, shared
quantification, DE, correlation and exact output identity. Formatting and
strict Clippy passed for the affected crates.

Cohort verification now returns the run records it checked. DE and
correlation reuse those records for QC admission and publication checks.
Metadata refresh uses the records from the same verified cohort, and the
QC check loads the project path once per pass.

On three debug `micro-ci` pairs, SQLite statements fell from 1,382 to
1,290–1,292 for DE and from 1,630 to 1,537–1,546 for correlation. On
`matrix-ci`, the counts fell from 1,341 to 1,225 and from 1,577 to 1,470.
All 48 registered output digest comparisons matched. The 33 focused tests
passed, including cohort changes, current export verification and exact
scientific output identity. Formatting and strict Clippy passed for the
affected crates.
[Benchmark counters](../../bench/baselines/2026-11-21-analysis-cohort-reads.json)

QC now resolves abundance paths from the verified count generation.
Catalog checks load the selected count heads for the active quantified
runs in one query. Project and ingest path snapshots keep one pin and
reuse one retirement query while applying their selected paths.

In the same debug probes, the next change reduced SQLite statements
to 1,197–1,198 for DE and 1,444–1,452 for correlation on `micro-ci`.
The `matrix-ci` counts fell to 1,040 and 1,292. All 48 registered output
digest comparisons matched. All 42 focused tests passed, including
retired generations, pinned readers, pruning, current export checks,
and exact scientific output identity. Formatting and strict Clippy
passed for the affected crates.
[Benchmark counters](../../bench/baselines/2026-11-21-analysis-count-paths.json)

Reference preparation protects the five finished science payloads before
checking their final digests. Sealing can reuse qualified observations because
it leaves the files' permissions unchanged. A local APFS build with 3,200
transcripts went from 5,492,517 to 3,414,701 SHA-256 bytes and from 13 to eight
whole-file digests. Index bytes hashed fell from 1,403,666 to 701,833.

Shared copy installation verifies both the final name and the temporary name
against the recorded inode, then hashes that inode once. A compressed reference
with shared publication went from 8,650,935 to 7,720,312 SHA-256 bytes and from
45 to 40 whole-file digests. The regression test replaces the temporary name
with an identical file during verification and checks that recovery preserves
both inodes. Two fresh and two warm trials for each fixture matched all five
payload SHA-256 digests and their scientific request identities across builds.
[Reference publication counters](../../bench/baselines/2026-11-23-reference-publication-hashing.json)

Shared DE and correlation use the producer proof rebuilt at copy admission.
Each copied file is authenticated during the copy. Producer verification
runs after copying and again during final publication. Shared quantification
protects copied `run_info.json` before its first local digest, so the seal can
reuse the same file observation.

Three four-thread APFS debug comparisons used the same producer for every
trial and fresh consumer projects. All fourteen numerical HDF5 digests
matched. HDF5 hashing was identical between builds.

| Shared consumer | SQL statements started, median | Whole-file digests, median | Wall time, median |
|---|---:|---:|---:|
| `matrix-ci` DE | 1,488 → 1,455 | 84 → 84 | 0.757 → 0.769 s |
| `matrix-ci` correlation with modules | 1,615 → 1,582 | 117 → 117 | 1.086 → 1.119 s |
| `micro-ci` quantification | 5,001 → 5,241 | 86 → 80 | 1.902 → 1.893 s |

Shared quantification saved 58,331 SHA-256 bytes and opened zero FASTQ
decoders in both builds. In a separate pair with one active quantification
worker, the same six digests were eliminated and SQL statements rose
from 5,028 to 5,034, one forced ownership check per run. The nine final
targeted integration tests passed, including corrupt sources, rollback,
reuse and frozen scientific output identity. Formatting and strict CLI
Clippy also passed.

Reference planning now authenticates the encoded bytes read by the FASTA and
GTF decoders. A single descriptor supplies the gzip signature and contents.
The plan checks the source witness at EOF, copying revalidates the source, and
publication verifies each original during admission. With freshly touched
gzip sources on journaled HFS+ and the project on APFS, three paired debug trials
fell from 4,480,913 to 3,757,285 SHA-256 bytes and from 36 to 28 whole-file
digests. The reduction equals four passes over both source files. APFS source
trials remained at ten digests and 2,129,121 SHA-256 bytes. The five output
digests and scientific request matched across both filesystems and builds.
The gzip regression checks that a valid, same-size source rewrite fails during
planning with `InputChanged`.
[Authenticated reference planning measurements](../../bench/baselines/2026-11-23-reference-authenticated-planning.json)

Reference planning copies the encoded FASTA and GTF while the verified
readers supply the decoders. Each planning phase admits space for its own
copy. FASTA scratch growth charges the remaining copy bytes, and build
admission accounts for the completed copies through current disk usage.
Fresh HTTP transfers supply their expected digests directly to planning.
The generation seal and publication checks continue to use the original
source paths. The native build checks the private FASTA before reading a
plain or single-member input directly.

Three alternating debug trials per build used 3,200 transcripts with the
project on APFS and freshly touched sources on journaled HFS+. Each trial
avoided 326,320 SHA-256 bytes and two whole-file digests, from 29 to 27.
The APFS source trials used nine digests per build. All 12 trials matched
the scientific request and all five payload checksums. The benchmark
independently verified the output bytes and the original source entries
in the seal. The 42 reference and CLI tests and 13 shared-result tests
passed. Formatting and strict Clippy passed for the affected crates.
The change adds 67 Rust lines including tests.
[Planning and copy counters](../../bench/baselines/2026-11-24-reference-copy-during-planning.json)

The authenticated FASTA scan now distinguishes single-member and concatenated
gzip. Kallistors 0.6.0 builds directly from the verified single-member copy.
The 3,200- and 12,000-transcript debug fixtures eliminated 1,006,890 and
7,440,890 decoded staging bytes and one full digest per build. The
concatenated fixture kept its decoded staging and reproduced the same index
when the gzip boundary was inside a FASTA line. All request and output
digests matched across builds within each fixture.
[Direct gzip reference measurements](../../bench/baselines/2026-11-23-reference-direct-gzip.json)

RNAA passes decoded concatenated gzip FASTA to the 0.6.1 builder over a
bounded pipe when the build reserves at least two CPUs and the OS can
reopen the read descriptor. The producer checks decoded length
and digest as it writes. A build with one CPU still stages the decoded file
and checks the digest during that write. The path for a single gzip member
continues to pass the compressed file to Kallistors.

The macOS ARM64 probe used a 4,842,892-byte FASTA with a gzip member boundary
inside a sequence line. With two CPUs, the decoded staging disk claim and
temporary writes fell from 4,842,892 bytes to zero. The one-CPU and two-CPU
concatenated builds each made one fewer whole-file digest. Each of the four
build pairs reproduced its scientific request and all five payload digests,
and all eight trials produced the same index. The two-CPU concatenated
command peaked at 180.4 MiB before and 185.6 MiB after in the single trials.
The 42 focused tests passed, including exact macOS output identity.
Formatting and strict Clippy passed. This pipe path was exercised on macOS.
[Measurements](../../bench/baselines/2026-11-23-reference-concatenated-gzip-stream.json)

Reference validation now visits transcript names in the existing bounded index
layout pass. This removes the metadata loader's second traversal. The admitted
FASTA inventory bounds the name bytes and number of transcripts, and mapping
validation retains at most 20 unmatched examples. In three paired debug trials,
median layout and mapping validation fell from 12.61 to 10.89 ms for 3,200
transcripts and from 50.05 to 43.60 ms for 12,000. Each fixture omitted 25
annotations. Both builds counted all 25 and reported the same first 20 examples.
The reference request and all five payload digests matched.
[Reference index validation measurements](../../bench/baselines/2026-11-23-reference-index-name-validation.json)

Current and historical reference reuse read the producer manifest through its
verified byte limit and compare its five output witnesses with the generation
registrations. Historical selection looks up indexed requests directly, as
reference publication has recorded them since 0.3.1. Reattachment still
rechecks the sealed payload before its catalog transaction.

In two debug trials on APFS, restoring a previously built k=31 reference after
selecting k=29 reduced SQLite statements from 115 to 101 and SHA-256 bytes from
4,799,413 to 3,414,673. Reusing the already-selected reference used 32 statements
instead of 35 and created no attempt. Both paths preserved all five payload
digests and the scientific request identity.
[Reference reuse counters](../../bench/baselines/2026-11-23-reference-reuse-catalog.json)

### Reuse digests for the full sealed reference bundle

Fresh publication and later verification persist qualified file identities
for the sealed reference payload and its manifest. A warm command checks
that each named file still matches that read-only identity. It hashes the
original custom FASTA and GTF and any sealed files whose identity needs
verification. The explicit lineage audit hashes the sealed files directly.

The macOS ARM64 debug probe reused two existing selected reference bundles
across separate commands. Warm SHA-256 reads fell from 2,583,296 to 1,155,647
bytes for `matrix-ci` and from 32,166,105 to 14,428,163 bytes for `matrix-96`.
Both cases went from seven whole-file digests to two and from 34 to 36 SQLite
statements. The larger fixture's median of three steady-state runs went from
0.661 to 0.248 seconds. The selected generation, scientific request and all
five published payload digests matched for each fixture.

A same-size mapping edit with the original modification time failed the
lineage audit. Preparation replaced the cached generation and reproduced all
five payload digests. Strict Clippy and 37 focused tests passed, including
reference and download history reuse and exact pipeline replay. The
`micro-ci` quantification and DE counter gates passed, and all six abundance
digests matched the earlier control.
[Warm reuse measurements](../../bench/baselines/2026-11-26-warm-reference-payload-digests.json)

Preprocessing and quantification discover historical results from their
published request fingerprints. Quantification looks up the request for the
current reads and the request for retained trimmed reads when both apply.
The selected preprocessing and count manifests are read within their sealed
byte limits. Count output checks compare against the verified seal.

In a debug APFS fixture that restored the first input after two preprocessing
and count generations, SQLite statements fell from 730 to 708. With twelve
generations of each, statements fell from 870 to 708, whole-file digests from
50 to 20, and SHA-256 bytes from 183,762 to 48,898. Both depths reselected the
original generation pair with unchanged request and abundance digests.
[Ingest history counters](../../bench/baselines/2026-11-23-ingest-history-lookup.json)

Count recovery and reconciliation build their request fingerprints from the
pinned reference index checksum. Historical reattachment verifies that same
selection before publication. Current count reuse checks the index against its
recorded length and digest before accepting the result. On APFS, restoring the
first quantification after a strand change selected all six original heads,
preserved all six abundance digests and left the generation count at twelve.
The warm digest cache recorded zero index bytes hashed in both builds. All 61
focused integration tests passed, including exact scientific output identity.
The shared result index checks the registered request during insertion, without
a separate compatibility query from quantification.

FASTQ retention receipts identify the exact count manifest that recorded
use of the reads. Verification queries the committed file inventory for
the receipt digests and checks the corresponding seals for the manifest
digest and recorded inputs. Active bindings reuse the receipts already
loaded. A regression case verifies valid historical evidence with a
64 KiB inspection budget and a 1 MiB unrelated inventory.

For ten checks on the same APFS catalog with 256 unrelated count results,
SQLite statements fell from 2,604 to 34 and median elapsed time from 67.0
to 4.2 ms across three debug trials. The new lookup used 34 statements at
all three measured depths (0, 32 and 256). At zero depth, both medians were
under 2 ms. Both mates retained the same SHA-256 digests and byte lengths
in every trial.
[Retained-read lookup counters](../../bench/baselines/2026-11-23-retained-read-manifest-lookup.json)

Quantification and preprocessing authenticate each FASTQ as they decode it.
The separate pre-decode digest passes are gone. A parser failure can occur
before EOF, so it rechecks the witnesses and preserves the typed input-change
error for a malformed replacement. Verification before publication still
checks the current files.

In three trials per mode on journaled HFS+, a 10,000-pair fixture used
442,841 fewer FASTQ hash bytes for quantification and 874,646 fewer with
preprocessing. The decode counts, abundance digests and scientific request
digests matched. The net change was 30 Rust lines including tests.
All 125 focused tests passed, including exact scientific output identity.
The 24 reader and mapping cases also passed after the final adjustment.
[Verified FASTQ decode measurements](../../bench/baselines/2026-11-23-verified-fastq-decode.json)

Owned quantification sizes the decoder by probing two bytes per lane and
checks the stream against the FASTQ digest already bound to the request.
The request binding verifies the consumed and retained inputs once before
writing the producer manifest. The mutation test checks both valid and
malformed same-size replacements against the original request digest.

Three interleaved HFS+ trials per build used the same 10,000-pair fixture.
Quantification's FASTQ hash volume fell from 6,199,774 to 4,871,251 bytes,
or 14 to 11 times the input size on that filesystem. With preprocessing,
the median fell from 19,297,392 to 18,001,977 bytes. The scientific request
and abundance digests and the decoder counts matched across both builds.
Median times were 287 to 272 ms for quantification and 1,448 to 1,443 ms
with preprocessing. The APFS counter gate still measured one hash pass
and one decode per FASTQ. All 113 focused tests passed, with a final
three-case rerun for publication, recovery and exact output identity.
Formatting and strict Clippy passed. The net change was 73 Rust lines.
[Quantification request input measurements](../../bench/baselines/2026-11-23-quant-fastq-request-witnesses.json)

Quantification uses one FASTQ registry observation for mapping and request
construction. Quantification and preprocessing use the original-read
digests from source verification. The preprocessing decoder authenticates
the bytes against those digests as it consumes each lane. Both stages check
for retained results before verifying the source for a historical lookup.
Publication revalidates the current source and request.

Three interleaved debug trials per build on HFS+ used the same 10,000-pair
fixture and fresh coarse timestamps. Median FASTQ hash volume fell from
4,871,251 to 3,099,887 bytes for quantification and from 18,001,977 to
9,599,034 bytes with preprocessing. SQLite statements fell from 541 to 530
and from 909 to 872 respectively. Abundance and quantification request
digests matched in all trials. Each stage decoded each of its inputs once
and wrote no decoded scratch.
[FASTQ catalog and digest measurements](../../bench/baselines/2026-11-23-quant-fastq-registry.json)

Quantification reads the trimmed FASTQ digests under the same pin that verifies
the preprocessing generation. The decoder checks the selected digest as it
consumes each file. Reuse checks the preprocessing payload after it finds
matching counts, so a new run skips that preliminary verification.

Three interleaved HFS+ trials per build measured fresh preprocessing and
quantification, then separately measured a new strand request against retained
trimmed reads. Median FASTQ hashing fell from 11.37 to 10.96 MB for the fresh
run and from 7.35 to 6.06 MB for the repeat. Hash volume varied with coarse
timestamp cache eligibility. Both sets reproduced the preprocessing request,
trimmed FASTQs, quantification request and abundance digests exactly. All 55
focused integration tests, formatting and strict Clippy passed.
[Trimmed-read verification measurements](../../bench/baselines/2026-11-23-verified-trimmed-inputs.json)

Fresh quantification takes the historical read lineage from the same
verified preprocessing seal as its trimmed FASTQ witnesses. This removes
a separate manifest read while preserving the original and trimmed input
witnesses when quantification runs after the original reads were pruned.

FASTQ retention reads the manifest fingerprint and consumed inputs from the
verified quantification seal, or the selected input binding on a reused
result. Storage verifies each removal and records the receipt before unlinking
the file. The command no longer hashes the FASTQ separately before that check
or reopens the quantification manifest to recover its fingerprint.

For a locally registered 10,000-pair library on journaled HFS+, three paired
debug trials saved a median of 442,841 FASTQ hash bytes with raw reads and
874,646 bytes with preprocessing. Those savings equal one read of the files
removed in each mode. The preprocessing trials varied with coarse timestamp
cache eligibility, and median wall times were within 10 ms across builds.
Scientific requests, abundance digests and decoder counts matched in each
mode. Every removal receipt named the correct count manifest and FASTQ digest.
[Retention counters and digests](../../bench/baselines/2026-11-23-fastq-retention-digests.json)

QC reevaluation, preprocessing publication, and historical preprocessing
selection authenticate the report bytes they decode against the registered
digest. Publication and historical selection share the bypass policy in
the eligibility assessment. The admitted parser rejects a valid JSON
replacement with the same byte length.

Four interleaved HFS+ reevaluations per build removed one digest of the
2,214-byte QC report per command. All trials preserved the report digest,
eligibility decision ID, and fingerprint. The final 48 focused tests
passed, including exact scientific output identity. Formatting and strict
Clippy passed for the affected packages.
[QC report read measurements](../../bench/baselines/2026-11-23-qc-report-witness.json)

Recovery of locally registered FASTQs records the digests captured while
validating complete lanes, including both mates and concatenated gzip members.
The recovery planner uses those digests for its input observations. The
execution worker verifies the inputs it consumes.

In three paired HFS+ trials, a new strand request against an already quantified
10,000-pair library hashed 8,413,979 FASTQ bytes, down from 12,842,389. The two
paired APFS trials measured 442,841 bytes in both builds. Recovery inputs,
quantification requests, and abundance digests matched. Both builds opened
six decoders per command and wrote no decoded scratch.
[Local FASTQ recovery measurements](../../bench/baselines/2026-11-23-local-fastq-recovery-witnesses.json)

Reconciliation now checks for reusable historical counts before constructing a
recovery plan. After history lookup, it checks the current inputs again under
run exclusion and constructs and publishes the plan there when needed.

A new strand request for the same 10,000-pair fixture opened four decoders,
down from six, on HFS+ and APFS. HFS+ hashing fell from 8,413,979 to
7,971,138 FASTQ bytes. Reselecting the first count request on APFS opened
zero decoders, down from two, and restored the original generation. The
recovery inputs, request digests, and abundance digests matched across builds.
All 64 focused integration tests passed, including exact scientific output
identity. Formatting and strict Clippy passed.
[Recovery planning measurements](../../bench/baselines/2026-11-23-deferred-recovery-planning.json)

Read-source recovery uses one bounded verification of the selected archive and
extraction. Direct downloads verify their seal and read registered outputs
under the same pin. The extraction guard checks the archive, tool and FASTQ
lineage through publication. In the single-end and paired mock SRA fixtures,
warm quantification used 755 and 807 SQLite statements, down from 781 and 833.
Both commands reused the existing count request and abundance checksum with
zero decoder opens, archive transfers or extraction attempts.
[SRA source recovery counters](../../bench/baselines/2026-11-23-sra-source-single-verification.json)

An external abundance declaration computes the TSV digest while parsing the
same stream. The reader checks the file identity and length before returning
the declaration's witness. Transcript validation consumes each expected
transcript once. Subsequent verification matches the declared digest against
each source and uses the caller's cancellation fence.

Three paired debug setups on APFS used the 12-library `matrix-ci` fixture.
The median sum of declaration times fell from 409 to 350 ms. Both builds
recorded 12 whole-file digests and 4,571,197 SHA-256 bytes during declaration.
All 12 request and abundance digests and all six downstream DE output
digests matched. The 20 focused tests passed, including mutation during
parsing, cancellation, scientific output identity, and strict export.
Formatting and strict Clippy passed for the affected crates.

DE and design-checked export now hash the original samplesheet as the TSV
parser consumes it. An admitted length must match before parsing begins,
and the checked reader rejects a changed source. Filtered metadata still
rechecks the original before replacement. Local analysis reuse verifies the
source during copy and immediately before reattaching the generation.
Staged and installed observations retain their independent digest checks.

Three paired HFS+ trials used 12 samples and a 393,419-byte samplesheet.
Median SHA-256 bytes outside the separately measured reference-index and
HDF5 categories fell by 778,908 for fresh DE, 2,361,496 for DE reuse, and
787,227 for design-checked export. Index and HDF5 rereads varied with
timestamp eligibility. Median wall time moved by at most 1.1% across the
three commands. The DE request, five HDF5 payloads, and both exported count
tables matched exactly. The batch adds four Rust lines. All 61 focused tests
passed, including exact pipeline identity, source growth, and metadata
reuse. Formatting and strict Clippy passed for the affected crates.
[Samplesheet measurements](../../bench/baselines/2026-11-24-samplesheet-read-and-reuse.json)

### Reuse producer digests during publication planning

DE and correlation use producer witnesses to size known payloads and shared
views. After the resource wait, the admitted inventory authenticates those
files. Shared view preparation and generation sealing still check their
input bytes. The request descriptor carries the digest computed during its
atomic write into the seal.

Three debug trials per build on journaled HFS+ used the 12-library
`matrix-ci` fixture. Median SHA-256 bytes fell by 0.87 MiB for local
normalization, 36.32 MiB for shared DE, and 3.99 MiB for shared correlation.
Total hash volume varied with timestamp eligibility. The corresponding
HDF5-specific savings were 0.80, 5.04, and 1.40 MiB. All three request
digests and all 21 scientific output digests matched across every trial.
The request descriptors also matched their own sealed digests.

Formatting, strict workspace Clippy, and 50 focused tests passed. The
tests covered same-size payload changes during the capacity wait, shared
publication rollback and retry, and exact scientific output identity.
[Publication measurements](../../bench/baselines/2026-11-24-analysis-publication-hashing.json)

## WP1.3 Single-pass FASTQ validation

Quantification feeds mixed codecs and multiple lanes through bounded
normalization buffers. It preserves record order, checks shape before
handoff to `FastqReader`, and verifies paired lane record counts and ordered
identifier digests before publishing. Quantification admission accounts for
record buffers in memory and reserves disk for outputs. The CLI fixture checks
zero staging bytes for a three-lane run. A paired fixture exercises both
codecs, CRLF, missing final newlines and a same-size mate identifier change.

Three interleaved release trials per build used the two-thread `micro-ci`
paired inputs with CRLF and missing final newlines. Temporary FASTQ writes
went from 52,906,680 bytes to zero. The FASTQ pass counter dropped from 36 to
24 by removing the read of the normalized temporary files. Each run decoded
the same 107,733,312 gzip bytes. Median wall time fell from 1.089 to 0.997
seconds, the six abundance digests matched, and peak RSS stayed near 109 MB.
Thirty-nine focused stage tests, five CLI tests, formatting, and strict
Clippy passed. [Benchmark trials](../../bench/baselines/2026-11-20-quant-streamed-lanes.json)

Quantification can now admit a run using the index layout, the mapper's fixed
batch sizes, and a 64–256-base sequence envelope. FASTQ validation runs during
mapping, with borrowed decoder buffers for complete LF records. RNAA checks
the combined decoded-byte limit across both mates and reports reader errors
even if the mapper reports a paired queue mismatch. Reads outside the envelope
release the streaming reservation and retry with the exact decoded estimate.
Runs whose streaming estimate exceeds the configured memory use exact
admission up front. Both paths retain the engine's batch and record order.

Three interleaved release trials per build covered the paired `micro-ci`
fixture and its CRLF variant with missing final newlines. Each fixture dropped
from 24 decoder opens to 12 and halved gzip decode bytes. Temporary writes
were zero on both builds. Median wall time fell from 0.986 to 0.964 seconds
for LF and from 0.995 to 0.964 seconds for CRLF. All six abundance digests
matched in each fixture, and median peak RSS remained near 109 MB. The new
tests cover the aggregate decoded cap across mates and exact admission for a
400-base input. Fifty focused tests, formatting, and strict Clippy passed.
[Benchmark trials](../../bench/baselines/2026-11-20-quant-one-decode.json)

Exact admission for quantification outliers still uses decoded preflight.
See [ADR 0002](../../docs/adr/0002-upstream-requests.md).

Quantification now tries a single mapper batch when the usual streaming
reservation exceeds the pool's memory limit. The reader can grow the claim
before passing additional records to the mapper. Streaming estimates use the
encoded-byte ceiling, and configured group caps still apply to both mates.
With two threads and 350 MiB, six paired libraries sliced to the first 3,000
fragments of each pinned `micro-ci` sample went from 24 decoder opens to 12.
Decoded gzip bytes halved from 15,813,360 to 7,906,680. Both runs wrote zero
temporary FASTQ bytes and produced six identical abundance digests. The debug
runs took 1.145 s and 1.009 s, with peak RSS near 127 MB. Nine focused tests
passed, including exact output identity, paired and mixed lane admission,
aggregate decoded limits, and malformed-record handling.
[Benchmark results](../../bench/baselines/2026-11-21-quant-one-batch-admission.json).

The public yeast benchmark uses single-end reads up to 301 bases. Streaming
now allows 1–384 bases for single-end input while the paired allowance stays
64–256. Single-end mapping batches a fixed number of records. Paired
sampling groups several batches and uses the lower length bound to size its
reservation. If the engine-wide fragment allowance overestimates equivalence
class memory, RNAA uses the encoded source size to select a smaller attempt.
The decoder enforces that fragment count before handoff and retries with
exact admission if a valid input exceeds the count. The `micro-ci` gate now
allows one FASTQ decode per file and zero temporary writes for `quant-only`.

Quantification also derives a streaming allowance from the file sizes of
plain FASTQ inputs or a configured decoded-byte cap. Sequence and quality
consume at least two decoded bytes per base. The normalizer enforces the
byte and record bounds before the mapper appends to a packed batch. When
both estimates fit, the broader sequence range is used if its run memory
estimate is at most the conventional estimate.

The CLI fixture measured four decoder opens across four inputs with a
301-base or 400-base plain read and verified the published generation.
The uncapped gzip fixture with a 400-base read exercised exact admission.
Seventeen focused tests passed, including the public yeast comparison and
the committed scientific output digests. Formatting and strict Clippy for
the touched crates passed.

Quantification now shares preprocessing's structural Deflate expansion
bound. The encoded length bounds plain, gzip, mixed, and multi-member
inputs alongside any configured decoded limit. If the corresponding
mapping estimate fits and is competitive with the conventional estimate,
RNAA enforces the byte bound while parsing each mate and across the whole
library. A 400-base read split across two gzip members now quantifies
without a preflight decode. Larger allowances can still require exact
admission.

The debug `micro-ci` counter gate measured 12 decode opens across 12 inputs
and zero temporary writes. All six abundance digests matched the earlier
one-decode benchmark. Seventeen focused tests passed, including the decoded
limit, the preprocessing admission handoff, and the committed scientific
outputs. Formatting and strict ingestion Clippy passed.
[Counter run](../../bench/baselines/2026-11-21-quant-deflate-bound.json).

Preprocessing now passes caller-owned lane streams to the vendored fasterp
native engine. The reader validates gzip, record shape and ordered mate
identifiers during consumption. Streaming admission bounds record size,
memory, and compressed output before the engine starts. Runs that exceed the
initial estimate or cannot obtain its reservation use exact sizing. Both
paths track decoded bytes across mates, retain the configured caps and
write gzip directly. A retry discards the partial output directory.
The mixed-lane CLI fixture exercises streaming admission, and the long-read
fixture verifies that an exact retry publishes one complete result.
Two interleaved debug trials per build on paired `micro-ci` with two threads
reduced preprocessing plus quantification from 36 to 24 FASTQ decoder opens.
Median wall time fell from 16.81 to 12.39 seconds and median peak RSS fell
from 151.2 to 134.7 MiB. All 12 decoded trimmed files and six abundance HDF5
digests matched. Neither build wrote temporary FASTQ data on this fixture.
[Benchmark trials](../../bench/baselines/2026-11-21-preprocess-streaming.json)

Focused checks passed for 21 FASTQ and preprocessing unit tests, 19 CLI
integration tests, and nine vendored fasterp native tests. Formatting and
strict Clippy passed for the affected crates.

Preprocessing now budgets position statistics and report arrays by sequence
length. The record allowance covers headers, sequence and quality bytes
separately, with one extra byte for a missing final newline. This extends
the streaming path to a 4 KiB wire record within the previous cycle budget.
The boundary test streams a 2,044-base read after 1,500 short reads and
checks the complete ordered output. A larger record exercises exact
admission and checks that the restarted attempt leaves one complete output.
On paired `micro-ci`, preprocessing and quantification together opened
24 FASTQ decoders and wrote zero temporary bytes. The 12 decoded trimmed
FASTQs and six abundance files matched the previous benchmark digests.
Seven focused ingestion tests and six CLI integration tests passed,
along with formatting and strict ingestion Clippy.
[Counter run](../../bench/baselines/2026-11-21-preprocess-cycle-estimate.json).

Preprocessing now grows its active engine reservation when an accepted
record exceeds the initial record or decoded-byte allowance. Growth happens
before the native parser receives the record. A denied increase releases
the existing reservation and discards staged output before exact admission.
Focused tests streamed a late 2,200-base read and a gzip input that expands
past the initial 16 MiB allowance. A tighter memory limit exercised the
exact retry and produced a single complete output. The paired `micro-ci`
run used 24 decoder opens across raw and trimmed inputs and wrote no
temporary decoded FASTQ. All 12 trimmed FASTQ and six abundance digests
matched the previous run. Nine unit tests, seven CLI integration tests,
formatting, and strict ingestion Clippy passed.
[Counter run](../../bench/baselines/2026-11-21-preprocess-adaptive-admission.json).

Preprocessing now reserves record buffers and position statistics separately.
It expands the statistics allowance as longer sequences arrive, before the
engine accepts them. A regression test processes 100-base reads with large
headers in a 160 MiB pool. In an isolated two-thread run on the first 3,000
paired fragments of a pinned `micro-ci` sample, a 192 MiB pool went from four
decoder opens to two. The decoded trimmed mates matched byte for byte. In a
512 MiB pool both builds streamed, and the engine reservation fell from
225.7 MiB to 169.6 MiB. The 12 focused tests covered output identity, long
and short records, gzip expansion, exact retry and cancellation.
[Raw counters and digests](../../bench/baselines/2026-11-21-preprocess-sequence-admission.json).

Both quantification admission modes now use the checked reader, including
exact decoded-size and record-shape enforcement. The separate mapper adapter
and temporary FASTQ materialization API were removed, along with 473 workspace
Rust lines. Extraction still checks that its emitted FASTQs are plain and
LF-terminated. The paired `micro-ci` quantification run passed the counter gate
at one decoder open per input and zero temporary bytes, and reproduced all six
abundance HDF5 digests from the one-decode benchmark. The 124 focused unit and
integration tests covered extraction, download, quantification, preprocessing,
retention and committed scientific outputs. Formatting and strict Clippy passed.

Quantification can now widen its read-length and fragment bounds while
mapping. The checked reader holds the prefix that crossed the current bound
until the existing run reservation covers it. Both mates share that
reservation, and kallistors keeps its existing batches and sampling order.
If the pool denies growth, the streaming attempt releases its run claim
before exact admission. The packed span check also accounts for runs with
fewer fragments than a full parser batch.

The late-read fixture mapped 8,001 gzip records, including a final
1,000-base read, with one decoder open per input and a manifest matching
the live reservation. Paired `micro-ci` used 12 decoder opens and zero
temporary bytes and reproduced all six abundance digests. Ten unit tests,
eight CLI integration tests, formatting, and strict ingestion Clippy passed.
[Counter run](../../bench/baselines/2026-11-21-quant-adaptive-admission.json).

Paired-end quantification now bounds the interior parser batches in a
sampling job by the job's shared 8 MiB sequence window. The two batches
that can straddle its boundaries retain their full allowance, and the
estimate covers preallocated buffers and producer queues. The 1 GiB
mixed-length fixture mapped 12,002 pairs, including late 40- and 1,000-base
reads. Decoder opens fell from nine to five across its paired and single-end
runs. The paired `micro-ci` benchmark opened 12 decoders, wrote zero
temporary decoded bytes, and matched all six abundance digests. It reserved
550.1 MiB for the index and one active run, with a process peak of 127.9 MiB.
Ten unit tests, nine CLI integration tests, formatting, and strict ingestion
Clippy passed.
[Counter run](../../bench/baselines/2026-11-21-quant-paired-window.json).

Mixed FASTQ groups now apply the Deflate expansion factor only to gzip
files. Input capture identifies each file from the prefix authenticated by
its digest. Cold capture reads the prefix during hashing, and a warm capture
reads it through the verified descriptor. Preprocessing and quantification
both use the resulting decoded bound. The mixed plain/gzip CLI fixture
mapped 401 records with a 224 MiB pool, reducing decoder opens from seven
to five across its five inputs. The paired `micro-ci` run matched all six
abundance digests and kept the same 12 decoder opens, zero temporary bytes,
and 8,479,566 FASTQ bytes hashed as the previous run. Forty-one focused unit
tests and 34 CLI integration tests passed, including extraction and
scientific output identity. Formatting and strict storage and ingestion
Clippy passed.
[Counter run](../../bench/baselines/2026-11-21-quant-mixed-encoding.json).

Preprocessing can start with 64 KiB batches and a 150-cycle statistics
allowance when the usual 256 KiB batches cannot obtain a reservation. It
grows the allowance before fasterp receives longer reads. In a 145 MiB pool,
the 1,000-read long-header fixture switched from exact sizing followed by
processing to streaming in one pass, with byte-identical decoded output.
The existing long-read fixture still exercises exact sizing after denied
growth. Eleven ingestion tests and eleven CLI tests passed, including the
committed scientific output digests, along with formatting and strict
ingestion Clippy.

Quantification now counts sequence bytes per mate in each fixed-size mapper
batch. The checked reader grows the packed storage allowance before passing
an over-budget record to the mapper. The longest read still sets the bound
for mapper scratch memory. A fixture with 8,001 gzip reads, including one
late 1,000-base read, mapped in one pass in a 288 MiB pool. The lane fixture
also checks batch counting across a lane boundary, CRLF normalization, and
a missing final newline.

The debug `micro-ci` counter gate passed with 12 decoder opens across 12
inputs, zero temporary decoded FASTQ bytes, and all six abundance digests
matching the previous benchmark. The 157 ingestion tests and 11 CLI tests
passed, including the exact scientific output fixture. Formatting and
strict ingestion Clippy passed.
[Counter run](../../bench/baselines/2026-11-23-quant-packed-window.json).

Quantification and preprocessing bound individual record storage by the
largest captured lane. Cumulative decoded and mapper batch allowances
still cover the complete library. In a 224 MiB pool, the 13-file fixture
with 20,002 reads in its largest library went from 23 decoder opens to
13. The published generation verified. The checked reader also rejects
growth beyond the captured lane bound. The source-growth test exercises
both exact and streaming admission. The debug `micro-ci` counter gate
recorded 12 decoder opens, zero decoded staging bytes, and six unchanged
abundance digests. The 157 ingestion tests and 12 CLI tests passed, along
with formatting and strict ingestion Clippy.

Quantification can start with a 4 KiB record allowance when the proven
maximum will not fit. Before copying a bounded line chunk, the parser
admits its projected record size. A denied growth request leaves the scratch
buffer untouched. A 25,001-read lane with a late 48 KiB header streamed in a
224 MiB pool, reducing decoder opens from five to four across the four-file
fixture. The published generation verified. The debug `micro-ci` gate
recorded 12 decoder opens, zero temporary FASTQ bytes, and six matching
abundance digests. The 158 ingestion tests and 16 CLI tests passed, along
with formatting and strict ingestion Clippy.

Preprocessing now charges the checked reader for its current record allowance
and expands the claim before copying a line that needs more space. The same
normalizer estimate is used by quantification and exact preprocessing. The
1,001-read regression with a late 48 KiB header streamed in a 125 MiB pool
with identical decoded trimmed reads. The compact batch fixture also streamed
at 115 MiB. An isolated gzip copy of the late-header fixture opened one
decoder, wrote zero temporary FASTQ bytes, and matched the input's decoded
digest. The 159 ingestion tests and 12 CLI tests passed, along with formatting
and strict ingestion Clippy.
[Counter and memory measurements](../../bench/baselines/2026-11-23-preprocess-buffer-admission.json).

Preprocessing waits for a compact streaming reservation when competing
claims occupy CPU or memory. The pool returns later disk refusals to the
caller so exact sizing can still reduce the disk promise. With an external
memory claim held, a cancelled CLI run now reports zero decoder opens,
down from one. Releasing the claim let a fresh invocation decode the raw
and trimmed inputs once each and verify both published generations. The
28 storage, 11 ingestion, and 15 CLI tests passed along with formatting and
strict storage and ingestion Clippy.

Source capture and index inspection now reserve for fixed buffers and the
lane inventory. Exact sizing reserves and enforces a line allowance bounded
by the captured lane. With a 64 MiB configured line limit, the old planning
request was 1,040 MiB. The one-read fixture now preprocesses and quantifies
within 224 MiB, decoding the raw and trimmed files once each and writing no
temporary FASTQ bytes. Both published generations verified. The long-read
fallback fixture also completes exact sizing with the wider configured limit.
The 158 ingestion and 16 CLI tests passed, along with formatting and strict
ingestion Clippy.

Download publication sizes its line allowance from the largest cached lane.
A two-byte probe distinguishes plain FASTQ from gzip, including gzip under
a plain filename. The decoder enforces the admitted line allowance and
authenticates the complete encoded files before publishing. A mixed-codec
download with a 64 MiB configured line limit previously failed admission and
now publishes within 112 MiB, with two HTTP GETs, two decoder opens, unchanged
encoded files, and a verified generation. The 158 ingestion and 15 CLI tests
passed, along with formatting and strict ingestion Clippy.

Compact paired quantification starts with one parser batch and budgets the
sampling window from the shortest read seen as the stream grows. The checked
reader admits any increase before handing a shorter read to the mapper. The
compact record buffer also grows before copying a larger record.

The previous streaming attempt for 120,000 fragments with paired 150-base
reads fell back to exact sizing in a 320 MiB pool. The revised run decoded
each mate once. Decoder opens fell from nine to five across the paired
library and three single-end fixtures. Both builds wrote zero temporary
FASTQ bytes and registered the same abundance HDF5 digest. All 33 focused
tests passed, including index cache reuse after restart and exact scientific
output identity. Formatting and strict ingestion and CLI Clippy passed.
[Compact paired quantification counters](../../bench/baselines/2026-11-23-quant-compact-paired.json)

Paired admission now sums the two minimum read lengths when sizing the
sampling window and accounts for packed buffer growth separately for each
mate. Both the exact sizing pass and the streamed reader enforce the
mate-specific bounds. The published FASTQ summary retains its existing
fields.

The 120,000-fragment fixture with 50- and 250-base mates streamed under a
320 MiB cap after the baseline run at 512 MiB. Its run claim fell from
463.0 to 280.5 MiB. For 24,000 fragments with 50- and 400-base mates, the
mapper streamed under 380 MiB while the run at 512 MiB had needed exact
sizing. Decoder opens across the project fell from nine to five. Three
opens came from unrelated single-end inputs. Both paired cases preserved
their abundance digests and wrote zero decoded temporary bytes.
[Asymmetric paired quantification measurements](../../bench/baselines/2026-11-23-quant-asymmetric-pairs.json)

When quantification falls back to exact sizing, its scan records the largest
packed sequence span per mate on the mapper's batch boundaries. The mapping
reader enforces that span before forwarding the record that would exceed it.
A same-size reorder that concentrates long reads in one batch now reports
`InputChanged`.

A 36,001-fragment paired fixture with 50- and 350-base mates and one 1,100-base
read reaches exact admission in a 375 MiB pool and publishes a verified
abundance generation. It opens nine FASTQ decoders across the project,
including three unrelated single-end files, and writes zero decoded temporary
bytes.

The follow-up charges the first packed-buffer growth at double the initial
capacity when the batch fits after one growth. The 36,001-fragment fixture now
streams at the same pool limit. It opens five decoders across the project,
including the three single-end files. The abundance digest matches and decoded
temporary bytes remain zero. One debug command per build measured 1.15 s
before and 0.73 s after. The conservative upper bound still applies when a
batch can grow beyond the first doubling. All 48 focused tests passed,
including exact scientific output identity. Four `micro-ci` quantification and
preprocessing probes fit at 1.81–4.66× peak RSS.
[Packed-buffer measurements](../../bench/baselines/2026-11-23-quant-packed-first-growth.json)

Quantification now replaces the initial guess with the observed minimum length
of each mate when its streaming bounds change. A shorter mate read must pass a
new admission check before entering the mapper. At 340 MiB the same 36,001-pair
fixture now streams in five decoder opens, down from nine. Its reserved run
memory is within 38 KiB of the exact sizing result. The abundance digest
matches and decoded temporary bytes remain zero. In one debug comparison, wall
time fell from 1.25 to 0.75 s. The mixed-length regression includes both a late
shorter read and a late longer read.
[Observed mate-length measurements](../../bench/baselines/2026-11-23-quant-observed-mate-length.json)

Exact FASTQ sizing records the largest wire record for each mate.
Quantification grows only the affected reader's scratch allowance before
copying a larger record. Exact decoding also rejects a changed record that
exceeds its mate's original allowance. The published summary keeps the
same aggregate fields.

A single-thread debug sweep used one `micro-ci` library with a 3 MiB
description appended to the last R1 header. The first passing pool size
tested in the baseline was 275 MiB. The updated build passed at 248 MiB.
At 248 MiB, decoder opens fell from four in the refused attempt to two in
the successful run, and gzip bytes fell from 22,074,909 to 11,963,509.
At the common 288 MiB pool size, the run reservation fell from 230.1 to
210.1 MiB. Both builds opened each mate once and wrote zero decoded scratch
bytes. The abundance HDF5 digest matched across the successful pool sizes
and builds. The single measured command at 288 MiB took 620 and 566 ms.
All 56 focused tests passed, including scientific output identity, paired
preflight mutation rejection and preprocessing limits. Formatting and
strict Clippy passed.

Quantification now caps live packed-read memory by the number of batches
the admitted library can supply, with space for EOF probes and transient
reader allocations. The checked reader admits growth before releasing
additional records to the mapper. The same cap applies to exact sizing.

Two-thread APFS debug sweeps covered three paired `micro-ci` sizes. All
successful runs opened each mate once, wrote zero decoded scratch bytes,
and matched the abundance HDF5 digest for their input.

| Pairs | Pool that now completes | Baseline outcome in that pool | Mapping reservation at a common 350 MiB pool | Peak RSS at 350 MiB |
|---:|---:|---|---:|---:|
| 3,000 | 255 MiB | Refused after two decoder opens | 221.4 → 206.2 MiB | 115.6 → 115.6 MiB |
| 6,001 | 275 MiB | Refused after four decoder opens | 236.6 → 210.0 MiB | 116.1 → 116.0 MiB |
| 20,000 | 280 MiB | Refused after four decoder opens | 270.8 → 221.4 MiB | 118.9 → 118.9 MiB |

Three isolated paired runs of all six `micro-ci` libraries used a 512 MiB
pool, four CPU slots and two threads per run. Median command wall time
fell from 2.09 to 1.50 seconds, and median whole-process peak RSS rose
from 126.6 to 200.2 MiB. Both builds opened 12 decoders, decompressed
52,906,680 gzip bytes, and wrote zero decoded scratch bytes in every
trial. All six abundance digests matched.

The new one-batch regression checks that extra parallel workers do not
multiply the packed buffer allowance. All 25 focused tests passed,
including exact scientific output identity. Formatting and strict
ingestion and CLI Clippy passed.

When each sequence fits in the initial packed buffer, the quantification
estimate uses the mapper's capacity doublings beyond its first expansion.
A single append larger than the initial allocation still uses the wider
growth bound. Both calculations include the parser's temporary newline.

Three paired APFS debug trials used 24,000 paired fragments and two mapper
threads. R1 stayed at 100 bases and R2 grew from 100 to 900 bases after
12,000 fragments. With a 344 MiB pool, decoder opens fell from six to two,
decompressed bytes from 75,798,128 to 29,593,780, and median runtime from
1.81 to 0.79 seconds. Median peak RSS fell from 138.4 to 131.8 MiB. The
streaming claim was 284.5 MiB, compared with 269.2 MiB for the baseline's
exact sizing fallback. At a common 512 MiB pool, both builds streamed and
the run claim fell from 318.8 to 284.5 MiB. All eight runs reproduced the
same abundance digest and wrote zero decoded staging bytes. All 18 focused
tests passed, including exact scientific output identity. Formatting and
strict Clippy passed.

Quantification now estimates decoded bytes and the largest lane by mate.
The smaller mate and the configured group limit cap the fragment allowance,
including when a run grows its reservation during mapping.

Three paired APFS debug trials used 400 plain pairs with 40-base R1 reads
and R2 reads that grew from 100 to 4,000 bases after the first 100 pairs.
In a 512 MiB pool with two mapper threads, the mapping reservation fell
from 218.8 to 207.4 MiB. Median wall time was 314 versus 281 ms, and
median peak RSS was 116.4 versus 116.1 MiB. In a separate 258 MiB trial
both builds used a 207.4 MiB reservation. Each run opened one decoder per
mate, wrote no decoded scratch, and produced the same HDF5 abundance
digest. All 24 focused tests passed, including exact scientific output
identity. Formatting and strict ingestion and CLI Clippy passed.

Quantification can start with one record when the memory pool cannot admit
the parser's usual starting batch. This keeps the fixed buffers reserved and
grows the equivalence-class estimate before admitting each larger observed
shape. A short library can now stream even when each read maps to many
transcripts and a full batch would overstate the number of live classes.

Three paired APFS debug trials used four 100-base read pairs, 1,024 identical
transcripts, two mapper threads, and a 352 MiB pool. Opening the decoders fell
from four times to two, and decompressed bytes fell from 3,408 to 1,704.
Median runtime fell from 150 to 137 ms, with median peak RSS near 110 MiB in
both builds. The final mapping claim was 281.2 MiB in both builds.
The abundance and request digests matched, and no decoded scratch was written.
All 55 targeted tests passed, including malformed-input checks and exact
scientific output identity.
[Measurement record](../../bench/baselines/2026-11-23-quant-first-record.json)

DE and correlation copy request metadata through the verified source
reader, preserving the expected digest at the installed path. The later
input check authenticates that path before execution and publication.
Retained reuse evidence checks the known digest at both staging and
installation. A regression covers same-size rewrites of the source and
installed copy and confirms that a rejected copy preserves the prior file.

Three paired debug trials on journaled HFS+ used `matrix-ci` and a 98,508-byte
sample sheet. Median SHA-256 volume fell by 440,349 bytes for fresh DE and
395,113 bytes for fresh correlation. Reuse saved 472,143 and 296,605 bytes,
respectively. All sixteen recorded output digests and both scientific request
digests matched across builds. Median fresh DE wall time was 1.44 seconds
before and 1.55 seconds after. Fresh correlation rounded to 1.20 and 1.19
seconds. Twenty-nine targeted tests passed.
[Metadata copy measurements](../../bench/baselines/2026-11-23-analysis-metadata-copy.json)
[Updated Rust call](../../docs/adr/0031-copy-verified-analysis-inputs.md)

Private analysis requests now deserialize through the verified artifact
reader in one pass. The reader enforces the witnessed size and authenticates
the full stream before the decoded request can be used. Tests cover valid
and malformed same-size rewrites with digest caching disabled. Reload
continues to check the scientific request key and input witnesses.

Five paired APFS debug trials loaded a 4,035,965-byte correlation snapshot
for 2,048 samples and 128 batch coefficients. With the digest cache disabled,
each reload fell from two hashes to one and from a median 259 to 238 ms.
Warm reloads used zero hashes and rounded to 208 ms in both builds. The
scientific request and model digests matched across all trials.
Fifty-three focused tests passed, including exact pipeline output identity,
along with formatting and strict Clippy for the affected packages.
[Frozen request reload measurements](../../bench/baselines/2026-11-23-frozen-request-reload.json)

Preprocessing now limits the combined payload of in-flight batches to the
decoded input bytes and the number of complete records that can fit in
those bytes. The per-batch buffer and report-cycle limits still apply.

In three paired APFS debug trials, a single-end fixture with 1,500 short
reads and a final 8,000-base read used one decoder at 242 MiB, down from
three. A paired fixture with a late 4,000-base read used two decoders at
256 MiB, down from six. At 320 MiB that paired fixture still used two
decoders and its reservation fell from 260.9 to 252.9 MiB. All decoded
trimmed digests matched. Measured peak RSS stayed below 28 MiB. The 240 MiB
single-end regression still exercises exact sizing and verifies complete
trimmed output. All 15 focused tests passed, including scientific output
identity. Formatting and strict ingestion Clippy passed.
[Preprocessing batch measurements](../../bench/baselines/2026-11-23-preprocessing-live-batches.json)

The streaming preprocessor sizes a single batch for groups whose decoded
upper bound is between one and two default batches. It also starts with a
128-byte record estimate and grows the reservation before a shorter record
enters the batch. At 239 MiB the same late 8,000-base fixture fell from three
decoder opens to one. Median time across three paired debug trials fell
from 135 to 94 ms. At 512 MiB the same fixture used one decode in both
builds and took 79 and 86 ms respectively. The streaming claim was
238.7 MiB in both pools. The trimmed bytes matched across all trials.
A larger fixture at 242 MiB still exercises exact sizing. All 18 focused
tests passed, including output identity, along with formatting and strict
ingestion Clippy.
[Single-batch preprocessing measurements](../../bench/baselines/2026-11-23-preprocessing-single-batch.json)

When a late record cannot fit the parallel preprocessing reservation, the
reader now stops submitting batches and waits for older batches to finish.
It retries the same reservation with one live batch before handing the
record to fasterp. The active readers and ordered output stay open. A
focused fasterp test covers draining and cancellation while permits remain
outstanding.

In three paired APFS debug trials at 242 MiB, the larger fixture with
2,500 short reads and a final 8,000-base read reduced decoder opens from
three to one. The pipeline reached three active batches before the limit
fell to one. The final reservation went from 240.3 to 238.2 MiB and median
time fell from 187 to 101 ms. At 512 MiB the window stayed at three and both
builds decoded once. All trimmed output digests matched. All 19 focused
tests passed, including exact scientific output identity. Formatting and
strict ingestion Clippy passed.
[Batch drain measurements](../../bench/baselines/2026-11-23-preprocessing-batch-drain.json)

The vendored parallel fasterp reader enforces the record size, minimum and
count promises while finding the four FASTQ lines. The decoded-byte limit
still applies per mate, paired identifiers still match before submission,
and the single-threaded reader keeps its existing guard. The last complete
record must satisfy the declared minimum even without a trailing newline.
All 27 focused tests passed, including exact scientific output identity.
Formatting and strict ingestion Clippy passed.

In three paired `micro/SYN0001` debug trials, the native preprocessing phase
for 200,000 pairs fell from 15.45 to 15.15 seconds with two threads and from
14.92 to 13.21 seconds with eight threads. Every run decoded each mate once
and reproduced both trimmed digests and the passing read count. At eight
threads median peak RSS rose from 75.2 to 77.5 MiB under the same 179.4 MiB
reservation.
[Parallel preprocessing reader measurements](../../bench/baselines/2026-11-23-preprocessing-parallel-record-reader.json)

Preprocessing starts with an empty batch and reserves for the first record
and each new minimum record size before handing the record to fasterp.
When the compact window cannot fit in the configured pool, preprocessing
can start with one 64 KiB batch. The 1,000-read compact fixture streams at
109 MiB, down from the previous 115 MiB test cap. The 2,501-read fixture
with a late 8,000-base read streams at 238 MiB, down from the previous
242 MiB cap. Both tests compare the complete decoded trimmed reads. The
69 focused ingestion and CLI tests passed, including scientific output
identity. The 10 preprocessing resource tests also passed with the tighter
compact fixture.

When the initial preprocessing disk reservation is refused, a small gzip
can start with the encoded size or 64 KiB, whichever is larger. The reader
grows the reservation before forwarding records beyond its decoded-byte
allowance. Exact sizing remains available if the compact claim or subsequent
growth is refused.

Three paired debug trials used `rnaa-bench preprocess` with two threads,
512 MiB of memory and 20–21 MiB of available disk after headroom on a
192 MiB APFS volume. The single-end and paired-end fixtures each had 8,000
100-base records per mate. Decoder opens fell from two to one for single-end
reads and from four to two for paired-end reads. Median wall time fell from
284 to 188 ms and from 532 to 344 ms respectively. The tighter initial
reservation required more SQLite statements as it grew, from 83 to 138 for
single-end reads and from 83 to 151 for paired-end reads. The roomy controls
used the same decoder counts and median times on both builds. All trimmed
digests matched, and all 38 focused tests passed, including exact scientific
output identity. Formatting and strict Clippy passed for the affected packages.
[Preprocessing disk measurements](../../bench/baselines/2026-11-23-preprocessing-compact-disk.json)

Preprocessing now admits each mate's FASTQ normalization scratch separately.
The reader charges the owning mate before copying a partial record or
forwarding a complete record. Exact admission also uses the measured
per-mate record lengths. The shared fasterp batch and disk estimates
still cover both inputs.

In three paired APFS debug trials, preprocessing 2,501 read pairs with
a 3 MiB header on the final R1 record opened two decoders at 232 MiB,
down from six. Median time fell from 356 ms to 159 ms and median peak
RSS fell from 46.7 MiB to 44.8 MiB. The reservation rose from 205.2 MiB
on the exact pass to 229.0 MiB on the stream. In the 320 MiB pool, both
builds opened two decoders and the claim fell from 269.0 MiB to 229.0 MiB.
Both decoded trimmed digests matched in every trial. The paired
regression checks the streaming model and reads back both trimmed FASTQs.
All 51 focused tests passed, including exact macOS pipeline output identity.
[Measurements](../../bench/baselines/2026-11-23-preprocessing-mate-scratch.json)

Recovery now checks the complete active lane group against the verified
download, extraction, or preprocessing inventory. It reads processing identity
from the sealed manifest shared with count reuse. Retained trimmed
requantification and reconstruction of a QC report from sealed original reads
each open one FASTQ decoder in their CLI fixtures and make no new HTTP
requests. A local registration without a producer still needs a planning scan.

Quantification, preprocessing and exact sizing now open each FASTQ through
its captured artifact witness. Lane completion authenticates the encoded
bytes read by the decoder before accepting record totals. The existing
publication check also catches changes after a lane finishes. A regression
opens a same-size replacement, reads altered bases, restores the original
file and requires the stream to report `InputChanged`.

All 47 focused tests passed, including the frozen output identity tests.
The `micro-ci` quantification counter gate on APFS measured 8,479,566 FASTQ
bytes hashed for 8,479,566 input bytes, 12 decodes for 12 files, zero private
copy bytes and 44 whole-file digests. Formatting and strict Clippy passed
for `rnaa` and `rnaa-ingest`.

When quantification cannot grow a speculative FASTQ allowance, it tries the
observed record and sequence bounds for the triggering mate. That estimate
keeps the maximum packed bytes from earlier batches, including buffers that
may still be in flight. It preserves the other mate's bounds and the shared
fragment allowance for paired libraries. Single-end libraries can restart
growth from the observed fragment count. Exact sizing remains available when
the observed shape cannot fit.

Three paired APFS debug trials used one 25,001-record FASTQ with a late 2 MiB
header, two mapping threads, and a 274 MiB pool. Decodes fell from three to
one and median command time fell from 398 to 290 ms. Growth used 1,236–1,239
SQLite statements, up from 1,022–1,023. The final mapping reservation stayed
at 223.3 MiB. The abundance and scientific request digests matched, and no
decoded scratch was written. The new CLI regression exercises the same
constraint with a one-transcript reference and 258 MiB. All 53 focused tests
passed, including exact scientific output identity. Formatting and strict
Clippy passed for the affected packages. The APFS `micro-ci` counter gate
passed with 12 decodes for 12 FASTQs, one hash pass per input byte, and no
decoded scratch.
[Observed buffer growth measurements](../../bench/baselines/2026-11-23-quant-observed-buffer-growth.json)

When record growth arrives in decoder-sized chunks, the reservation can
grow toward its usual doubling target within the configured capacity.
The pool still checks the padded allowance against live reservations and
can grant the smaller required allowance if it refuses the padded one.

Five paired APFS debug trials used the late 2 MiB header fixture with
a 274 MiB pool. SQLite statements fell from 1,285–1,287 to 601–604 and
median command time fell from 293.5 to 275.0 ms. The final mapping
reservation rose from 223.3 to 229.1 MiB, which filled the configured
pool together with the index. Both builds opened one decoder and wrote
zero decoded scratch. The abundance and scientific request digests matched.
The change added 26 Rust lines. All 53 focused tests passed, including the
existing long-header regression and scientific output identity. Formatting
and strict Clippy passed for the affected packages.
[Record reservation growth measurements](../../bench/baselines/2026-11-23-quant-record-reservation-growth.json)

Quantification refuses capacity before exact sizing when the resident index
and the smallest nonempty FASTQ allowance already exceed the pool. For
single-end streams, the observed prefix gives the same proof when a later
record forces growth. A run that reaches a mapper counter or packed sequence
limit also stops immediately. Inputs that could fit after measuring remain
eligible for exact sizing.

In three paired APFS debug trials, a paired 4,000-fragment library at 125 MiB
fell from two decoder opens to zero. At 224 MiB, a single-end library with a
late 10 MiB header fell from two opens to one, and gzip bytes decoded fell
from 14,687,368 to 3,322,507. Median command times fell from 85 to 46 ms and
236 to 117 ms, respectively. The first revised paired run took 1.45 s.
All runs reported resource refusal and published no generation. The regression
also checks the decoder counts and zero temporary writes.
All 51 focused tests passed, including exact macOS pipeline output identity.
[Measurements](../../bench/baselines/2026-11-23-quant-impossible-memory.json)

The observed-prefix capacity check now covers paired quantification. It
charges the triggering mate's observed record and batch requirements and
uses the smallest possible buffer and sampling costs for the other mate.
An incomplete first record supplies no sequence length. A prefix that
could fit still allows exact sizing.

An APFS debug sweep used 4,000 pairs with a 16 MiB description on the final
R1 record. At 288 MiB, both builds refused the run and published no
generation. Decoder opens fell from three to one and decompressed bytes
fell from 28,569,985 to 10,034,988. Four intermediate capacities still
needed a sizing scan before refusal. At 368 MiB, both builds opened each
mate once and wrote identical abundance files. No run wrote decoded
scratch. All 57 focused tests passed, including the exact scientific output
fixture and the paired capacity boundary. Formatting and strict Clippy passed.
[Paired capacity measurements](../../bench/baselines/2026-11-23-quant-paired-prefix-memory.json)

The checked FASTQ reader releases oversized description and separator
buffers after copying a record and releases a large refill buffer after
the mapper consumes it. The reservation allows five bytes of scratch per
byte of the largest record, down from ten, plus the existing fixed allowance
per mate. Tests check the buffer limits and confirm a late oversized record
still reaches the mapper intact.

Three APFS debug trials at each tested capacity used 4,000 pairs with a
16 MiB description on the last R1 record. The revised build completed with
one decode per mate at 288 MiB. The baseline refused at 288, 312, and
328 MiB and completed at 368 MiB. All 15 successful runs had the same
abundance and scientific request digests. No run wrote decoded scratch.
At 368 MiB, the mapping allowance decreased from 335.9 to 328.7 MiB.
The change added 43 Rust lines. All 100 focused tests passed, including
exact scientific output identity. Formatting, strict Clippy for the affected
crates, and the `micro-ci` quantification counter gate passed.
[Scratch admission measurements](../../bench/baselines/2026-11-23-fastq-normalizer-scratch.json)

Quantification bounds retained sequence and quality capacities by each mate's
largest sequence. The current record and refill still use the full record
length. The estimator uses the smaller of five record lengths and three
record lengths plus four sequence lengths, with room for line endings and
fixed decoder buffers. This change initially applied to quantification.

The APFS debug sweep repeated the 4,000-pair fixture with a 16 MiB description
on the final R1 record. One fresh project per build and capacity tested pools
from 232 through 288 MiB in 8 MiB steps. The first successful pool fell
from 288 to 256 MiB. At 288 MiB, peak reserved memory fell from 288.0 to
272.3 MiB. The 256 MiB success used 251.0 MiB of reserved memory and peaked
at 144.0 MiB RSS. All successful trials used one decode per mate, wrote no
decoded scratch and matched scientific request and abundance digests.
The 81 focused tests passed, including exact macOS output identity.
The `micro-ci` counter gate recorded one decode and one hash pass per FASTQ
and zero temporary writes. Formatting and strict Clippy passed.
[Per-capacity measurements](../../bench/baselines/2026-11-23-quant-retained-sequence-memory.json)

Quantification uses the resident index size for its initial and growing
FASTQ bounds. The index group separately admits the cold load before any
decoder opens. In three APFS debug trials on 20,000 pairs, cold commands at
152 and 160 MiB returned the same typed memory refusal with zero decoder
opens, down from two opens and 8,817,780 decoded bytes per run. At 176 MiB
both builds opened each mate once and produced identical abundance and
request digests. Median successful command times were 325 and 346 ms.

An integration fixture also reuses a resident index at 160 MiB and verifies
that it streams to the same abundance file. The net change was 23 Rust lines
including tests. All 61 focused tests passed, including the
exact macOS output fixture and the cold and resident capacity checks.
[Cold index admission measurements](../../bench/baselines/2026-11-23-quant-cold-index-admission.json)

Paired quantification shares observed bounds between mate readers. When one
mate reaches authenticated EOF, the other can request a smaller allowance
using that mate's final record count and maximum observed buffer sizes. When
both observed prefixes already exceed the capacity, quantification reports
resource refusal without reopening the lanes for exact sizing.

Three paired APFS debug trials per capacity used 20,000 read pairs with a
10 MiB description early in R1 and another on the last R2 record. At 304 MiB,
decoder opens fell from six to two and median elapsed time fell from 882 to
428 ms. At 256 MiB, both builds reported resource refusal and the revised
build opened two decoders instead of four. At 352 MiB, both opened each mate
once and median time moved from 428 to 435 ms. All 12 successful runs reproduced
the abundance and scientific request digests. None of the trials wrote decoded
scratch. All 84 focused tests passed, including exact macOS output identity.
Formatting and strict Clippy passed for the affected packages. The `micro-ci`
counter gate confirmed one decode and one hash pass per FASTQ with zero
decoded scratch writes.
[Paired read bounds measurements](../../bench/baselines/2026-11-23-quant-paired-observed-bounds.json)

Preprocessing now uses the same bound for retained sequence and quality
storage. At 192 MiB, the paired fixture with a late 3 MiB description moved
from exact sizing and six decoder opens to streaming and two opens. Gzip bytes
decoded fell from 12,526,494 to 4,211,151. The streaming claim was 188.5 MiB
against a 44.5 MiB process peak. At 512 MiB, both builds opened two decoders,
and the claim fell from 209.0 to 201.0 MiB. Both compressed FASTQ digests
matched across all 14 runs, with zero decoded scratch writes.
[Preprocessing measurements](../../bench/baselines/2026-11-24-preprocess-sequence-buffer-admission.json)

Paired preprocessing now reserves the batch bytes and report cycles from each
mate's own maximum record and sequence sizes. The native producer can cross
its batch target by one record in each mate, and the two read profiles grow
independently. Normalization and the output disk promise still account for
the full checked input.

In 44 serial APFS debug trials, each fixture used 2,501 read pairs and two
preprocessing threads. The fixture with a late 3 MiB R1 header preprocessed
at 176 MiB, down from 192 MiB among the tested capacities. At a common 192 MiB
it reserved 170.4 MiB, down from 188.3 MiB. At 256 MiB the new estimate kept
three batches live, up from one after the old claim drained, and the final
reservation rose from 214.0 to 225.7 MiB. At 512 MiB it fell to 256.3 MiB
from 279.2 MiB. The downstream mapper still refused the header fixture below
its separate 214.0 MiB minimum.

The fixture with a late 8,000-base R2 read completed at 256 MiB, down from
384 MiB among the tested capacities. At 384 MiB the reservation fell from
371.8 to 262.7 MiB. Every successful preprocessing run opened each mate once,
wrote no decoded scratch, and matched the request and both compressed and
decoded payload digests for its fixture. All 68 focused tests, formatting,
and strict Clippy passed.
[Per-mate preprocessing measurements](../../bench/baselines/2026-11-24-preprocess-mate-admission.json)

### Preprocessing disk reservation growth

When growing a preprocessing reservation, RNAA deducts gzip bytes already
written to the private output files from its remaining disk promise. The
full output bound still covers buffered and future gzip writes, and report
and manifest bytes keep their own allowance. If the pool refuses a larger
speculative growth, its available space can bound a smaller increase.

Two serial before/after pairs per layout on a 256 MiB APFS volume used
synthetic 100-base reads with a late 2,000-base read. With a 67 MiB starting
disk allowance, single-end preprocessing went from three decoder opens to
one and median time fell from 11.84 to 5.94 seconds. With a 73 MiB allowance,
paired-end preprocessing went from six decoder opens to two and median time
fell from 13.52 to 6.69 seconds. Both roomy controls decoded each FASTQ once
on both builds and took about the same time. Compressed and decoded output
digests matched across all runs. A separate 41 MiB probe with short reads
still used exact sizing. SQLite statements fell from 47,908 to 303 for the
single-end run and from 118,681 to 303 for the paired run. All 65 focused
tests, formatting, and strict Clippy passed, including exact pipeline output
identity.
[Disk reservation measurements](../../bench/baselines/2026-11-24-preprocessing-disk-credit.json)

### Normalized FASTQ bytes in preprocessing

The shared FASTQ budget still enforces the input limit on uncompressed
bytes as read from both mates. The streaming preprocessing estimate uses
the bytes passed to fasterp after newline normalization. A regression test
checks both counters on a CRLF mate and an LF mate with its final newline
missing, including refusal of a one-byte overrun of the input limit.

Three paired debug trials per case used 200,000 synthetic paired fragments
on APFS. At 35 MiB of available disk the CRLF input went from three decoder
opens per mate to one. Median command time fell from 4.85 to 1.68 seconds
and SQLite statement starts fell from 538 to 229. At 33 MiB both builds
still used exact sizing. The roomy LF control decoded each mate once and
took 1.37 and 1.38 seconds. Compressed and decoded output digests matched
in every pair. All 60 selected tests passed, including exact scientific
output identity. Formatting and strict Clippy passed. The change added
34 Rust lines, including the expanded accounting test.
[FASTQ normalization measurements](../../bench/baselines/2026-11-24-normalized-fastq-preprocessing.json)

### Initial preprocessing report reservation

Streaming preprocessing starts with the report's 150-cycle allowance per
mate and grows it before a longer record enters fasterp. Both normal and
compact batch admission use that starting allowance. The short-read fixture
with long identifiers now also checks the report reservation.

Three paired debug trials of the same 200,000-fragment CRLF fixture at 33 MiB
of available APFS disk went from three decoder opens per mate to one.
Median command time fell from 4.80 to 1.68 seconds and SQLite statement
starts fell from 533 to 229. A roomy 250-base LF control used one decoder
per mate on both builds and took about 1.01 seconds. Growing its report
allowance added 18 statement starts and saved 688,128 reserved metadata
bytes. All compressed and decoded output digests matched. The 33 selected
tests, formatting and strict Clippy passed. The change added six Rust
lines, including the test assertion.
[Report reservation measurements](../../bench/baselines/2026-11-24-preprocessing-report-cycle-budget.json)

### Initial preprocessing disk reservation

When the pool refuses the compact starting reservation for disk, preprocessing
retries once with an output bound derived from the reported free capacity.
The calculation preserves gzip framing and report allowances and leaves room
for setup writes before the first resize. The reader checks every record
against the reservation before handing it to fasterp.

Three paired debug trials used 125,000 pairs of plain CRLF reads with
25.39 MiB of available APFS space. The original build needed a sizing pass
and opened four decoders. The revised build opened two. Median preprocessing
time fell from 2.23 to 1.16 seconds and the engine memory reservation fell
from 272.1 to 117.2 MiB. Both builds opened two decoders in the 60 MiB
control. All eight runs matched compressed and decoded FASTQ digests and
the scientific report fields. All 35 focused tests passed, including the
exact scientific output fixture and the real-read yeast run. Formatting and
strict Clippy passed. The change added 19 Rust lines.
[Initial disk reservation measurements](../../bench/baselines/2026-11-24-preprocessing-initial-disk-limit.json)

### FASTQ scan memory by mate

Download validation and exact sizing use a line limit for each mate from
its largest lane. Each scan holds four line buffers per active mate. The
parser authenticates every encoded byte and enforces the decoded group cap
across both mates. The existing mixed-codec test checks the new scan estimate
and the paired record counts. The batch adds 12 Rust lines.

Three debug trials per build on APFS downloaded plain paired reads with a
12 MiB description on R1 and a short R2 header. Peak reservations fell from
213.3 to 117.3 MiB, with median RSS of 56.2 and 56.7 MiB. The revised build
also passed with a 144 MiB pool, where the earlier build refused publication.
Every successful run hashed 12,582,954 FASTQ bytes, decoded each mate once,
and published identical payloads. The four quick download calibration cases
and all 113 selected tests passed, including scientific output identity.
Formatting and strict Clippy passed.
[Download measurements](../../bench/baselines/2026-11-24-fastq-scan-mate-bounds.json)

### Capture extracted FASTQ digests during validation

Extraction checks the writer's byte count for each output and captures its
SHA-256 during the canonical FASTQ scan. The scan verifies record shape,
paired identifiers and encoded file identity. The extractor compares the
output paths with the original open file observations before returning the
witnesses for sealing.

On journaled HFS+ with a 120,000-pair synthetic archive and mock extractor,
measured extraction FASTQ hash volume dropped from 229,013,370 to
76,337,790 bytes. Both builds scanned each mate once. The extraction
request hash and both published FASTQ checksums matched, including an
independent hash of the published files. These counters cover extractor
execution through validation. Sealing still verifies the captured digests.
[Extraction measurements](../../bench/baselines/2026-11-24-extraction-fastq-capture.json)

### Share serial paired FASTQ allowances

When a serial mapping run cannot grow within its speculative allowance, it
can reclaim unused capacity from the other mate. Each mate retains enough
allowance for all records it has observed, including prefetched records.
Both readers check the revised bounds at the start of the next refill.

In the 20,000-pair fixture, the mates had long descriptions at different
record positions. The serial mapper opened two decoders at 245–251 MiB,
down from six. Both builds produced the same abundance and request
digests. Across three paired trials at 245 MiB, median quantification
time fell from 0.854 to 0.442 seconds. The 512 MiB control opened each
mate once in both builds and ran in 0.440 and 0.437 seconds. At 244 MiB
both builds reported resource refusal, and the revised path stopped
after two decoder opens, down from four. No run wrote decoded scratch.
All 70 focused tests passed, including the revised allowance
regression, exact scientific output replay, and the public yeast workflow.
Formatting and strict ingestion Clippy passed.
[Paired quantification measurements](../../bench/baselines/2026-11-24-serial-paired-quantification.json)

### Share allowances between concurrent mate readers

The paired mapper can reclaim unused memory from an idle reader even when
each mate has its own decoding thread. A reader that is filling a buffer
or has failed retains its allowance. After a denied growth request, one
reader may wait for its peer to finish the current refill and retry.
Each reader uses the new allowance before its next refill.

Three paired debug trials per setting used the same 20,000-fragment
fixture and the serial-only implementation as the baseline. With two
mapping threads at 295, 296, 300, and 302 MiB, each run opened two
decoders, down from six. At 300 MiB median time fell from 0.621 to 0.403
seconds and median peak RSS fell from 167.8 to 149.3 MiB. At 512 MiB both
builds opened each mate once and took 0.333 and 0.341 seconds. At 292 MiB
both builds reported resource refusal. Decoder opens fell from four to
two and median peak RSS rose from 129.6 to 148.7 MiB. All successful
runs matched the scientific request and abundance digests, and no trial
wrote decoded scratch.

All 71 focused tests passed, including the peer-boundary retry, denied
growth on both mates, the exact scientific output replay, and the public
yeast workflow. Formatting and strict ingestion Clippy passed.
[Concurrent quantification measurements](../../bench/baselines/2026-11-24-concurrent-paired-quantification.json)

### Account for both mates when growth stalls

A reader paused before copying or handing off more data now publishes its
pending prefix. Its peer can retry within the combined observed shape.
If the two prefixes already require more than the pool can supply,
quantification reports resource refusal directly. Exact sizing remains
available if the observed prefixes fit and streaming still cannot be
admitted.

Three paired trials per setting used a 20,000-pair library with 8 MiB
descriptions on both mates at either record 1 or record 17,000. At
281 and 285 MiB for the first-record case and 287 and 293 MiB for the
late-record case, both builds refused the run. The revised path opened
two decoders in each trial, down from four. At 281 MiB, median time to
refusal fell from 0.249 to 0.170 seconds and peak RSS rose from 125.2 to
137.2 MiB. At 296 MiB both fixtures completed in one pass per mate on
both builds with matching abundance and request digests. The 512 MiB
first-record control took 0.325 and 0.331 seconds, respectively. Every
trial recorded zero decoded scratch writes.

All 71 focused tests passed, including simultaneous growth, peer failure,
the exact scientific output replay, and the public yeast workflow.
Formatting and strict ingestion Clippy passed.
[Paired growth stall measurements](../../bench/baselines/2026-11-24-paired-fastq-growth-stalls.json)

### Release consumed FASTQ scratch

Paired quantification tracks the large refill buffer as live scratch until
the mapper consumes its last byte. A peer can then reclaim the allowance
while both mates retain their sequence and packed-buffer bounds. The final
FASTQ summary still records the largest record over the entire input. The
reader regression checks the allowance immediately before and after the last
byte is consumed.

Three paired debug trials per setting used 20,000 read pairs and an 8 MiB
description on each mate. The staggered fixture placed descriptions at
records 51 and 19,500. Its lowest successful tested capacity fell from
300 to 276 MiB, with a median peak RSS of 142.2 MiB at 276 MiB. With both
descriptions on record 51, the lowest tested success fell from 320 to
284 MiB, with a median peak RSS of 142.8 MiB at 284 MiB.

All 24 successful runs decoded each mate once and reproduced their fixture's
abundance and request digests. All trials recorded zero decoded scratch
writes. At 268 MiB the staggered fixture reported resource refusal after
two decoder opens. At the common 300 MiB setting its median wall time moved
from 349 to 326 ms. The 512 MiB control moved from 320 to 324 ms.
[Paired scratch measurements](../../bench/baselines/2026-11-24-live-paired-fastq-scratch.json)

### Bound packed FASTQ allocations by decoded volume

Parallel quantification limits the number of enlarged sequence buffers by the
decoded byte bound for each mate. Each enlarged buffer must hold at least its
initial sequence capacity, and each of those bases has a corresponding quality
byte. The estimate still reserves the additional buffers used by the readers
and producer. The unit test covers different decoded bounds for the two mates
and the threshold at which a buffer can double.

Three interleaved debug trials per setting used 24,000 plain FASTQ pairs with
200 late 17,000-base reads on each mate. At 310 MiB, the revised build completed
all three trials with one decode per mate. The earlier build refused all three
for memory. Both builds refused at 296 MiB and succeeded at 325 and 512 MiB.
At 512 MiB the peak reservation fell from 502.3 to 411.5 MiB, with median peak
RSS of 124.6 and 124.7 MiB. All 15 successful runs matched the scientific
request and abundance digests, and none wrote decoded scratch. The batch added
39 Rust lines and passed 40 focused tests, including the real yeast workflow
and exact scientific output replay. The `micro-ci` counter gate recorded
one decode and one hash pass per FASTQ with zero temporary writes.
Formatting and strict ingestion Clippy passed.
[Packed FASTQ measurements](../../bench/baselines/2026-11-24-packed-fastq-volume.json)

### Count expanded packed FASTQ buffers

The checked reader and exact sizing count how many packed sequence buffers
can exceed their starting capacity for each mate. Crossing the threshold
includes the parser's temporary trailing newline. A streaming reservation
can use the observed counts after it reclaims unused capacity. The usual
short-read starting shape also budgets for zero expansions and grows the
allowance before forwarding a batch that can exceed it.

Three paired fixtures contained 24,000 read pairs with late 17,000-base
reads. All 26 successful runs matched their fixture's scientific request
and abundance digests. Each opened two decoders and wrote zero decoded
scratch bytes. At 288 MiB the revised build completed the plain and gzip
symmetric fixtures, which the previous build refused. The asymmetric
fixture completed at 280 MiB after an earlier resource refusal. The three
newly admitted runs peaked near 125 MiB RSS. At a 512 MiB pool the final
gzip reservation fell from 329.5 to 288.3 MiB.

Formatting and strict workspace Clippy passed on macOS and Ubuntu ARM64.
Focused FASTQ, quantification, resource, and scientific identity tests
passed. The `micro-ci` counter gate still measured one decode per FASTQ
and zero decoded scratch writes.
[Packed buffer and capacity measurements](../../bench/baselines/2026-11-24-observed-packed-fastq-expansion.json)

### Size individual packed FASTQ buffers

Quantification sums the growth bounds of individual packed buffers on each
mate. The largest observed buffer still limits the cost of one batch, and
the sum bounds the cost when multiple batches are in flight. Both the
streaming reader and exact sizing include the temporary newline used by the
engine's slow parser. The growth bound follows each batch across lane
boundaries.

Three alternating confirmation trials per build used two libraries of
24,000 gzip pairs with 17,000-base reads distributed across four batches.
With two quantification workers in a 600 MiB pool, decoder opens fell from
eight to four and median wall time fell from 1.06 to 0.54 seconds. The
updated trials peaked at 214–221 MiB RSS. At 512 MiB, both builds still
used exact sizing. With one worker, the updated build processed both
libraries at 296 MiB, where the earlier build refused them. All 56
successful runs across the sweeps and confirmation matched both scientific
request and abundance digests. None of the 62 trials wrote decoded scratch.

Formatting, strict workspace Clippy and 73 focused tests passed on macOS.
Strict ingestion Clippy and 67 focused tests passed on local Ubuntu ARM64.
Both platforms reproduced the committed scientific outputs. The `micro-ci`
counter gate measured one decode and one hash per FASTQ with zero temporary
writes. The batch added 19 Rust lines and the syntax-tree audit found no
production functions over 120 lines.
[Packed FASTQ buffers under a shared limit](../../bench/baselines/2026-11-24-individual-packed-fastq-buffers.json)

### Quantification worker memory

The mapping budget charges the coordinator, producer, and mapping thread
stacks explicitly, plus 6 MiB per mapper for fixed runtime data and
allocator overhead. Match caches, packed FASTQ buffers, and equivalence
class storage keep separate terms. The index loader and mapper allow for
larger stacks requested through `RUST_MIN_STACK`.

Three confirmation pairs used the same 24,000-pair libraries and two
workers in a 512 MiB pool. The earlier build opened eight to twelve
decoders. The revised build opened four in every trial, one for each
FASTQ. Median runtime fell from 1.03 to 0.53 seconds, peak combined
reservation fell from 511.6 to 502.5 MiB, and request and abundance digests
matched. Both builds wrote zero decoded scratch. In the two-worker 420
and 448 MiB cases, the earlier build streamed in sequence. The revised
initial claims sometimes admitted both runs, which raised decoder opens
from four to eight or twelve when later growth needed exact sizing. The
420 MiB one-worker control still decoded each file once.

The larger positional `micro` control exposed existing variability in the
threaded engine. The earlier binary returned two different HDF5 digests
for `SYN0001` at eight threads under the same scientific request. In a
separate comparison on that binary, the run recorded 10,000 fragment
lengths at one thread and 30,000 at eight, with the same request digest.
Maximum absolute differences were 0.010924 in estimated counts, 0.146767
bases in effective lengths, and 3.429827 TPM. The engine grants each
concurrent batch the remaining sampling quota when the batch starts.
The existing tiny scientific fixture does not exercise this quota.

Formatting, strict workspace Clippy, and 60 focused macOS tests passed.
Strict ingestion Clippy and 55 focused tests passed on local Ubuntu ARM64.
Both platforms reproduced the committed scientific fixture. The `micro-ci`
counter gate confirmed one decode and one hash per FASTQ with zero
temporary writes. The batch added 25 Rust lines. The syntax-tree audit
found no production function over 120 lines.
[Worker memory measurements](../../bench/baselines/2026-11-24-quant-worker-memory.json)

### Allow for packed buffer growth before starting workers

The initial streaming estimate now compares how many workers can fit with
the usual buffers and with room for two packed buffer doublings plus one
more parser batch. It uses the wider allowance when starting the same
number of workers would leave insufficient room for that growth. A full
input bound can still supply a smaller starting allowance when encoded
size and read limits make it affordable.

Three alternating confirmation pairs per capacity used two workers and
the same two libraries of 24,000 gzip read pairs. At 420, 448 and 480 MiB,
the earlier build started both workers together and opened eight to twelve
decoders for four FASTQs. The revised build ran the libraries in sequence
and opened four decoders in every trial. Median times fell from 1.25 to
0.79 seconds at 420 MiB, from 1.37 to 0.77 seconds at 448 MiB, and from
1.06 to 0.78 seconds at 480 MiB. At 512 MiB both builds opened four decoders
while running both workers together. Median time was 0.56 and 0.57 seconds.
The one-worker and roomy short-read controls kept their original starting
reservations and decoder counts.

Local Ubuntu ARM64 reproduced all four capacity cases, including worker
overlap at 512 MiB. Every successful run matched its fixture's scientific
request and abundance digests, with zero decoded scratch writes. The
macOS capacity sweep also streamed at every checked point from 360 to
530 MiB. Formatting, strict workspace Clippy, 60 focused macOS tests,
strict ingestion Clippy, and 37 focused Ubuntu ARM64 tests passed for the
final change. Both systems reproduced the committed scientific fixture.
[Streaming concurrency measurements](../../bench/baselines/2026-11-24-quant-streaming-concurrency.json)

### Account for live parallel parser allocations

The library-wide packed memory bound charges each nonempty parser batch
once, including the batch being filled. Each mate's producer can also
allocate an empty EOF batch or temporarily retain the old sequence arena
during growth. The larger of those two allocations bounds the producer's
additional memory. The sampling-window and worker bounds still apply.

Three alternating confirmation pairs used 24,000 gzip read pairs with
100-base R1 reads and R2 reads that increased from 700 to 1,000 bases
for the last 6,000 pairs. In a 240 MiB pool, all three revised runs
completed with one decoder open per mate and zero decoded scratch bytes.
All three earlier runs refused admission. At a common 255 MiB pool, both
builds reproduced the scientific request and abundance digests, and the
run reservation fell from 206.8 to 194.2 MiB. The three revised 240 MiB
runs peaked at 139.6–139.9 MiB RSS.

The earlier two-worker fixture still opened four decoders for four FASTQs
in every trial at 420, 448, 480 and 512 MiB. The original scientific
digests matched. The six-library `micro-ci` counter gate passed with 12
decoder opens, one hash pass per input byte, and zero decoded scratch.

Formatting, strict workspace Clippy and 199 focused tests passed on macOS.
On local Ubuntu ARM64, 36 quantification tests and both output-identity
tests passed. The batch added 31 Rust lines, including the test for a
large arena reallocation beside the other mate's EOF probe. The source
audit found no production function over 120 lines.
[Packed parser measurements](../../bench/baselines/2026-11-24-quant-live-parser-memory.json)

### Bound packed memory for serial mapping

The serial mapper owns one batch per mate. It finishes counting that
batch or pair before reading the next one. Admission charges both live
batches and the largest superseded sequence arena that can coexist with
its replacement. The engine's full-record tracing path retains its earlier
allowance.

Three alternating macOS runs per build used 24,000 gzip pairs with 200
late 17,000-base reads on each mate. At 190 MiB, the earlier build refused
the run three times. All revised runs completed with one decoder open per
mate, no decoded scratch writes, and a peak of 121.0–121.2 MiB. At 201 MiB,
both builds completed. The mapping reservation fell from 168.3 to 157.6 MiB.
The scientific request and abundance digests matched across all successful
runs.

The serial `micro-ci` control reserved 3.8 MiB less per run. The two-thread
control retained its original reservation. Both controls matched all six
request and abundance digests with one decoder open per FASTQ.

Local Ubuntu ARM64 reproduced the 190 and 201 MiB streaming runs, including
the macOS scientific digests. Formatting, strict workspace Clippy, 28 focused
macOS tests, and 26 focused Ubuntu ARM64 tests passed. Ubuntu test linking
needed one build job in the local VM. Both platforms reproduced the committed
scientific outputs. This batch added 22 Rust lines, and the syntax-tree
audit found no production function over 120 lines.
[Serial mapping measurements](../../bench/baselines/2026-11-24-quant-serial-packed-memory.json)

### Limit records per preprocessing batch

The streaming fasterp producer closes a parallel batch at its existing
byte target or at 2,048 reads or read pairs. The compact setting uses
512 records per batch. Admission applies both bounds and budgets for the
extra batches that short reads can produce.

One debug trial per build and setting used 18,001 gzipped read pairs.
At 128 MiB the fixture of one-base reads fell from five decoder opens
to two, one per mate. The build with the cap completed the fixture
with a single late one-base pair at 116 MiB, down from 120 MiB among
the tested capacities. At 512 MiB its mixed-length engine reservation
fell from 173.0 to 127.3 MiB. Successful comparisons matched the
request, compressed and decoded trimmed reads, and QC report apart
from execution observations.

The six-library `micro-ci` quantification run with preprocessing
also matched 12 request digests, 12 on-disk trimmed FASTQs, and six
abundance files. Both builds opened 24 decoders across the two stages
and wrote zero temporary bytes.

Formatting, strict workspace Clippy, 83 focused RNAA tests, and 12
native fasterp tests passed. The native regression checks that both
single and paired producers close each batch at the record limit and
retain the final partial batch. Exact scientific output identity passed.
[Batch measurements](../../bench/baselines/2026-11-24-preprocessing-record-batches.json)

### Reclaim unused streaming capacity during preprocessing

When growing the streaming reservation fails, preprocessing now retries
with the normalized bytes observed so far. It keeps the record and sequence
bounds already needed by the engine. Later records still have to fit an
admitted reservation before reaching the engine.

One debug trial per build and capacity used 40 gzipped 100-base read pairs
followed by a 65,536-base first mate and a 100-base second mate. At 150, 152,
and 154 MiB the streaming retry reduced decoder opens from six to two.
The lower admission used a peak claim of 149.4 MiB and measured a peak RSS
of 45.4 MiB. Both builds refused at 146 and 148 MiB. All 12 successful
runs across the eight capacities matched the request, trimmed gzip, and
QC digests after excluding execution observations from QC.

Formatting, strict workspace Clippy, 46 focused ingestion tests, and 21
CLI integration tests passed.
[Streaming admission measurements](../../bench/baselines/2026-11-24-preprocessing-prefix-admission.json)

### Reclaim speculative capacity across preprocessing mates

At a denied resize the single preprocessing producer can now retry using the
largest records and sequences observed on both mates. The reservation still
covers partial records, retained decoder buffers, and the accumulated
position statistics. Later growth needs admission before the producer
forwards more data.

One paired debug trial per build and pool used 40 short pairs followed by
15,000- and 22,000-base reads on R1 and a final 65,000-base read on R2.
At 163 and 166 MiB, the updated build reduced decoder opens from six to
two. At 169 through 183 MiB the tested claims fell from 167.87 to 162.89
MiB. Both builds refused at 157 and 160 MiB and streamed with two decoder
opens in the 512 MiB control. All 16 successful trials matched the
scientific request, trimmed FASTQs, and QC digests.

Formatting, strict workspace Clippy and 69 focused tests passed, including
the tight-memory regression and exact scientific output identity.
[Paired capacity and digest measurements](../../bench/baselines/2026-11-24-preprocessing-mate-capacity.json)

### Refuse impossible preprocessing prefixes before sizing

If streaming growth fails, preprocessing bounds the cost of an exact
retry from below. It uses one native batch, the observed bytes, and each
mate's record and sequence high-water marks. The bound omits per-record
bookkeeping and future input. When that estimate already exceeds the
pool's memory limit, RNAA returns resource refusal during streaming.

On the staggered long-read gzip fixture, whole-command decoder opens fell
from four to two at 157, 160, 161, and 162 MiB. Both builds returned
resource refusal and left the run in `PREPROCESS_FAILED` with no
published generation. At 100 MiB both refused before opening a decoder.
Preprocessing completed at 163 and 166 MiB with matching published
digests before quantification refused the tighter limit. At 512 MiB the
whole workflow completed with identical requests, QC, trimmed reads,
and abundance digests.

The CLI regression checks one decoder open on a single-end resource
refusal with bypass enabled. Formatting, strict workspace Clippy, and
51 focused tests passed.
[Resource refusal and output measurements](../../bench/baselines/2026-11-24-preprocessing-prefix-refusal.json)

### Reserve serial statistics and compact exact batches

Serial fasterp writes its position statistics directly into one accumulator.
Only the parallel path needs a separate merger. Preprocessing now charges
those paths separately. If parallel exact admission exceeds the pool, it
tries the observed input shape with one compact batch. The streaming refusal
check uses that same compact shape as its lower bound.

Across five paired long-read comparisons, requests, trimmed payloads, and
QC digests matched. At 32,768 and 131,072 bases, serial reservations fell
from 148 to 128 MiB and from 277 to 197 MiB. At 128 and 195 MiB, respectively,
the revised build completed with two decoder opens where the previous build
refused. With 2,999 short pairs and a final 32,768-base pair, the 150 MiB run
completed after exact sizing. It streamed in two decoder opens at 154 MiB.
Successful runs of each tight-memory fixture reproduced its scientific
request, trimmed reads, and QC across the tested capacities.
[Preprocessing admission measurements](../../bench/baselines/2026-11-24-preprocessing-serial-and-compact-admission.json)

### Collect only the statistics in the native preprocessing report

Native fasterp now skips per-position statistics. The parallel path also
omits k-mer histograms that the native report never emitted. The detailed
compatibility report still collects them. RNAA reserves for the decoded
records, normalization, batch buffers, and summary report.

Five paired gzip calibration cases retained the same scientific requests,
trimmed FASTQ digests, and QC digests. With four 262,144-base pairs and two
engine threads, the reservation fell from 789 to 149 MiB and measured peak
RSS fell from 360 to 34 MiB. The five new reservations fit within
3.94–4.47 times measured peak RSS.

With 2,999 short pairs and a final 32,768-base pair, the 150 MiB fixture
went from six decoder opens to two. The revised build also streamed both
mates at 112 MiB, where the previous build refused. Successful runs
preserved the scientific request, trimmed reads, and QC.
Formatting, strict Clippy, and focused preprocessing and scientific replay
tests passed on macOS and Ubuntu ARM64. The vendored native and standalone
compatibility suites passed on macOS, as did the WebAssembly build and the
`micro-ci` counter gate.
[Native summary memory and decoder measurements](../../bench/baselines/2026-11-24-native-preprocessing-summary.json)

### Reuse FASTQ planning and metadata digests

Native quantification and preprocessing now use one bounded measurement of
the encoded input inventory as their reservations grow. Lane readers look up
the captured witnesses by path while preserving their order in producer
manifests. The preprocessing report and manifest are hashed during the
fenced write, and publication uses those digests when checking the
generation. Explicit bypass follows the same path.

Across three interleaved debug trials per build, six-library `micro-ci`
quantification with preprocessing went from 80 to 74 whole-file digest
reads. Median SHA-256 bytes read fell by 21,521. Both builds opened 24
FASTQ decoders across the two stages and recorded zero decoded scratch
writes. All six abundance digests, all 12 trimmed read digests before and
after decompression, and all 12 scientific request digests matched.
Median wall time moved from 9.803 to 9.886 seconds.

The grouped checks passed 61 ingestion tests and 45 CLI tests, including
the exact scientific output replay. Formatting and strict Clippy for
ingestion and the CLI passed. These checks also covered the preceding
paired scratch change.
[Preprocessing metadata measurements](../../bench/baselines/2026-11-24-preprocessing-metadata-digests.json)

### Authenticate FASTQ at the consuming stage

Exact sizing authenticates each lane at EOF. The subsequent processing pass
opens the same witnesses and authenticates the bytes used by the engine.
Successful sizing and preprocessing no longer repeat a full source digest
between those boundaries. Preprocessing publication still verifies the
current inputs. A typed streaming growth refusal goes straight to exact
sizing. Other parser failures retain their source-change check.

If the usual and compact fasterp claims cannot fit, preprocessing can start
with one batch and grow from the first record. The fixed engine and report
allowance also lets it refuse an impossible memory cap before opening a
decoder.

Three interleaved trials per build used one 20,000-pair `micro-ci` library
on HFS+. The registered reads had future modification times so neither build
could reuse their digests. Median FASTQ bytes hashed fell from 35,302,445 to
33,883,886, saving one full pass over the two raw inputs. All six executions
matched both trimmed FASTQ digests, the abundance digest, and both request
digests. Each command opened four decoders across preprocessing and mapping.

At 108 MiB the 16-read gzip fixture took one decode instead of two. A
direct preprocessing regression confirms the complete trimmed bytes at this
capacity. The CLI trial reaches preprocessing and hits a downstream
reservation limit before publication. At 104 MiB the CLI reported
`resource_refused` after zero decoder opens, down from one.

All 51 ingestion tests and 36 CLI tests passed, including the exact
scientific output replay. Formatting and strict Clippy for ingest, the CLI,
and the benchmark package passed.
[FASTQ reauthentication measurements](../../bench/baselines/2026-11-24-fastq-reauthentication.json)

## WP1.4 Compressed trimmed reads

Fresh preprocessing writes gzip directly through the native fasterp path API.
The file suffix changes for new outputs. Existing manifests still select
their original plain FASTQ files. The publisher uses the passing-read count
to keep the valid empty gzip from a QC rejection local and optional, just as
it did for an empty plain file. Disk admission includes compressor framing
and possible expansion. See [ADR 0019](../../docs/adr/0019-gzip-trimmed-reads.md).

Three interleaved release trials per build used the paired `micro-ci` cohort
and two threads on the same host. Trimmed payloads occupied 8,381,188 bytes
with gzip and 52,906,680 bytes with plain FASTQ. The median number of FASTQ
bytes hashed fell from 387,644,106 to 88,097,234. Median end-to-end wall time
rose from 1.943 to 2.289 seconds. The 12 decoded trimmed payloads and six
quantification SHA-256 values matched across builds. With retention set to
`none`, all six quantification digests matched and cleanup left zero trimmed
files. [Benchmark trials](../../bench/baselines/2026-11-20-trimmed-gzip.json)

The all-rejected integration fixture checks the decoded stream instead of
the encoded file length and still verifies local QC publication with no shared
view or retry. The preprocessing fixture also checks gzip contents and reuse
of a manifest naming the legacy plain path. Nine focused stage tests, 15 CLI
tests, formatting, and strict Clippy passed.

## WP1.5 HDF5 read in place

`ManifestArtifact::open_verified_file` opens one descriptor and checks the
witness against the digest cache using that descriptor's metadata. A cache miss
hashes the same descriptor in bounded chunks. Authentication verifies that
the pathname and descriptor still match the observation. Quantification,
matrix, and table readers carry this observation through parsing and verify
it again after each positional read and at the end of decoding. Sequential
TSV abundance inputs use `reader_checked` to authenticate consumed bytes.

Fixtures cover mutation during hashing followed by restoration, a change
between verification and parsing, and a change after the final row callback.
A pathname removed after authentication leaves the original descriptor
readable. A changed input that cannot be read through that descriptor fails
with an identity error.

| micro-ci, 2 threads | before (phase2 baseline) | after |
|---|---|---|
| de private_copy_bytes | 494 136 | 0 |
| corr-topk private_copy_bytes | 976 152 | 0 |
| corr-modules private_copy_bytes | 1 208 304 | 0 |
| de wall | 0.295 s | 0.289 s |
| corr-topk wall | 0.347 s | 0.347 s |

`bench/ci-counters.json` now requires 0 private-copy bytes for `de`.
Baseline: `bench/baselines/2026-11-17-wp15-micro-ci.json`.

Read-only HDF5 admission no longer reserves disk for input copies in DE,
correlation, shared result validation, or export. Each output still carries
its own disk allowance. DE accounts for retained pooled transcript rows and
their identifier strings in memory. The admission fixtures check the memory
charge for pooled samples, the output disk allowance, and read-only admission
for matrices above the former 16 MiB copy threshold.

Raw HDF5 reads are capped at 1 MiB. Metadata reads retain their 64 KiB
per-read cap and cumulative budget. Wide matrix rows merge physically adjacent
chunks into one read and split at gaps. Quantification reads the UTF-8
identifier span for a row window in bounded batches after validating every
offset. The identifier fixture crosses the row and byte boundaries, and the
matrix fixture checks that values and annotations survive across chunks.

The release `matrix-ci` run with two threads reported zero private-copy bytes
for DE and top-k correlation. The tiny pipeline matched the committed
scientific digests. [Benchmark results](../../bench/baselines/2026-11-20-hdf-read-windows.json)

## WP1.6 Scheduler

Local workers notify the scheduler through a completion channel, including
workers that panic. The driver joins the notified worker before releasing its
slot. It keeps a two-second timeout for external producers. One scheduling
pass shares its run and QC reads across the ready queues. Resolved cohorts
read run states and metadata in two set queries within one catalog snapshot.
QC heads are read in one query and retain the per-run integrity checks.
Archive dispatch and completed-run cleanup share a set of quantification
heads. The scheduler reads selected extraction heads together and batches
live source owners and exact attempt IDs. A newer owner therefore cannot
hide cancellation of a tracked attempt. Failure handling checks the newest
owner under the run lock, and reconciliation verifies current artifact
evidence under that lock before making changes.

The scheduler and quantification summary use the full head index for
selected runs. Group and subject filters are explicit in that query, so
SQLite can seek by project, output group, and subject. In 60 paired
in-memory SQLite 3.54.0 query trials over 50,000 heads, looking up 200
requested heads fell from a median 5.156 ms to 0.400 ms. Both queries
returned the same ordered rows with a duplicate and a missing run in the
request. This measures SQL lookup only. The focused catalog and CLI tests
passed, including SRA restart and exact scientific output identity.

Median of three trials per row on the Apple M5, an 8-CPU budget, and APFS.
Reference preparation and input registration are outside the timings.

| Scenario | Workers × threads | Before | After | SQLite statements before → after |
| --- | ---: | ---: | ---: | ---: |
| Quant with preprocessing, `micro-ci` | 1 × 8 | 2.014 s | 1.762 s | 7,398 → 7,208 |
| Quant, `reads-cohort` | 1 × 8 | 9.527 s | 9.208 s | 9,771 → 9,573 |
| Quant, `reads-cohort` | 2 × 4 | — | 6.295 s | 9,577 |
| Quant, `reads-cohort` | 4 × 2 | — | 4.743 s | 9,898 |
| Quant, `reads-cohort` | 8 × 1 | — | 4.227 s | 9,915 |

The one-thread worker split reached 13,627 samples/hour versus 6,255 for one
eight-thread worker on this synthetic dataset. Raw trials and dataset hashes
are in `bench/baselines/2026-11-19-scheduler.json`.

The eight-run public yeast cohort gives a different optimum. Medians from
three runs per split, on the same machine with 8 CPUs and 8 GiB admitted:

| Workers × threads | Wall | Samples/hour | Peak RSS |
| --- | ---: | ---: | ---: |
| 1 × 8 | 7.011 s | 4,108 | 157 MiB |
| 2 × 4 | 5.651 s | 5,096 | 230 MiB |
| 4 × 2 | 4.437 s | 6,491 | 366 MiB |
| 8 × 1 | 6.839 s | 4,211 | 472 MiB |

The default uses two threads per run with the existing automatic worker
count. All eight native HDF5 abundance SHA-256 digests matched between the
old and new splits. Each split did two decode passes, one hash pass per
FASTQ byte and one index hash. Raw trials and parity are in
`bench/baselines/2026-11-20-yeast-scheduler.json`.

The single-pass follow-up used the same yeast inputs, machine, CPU budget,
and 8 GiB memory allowance. It interleaved three release trials per build and
split. The median results still favor four workers with two threads each.

| Workers × threads | Wall before → after | Samples/hour before → after | Peak RSS before → after |
| --- | ---: | ---: | ---: |
| 1 × 8 | 5.398 → 4.151 s | 5,336 → 6,939 | 159 → 156 MiB |
| 2 × 4 | 4.479 → 3.806 s | 6,429 → 7,566 | 236 → 234 MiB |
| 4 × 2 | 4.000 → 3.716 s | 7,201 → 7,750 | 369 → 368 MiB |
| 8 × 1 | 6.026 → 6.941 s | 4,779 → 4,149 | 469 → 403 MiB |

Every split halved gzip decode volume from 1,668,378,238 to 834,189,119
bytes and FASTQ decoder opens from 16 to eight. Temporary writes were zero on
both builds. All eight abundance HDF5 digests matched in all 24 trials.
[Benchmark trials](../../bench/baselines/2026-11-20-yeast-single-pass.json)

The source batching follow-up used three interleaved release trials per
build, with two mapping threads per run. Median statement counts fell in
both workloads. Six synthetic and eight public yeast abundance digests
matched across the builds.

| Workload | CPU budget | Wall before → after | SQLite statements before → after |
| --- | ---: | ---: | ---: |
| `micro-ci`, quant with preprocessing | 2 | 2.094 → 2.078 s | 7,264 → 6,989 |
| Public yeast, quant only | 8 | 3.881 → 3.647 s | 4,710 → 4,467 |

[Benchmark trials](../../bench/baselines/2026-11-20-scheduler-source-batches.json)

Independent index builds on the 2,667-transcript benchmark reference with 1 and 8
threads both produced SHA-256
`3f400c21f84f16bc4a5d7a44d6279592de6986e00bc92a5c7a47756f4211dbc0`.
The default `refs.index_threads = 0` now uses the build's admitted CPU budget.
Explicit positive values still set a cap. Tests cover completion notifications
with and without a panic, corrupt QC heads, and automatic index-thread admission.

Status and scheduler progress now pair download events by run in one
indexed pass. Each pair uses the newest start and verification in the
supplied event order. Incomplete or malformed pairs keep the existing
stage-wide fallback. Text and JSON status use the same progress loader,
and JSON status uses one project-stage snapshot for its progress and stage
list.

Five interleaved debug trials timed the in-memory download rate calculation
on 5,000 events for 2,500 simulated runs. The median fell from 213.2 ms
to 4.1 ms. Both versions returned 5,000 bytes/s. The six progress tests
and 15 CLI tests passed, including persistent cohort state and the
committed scientific output digests.

## WP1.7 Build profile

See the WP1.7 section of WP2.md (measured together with the kernels).

## Test-suite effect

Full `cargo test --workspace --all-features` on the same machine:
`eefa547` 62 min (1,055 passed, 1 failed during a laptop sleep);
after Phase 1 and 2: see the summary below. One integration test
(`abundance_analysis_integration`) went from 452 s to 106 s with WP1.1 and WP1.2
alone.

## WP1.2 Shared copy completion

Shared storage authenticates the installed file once during copy completion.
The final digest and inode check follows private staging cleanup and precedes
deleting the copy intent. A mismatch leaves the intent available for recovery.
A regression test rewrites the installed file in that interval, confirms that
collection holds the copy, and retries successfully after restoring its bytes.

Three paired debug trials downloaded a 9 MiB synthetic archive through local
HTTP into a fresh project and shared store, both on journaled HFS+. Median
SHA-256 volume fell from 141,590,644 to 132,157,902 bytes. Median command time
fell from 1.820 to 1.757 seconds. The APFS control hashed 66,075,586 bytes in
both builds. Existing HFS+ blobs use a separate path and the counters varied
between trials. All measured runs used one GET and one MD5 pass and reproduced
the request digest, local archive, and stored blob in separate read-only inodes.
[Paired measurements](../../bench/baselines/2026-11-24-shared-copy-completion.json)

All 78 selected tests passed, including the killed-copy recovery handoffs,
retained views, shared SRA publication, and exact scientific output identity.
Formatting and strict storage Clippy passed. The batch added 40 Rust lines,
including the regression test.

### Authenticate shared-view fallback copies

When cloning is unavailable, shared views copy exactly the admitted byte
count from the opened blob and authenticate the staged file against the
expected SHA-256. The copy checks the blob's descriptor and named identity.
The project producer file is still checked against its digest before
replacement, and the shared blob is verified after the handoff.

Three interleaved debug trials per build on journaled HFS+ saved a median
9.00 MiB of SHA-256 reads for a 9 MiB SRA download and 6.41 MiB for a
6,720,000-byte FASTQ download. The APFS SRA control used a reflink and
matched the whole-file digest count. All trials used one GET, reproduced
their request and payload digests, and installed independent read-only
project and shared files. The FASTQ decode count matched.

Formatting, strict workspace Clippy, and 71 focused tests passed, including
shared-store recovery, a corrupted blob in the fallback path, and exact
scientific output identity.
[Paired transfer and digest measurements](../../bench/baselines/2026-11-24-shared-view-copy-digest.json)

### Authenticate read-only blobs during shared view staging

Shared view staging checks the regular file, size and link count of an
existing read-only blob, then authenticates the staged view before replacing
the producer. Writable blobs still require authentication before permission
hardening. The installed view path still checks the producer before
replacement and the blob after the handoff. Retained-view revival verifies
the blob before deciding whether to replace the view.

Three paired debug trials on journaled HFS+ used a 9 MiB read-only archive
whose future modification time prevented digest-cache reuse. Median SHA-256
volume fell from 103,846,116 to 94,408,932 bytes, one full archive pass.
Four controls with ordinary timestamps had equal median hash volumes.
All trials reproduced each fixture's request and payload digests and
installed independent read-only project and shared files.

Formatting, strict workspace Clippy, and 84 focused tests passed. The
corruption test covers read-only blobs with both view policies. Integration
tests covered shared copy recovery, download reuse, and exact scientific
output identity.
[Read-only blob measurements](../../bench/baselines/2026-11-24-readonly-shared-view-hashing.json)

### Protect fresh shared blobs during copy completion

Shared copy completion now sets and syncs read-only permissions on the
same descriptor it authenticated after removing the staging directory.
It rechecks the installed inode and link count before releasing the copy
intent. The shared view can then authenticate its staged bytes without a
separate permission-hardening digest. Recovery also protects a resumed
copy after authenticating its recorded inode.

Three paired debug trials per fixture used loopback HTTP and a fresh
project and store. On journaled HFS+, median SHA-256 volume fell by
9,432,762 bytes for a 9 MiB archive and by 4,161,838 bytes for a paired
FASTQ download. The APFS archive control had the same hash volume on
both builds. Across all 18 trials the request and payload digests
matched, and the project and store each held an independent read-only
file for every payload. The closing inode check reads metadata only.

Formatting, strict Clippy, and 92 focused tests passed, including
interrupted-copy recovery, retained views, downloads, and exact
scientific output identity.
[Fresh shared copy measurements](../../bench/baselines/2026-11-24-sealed-shared-copy.json)

### Persist authenticated download digests

The persistent reference index cache now also stores qualified SHA-256
observations for read-only files from committed downloads. Cache writes
match the generation's recorded path, SHA-256, and byte count. Restoration
checks the canonical path, sealed digest, and current file identity. Exact
inventory verification and FASTQ parsing still run. `rnaa lineage --verify`
reads the file bytes directly.

One before-and-after debug trial per case used a 5,000-pair gzip library on
APFS. Download and quantification ran in separate processes. The earlier
workflow hashed 338,497 FASTQ bytes in each process. The updated workflow
hashed 338,497 bytes in download and zero in quantification. Registered
reads hashed once during quantification. Both builds read the entire
146,333-byte cold reference index once and read zero index bytes with a
warm cache. All fresh quantification commands opened two decoders, wrote
zero decoded scratch bytes, and matched request and abundance digests.
Explicit verification read all 338,497 FASTQ bytes on both builds.

The `micro-ci` quantification and DE counter gate, formatting, strict
workspace Clippy, and 40 focused tests passed. The new corruption test
changed a downloaded file at the same size, advanced its timestamp, and
confirmed normal generation verification rejected it with its old cache
entry present. Coarse or otherwise unqualified identity observations
still require payload hashing.
[Download and quantification counters](../../bench/baselines/2026-11-24-sealed-download-digest-cache.json)

### Backfill cold download digest entries

A successful normal verification can save the qualified digests it read
for a committed download. The full inventory must pass before any entries
are saved. Explicit verification bypasses both cache reads and cache writes.

With the persisted rows cleared, a cold quantification command read all
338,497 encoded FASTQ bytes on APFS and Ubuntu ARM64 ext4. The next command
read zero FASTQ bytes for hashing on both filesystems. The APFS baseline
without backfill reread all 338,497 bytes. Explicit verification still read
the full payload, and all three quantification request and abundance digests
matched. Fresh ext4 download hashed 846,469 FASTQ bytes in this trial, so
the cold publication path still exceeds one hash pass there.

Formatting, strict workspace Clippy, and targeted macOS tests passed. The
Ubuntu ARM64 checks reproduced canonical scientific outputs and passed the
download backfill and digest identity tests. The digest identity tests
also passed with temporary files on a FAT32 loopback volume. The debug
`micro-ci` quantification and DE counter gate passed on both platforms.
[Cold and warm download digest measurements](../../bench/baselines/2026-11-24-download-digest-backfill.json)

### Carry streamed digests through ext4 publication

Linux ext4 transfers with disk capacity write an anonymous file on the
generation volume alongside the durable HTTP checkpoint. SHA-256 and
publisher MD5 still come from one traversal of the HTTP bytes. Publication
links the completed, read-only anonymous file into its private staging
directory. The group has one 15 ms deadline to qualify the new inode
observations before exposing the files, and it rechecks each installed path.
Unsupported links and unqualified timestamps use the normal copy or digest
verification paths. The in-process digest cache also now uses canonical
paths, so aliases reuse a digest only while the opened identity matches.

Three alternating measurements per build and fixture used gzip libraries
of 5,000 and 50,000 synthetic read pairs on Ubuntu 24.04.5 ARM64 ext4.
Download plus fresh quantification went from 676,994 to 338,497 hashed
FASTQ bytes for the smaller library and from 6,747,522 to 3,373,761 for the
larger library. The changed download performed all of the FASTQ hashing.
Quantification opened each decoder once and wrote zero decoded scratch
bytes. Explicit lineage verification reread every FASTQ byte. Scientific
requests and abundance SHA-256 digests matched across all 12 trials.
Registered inputs hashed once per byte. The cold reference index read
146,333 bytes in one pass and the warm index read zero bytes for hashing.

Formatting, strict workspace Clippy, and focused tests passed on macOS
and Ubuntu ARM64. The Linux checks covered the new protected descriptor,
the durable resume path, corruption rejection, scientific replay, and the
`micro-ci` counter gate. The digest cache tests also passed on FAT32.
[Ext4 download and quantification measurements](../../bench/baselines/2026-11-24-ext4-download-streamed-sha256.json)

### Verify the extractor's written FASTQ bytes

The extractor validates records while constructing LF-terminated output,
including the length of the rewritten read identifier. It hashes the
bytes written to each owned file and passes those digests and the manifest
digest into existing publication verification. Local sealing and shared view
preparation authenticate the expected bytes. Removing the second parser
also removes the extraction-only scan mode and 91 Rust lines.

Three alternating debug trials per build used 40,000 and 200,000 synthetic
pairs of 100-base reads through the owned adapter. Each fixture reproduced
the extraction request and both independently hashed sealed FASTQs.
The extraction manifest recorded zero output decoder opens and zero
whole-file digest reads before publication, down from two each. Publication
verifies the output digests separately. Median command time was 6.27 to
6.40 seconds for the smaller input and 19.36 to 19.66 for the larger.
[Extraction measurements](../../bench/baselines/2026-11-24-extraction-write-digests.json)

The owned extraction tests compare exact output bytes and their digests
after CRLF normalization. They also cover incomplete and malformed input,
source mutation, cancellation, and recovery. The new header limit test
checks refusal before writing the oversized record. Formatting and strict
workspace Clippy passed. All 203 ingestion tests and both exact scientific
identity tests passed on macOS. All 199 ingestion tests passed on local
Ubuntu ARM64.

### Fit the match cache to streaming memory

The configured exact-match cache is an upper bound. Before opening a decoder,
quantification budgets the resident index and its usual initial read shape,
then fits the cache into the remaining memory. It still charges the 8 MiB
table each mapper restores when it exits. The manifest records the configured
allowance and the actual allocated bytes. The chosen size is reused if
quantification needs exact sizing.

With one worker and two mapper threads, all six `micro-ci` libraries
completed in 224 and 384 MiB pools with a 512 MiB configured cache. The
earlier build refused both capacities. The revised build used 64 and
128 MiB per run, respectively. Both builds used the full 512 MiB allocation
in a 1,024 MiB pool. Successful trials opened 12 decoders for 12 FASTQs and
wrote zero decoded scratch bytes. All six scientific request and independently
hashed abundance digests matched across successful trials at each thread count.
The single-thread default-cache fixture still refused at 176 MiB and
completed at 192 MiB with the configured allocation.
[Cache admission measurements](../../bench/baselines/2026-11-24-quant-cache-fit.json)

Formatting, strict workspace Clippy, and 36 targeted quantification tests
passed on macOS. The 36 quantification tests also passed on local Ubuntu
ARM64. Both exact scientific output identity tests passed on macOS. The
change added 49 Rust lines.

### Reserve disk for encoded preprocessing output

Preprocessing reserves report and manifest space before opening the input.
The vendored native writer sends gzip bytes to private sinks that share one
disk allowance across both mates. The sinks reserve a 1 MiB write window or
the size of a larger write. A refused window retries with the bytes required
by the current write. An input-side memory resize carries the unspent disk
allowance.
Disk refusal surfaces before the write and skips exact sizing. Memory
admission still uses normalized FASTQ lengths and live batch limits.

On macOS ARM64, 125,000 CRLF pairs processed at 12 MiB of physical APFS free
space. A second fixture with 60,000 pairs of varied 100-base reads completed
with about 15 MiB available to the pool under its configured disk reserve.
The earlier build refused both budgets. The revised build opened each mate
once, wrote zero decoded scratch bytes, and matched the roomy controls'
gzip digests, decoded FASTQ digests, and QC reports. The varied fixture
refused the 11 MiB budget without installing either trimmed file or its
manifest. Physically filling the APFS volume for the varied fixture also
hit a SQLite shared-memory I/O error, so its comparison uses the configured
reserve on a volume with filesystem space for SQLite.

Formatting, strict workspace Clippy, 38 focused RNAA tests, and 12 vendored
native tests passed. Coverage includes an output refusal across both mates,
exact scientific replay, and the public yeast fixture. The batch added
124 Rust lines under `crates/` and `bench/`, including the refusal test.
[Disk admission measurements](../../bench/baselines/2026-11-24-preprocessing-encoded-disk.json)

### Keep the quantification decoder open during short memory contention

When an observed FASTQ prefix fits the pool and another job holds the
needed memory, the quantifier can wait briefly at its refill boundary.
One waiter per pool keeps competing mappers free to release their claims.
The grace deadline is at most 250 ms before exact sizing can resume.

Three paired debug trials used 1,500 gzip read pairs with a 10 MiB
description on the last R1 record. The pool held a competing reservation
until the mapper had to grow. Keeping the reader open reduced total
decoder opens from five to two and median wall time from 0.396 to 0.292
seconds. The request and abundance digests matched the roomy control,
and temporary decoded writes were zero. Sustained contention still
completed through exact sizing with five decoder opens.

Formatting, strict workspace Clippy, and 195 focused tests passed.
The new test releases a competing claim while the reader waits and checks
that a second waiter yields. The `micro-ci` counter gate retained one
decode and one hash per FASTQ. This batch adds 170 Rust lines, including
the regression test.
[Live growth measurements](../../bench/baselines/2026-11-24-quant-live-growth-wait.json)

### Keep preprocessing readers open during short memory contention

Preprocessing drains older batches before waiting on the smallest live
prefix. It shares quantification's 250 ms pool wait. The wait carries the
existing output disk allowance and returns disk refusals to the caller.

Three paired macOS debug trials used a library of 1,500 gzip read pairs
with a 10 MiB description on the final R1 record. With a competing claim
released during growth, decoder opens fell from six to two. The request,
compressed trimmed reads, and QC digests matched the roomy control.
Neither build wrote decoded scratch. Median wall time was 0.928 seconds
before and 0.919 seconds after. Holding capacity through the deadline
still completed by exact sizing with six decoder opens.

Formatting, strict workspace Clippy, and 100 focused tests passed. The
tests include disk refusal, quantification contention, and exact pipeline
replay. Five long-read calibration cases each decoded the two mates once
and reserved 3.19–3.97 times peak RSS. The batch adds 19 Rust lines including
the extended disk refusal test.
[Preprocessing growth measurements](../../bench/baselines/2026-11-24-preprocess-live-growth-wait.json)

### Share FASTQ bounds checks

Streaming and exact-sized readers check the same FASTQ bounds. Exact
sizing still verifies normalized mate lengths, fragment counts, and
total decoded bytes through EOF. Preprocessing keeps the observed and
reserved shapes under one lock shared by its producer and caller.

Five paired `micro-ci` preprocessing trials used two threads and a
512 MiB pool. Both builds decoded each mate once, reserved the same
memory, and reproduced the trimmed reads and QC digests. Median wall
time was 1.418 seconds before and 1.412 seconds after. The larger
`micro` timing sweep was stopped before its comparisons finished.

Formatting, strict workspace Clippy, and 95 focused tests passed,
including malformed-input checks and exact pipeline output replay.
This batch removed 27 Rust lines.

### Use the configured FASTQ growth wait

Quantification and preprocessing use `resources.wait_seconds` when a
streaming reservation needs memory held by another claim. One waiter per
pool keeps competing growth attempts free to release their claims. The
wait polls for cancellation and reports the stage and resource. When it
expires, the caller can still release its claim and try exact sizing.

Three paired macOS debug trials per stage used 1,500 gzip read pairs with
a 10 MiB description on the final R1 record. A separate process held
memory for another 500 ms after observing the growth wait. With a
two-second resource wait, quantification opened two FASTQ decoders instead
of five and preprocessing opened two instead of six in every trial.
All request, abundance, compressed trimmed-read, and QC digests matched.
Decoded scratch writes were zero in all trials. Median wall time moved from 0.901
to 0.778 seconds for quantification and from 1.432 to 1.334 for preprocessing.

Formatting, strict workspace Clippy, and 40 focused tests passed. The
tests cover the longer growth wait, competing waiters, disk refusal,
malformed FASTQ input, and exact pipeline replay. The `micro-ci` counter
gate passed with one decode per FASTQ and one hash per FASTQ input byte.
This batch adds 33 Rust lines, including the extended regression test.
[Growth wait measurements](../../bench/baselines/2026-11-24-configured-fastq-growth-wait.json)

### Keep FASTQ pairing proof in fixed memory

Streaming uses one digest per mate over length-prefixed read IDs and a
marker at each authenticated lane end. The digest stays the same size for
any lane count. A changed ID or the same reads distributed differently
across lanes fails the pairing check. The buffered and streaming paths
share the decoded byte counter and line limit checks.

Formatting, strict workspace Clippy, and 90 focused tests passed. Tests
cover reordered lane boundaries, consumed-byte changes, concatenated gzip
members, pipeline output identity, dependency recovery, and read retention.
On six paired `micro-ci` libraries, `quant-only` read each FASTQ once,
hashed one byte per FASTQ input byte, and wrote zero temporary bytes.
The batch removed 40 Rust lines.

### Validate buffered FASTQ records without copying lines

The download, recovery and exact-size scanners validate a complete LF record
in the decoder buffer. They copy only the normalized identifier for paired
checks. The mapping stream uses the same record parser. Mixed line endings
and records that span a buffer still use the bounded line reader. One
constructor sets per-mate decoding limits for quantification and preprocessing.

Four interleaved macOS ARM64 debug trials per build downloaded the same
250,000 paired 100-base fragments over loopback. Median command wall time
fell from 2.531 to 2.328 seconds. Each trial opened two decoders and matched
the request and both compressed payload digests. The timing series ran
separately from the integration suite after an overlapping series showed
more variance.

Ingest Clippy and 118 focused tests passed, including compound read IDs across
LF and CRLF mates and exact pipeline output replay. Both `micro-ci` builds
matched all six abundance digests, opened 12 decoders for 12 inputs and wrote
zero temporary FASTQ bytes. Both passed the `quant-only` counter gate. The
batch added 50 Rust lines. [Measurements](../../bench/baselines/2026-11-24-buffered-fastq-validation.json)

### Bound short FASTQ batches by their record limit

Parallel preprocessing now caps the bytes in each mate's batch by the
record limit and the largest admitted record. The decoder still reserves
room before copying a larger record. The tighter estimate lets compact
batches with short reads fit smaller pools.

On macOS ARM64 debug builds, 32 before-and-after comparisons covered
18,001 gzip read pairs of lengths 1/1, 20/20, 20/100, and 32/32 bases.
All four shapes completed at 80 MiB with two threads and at 84 MiB with
four threads. The earlier build refused each of those eight runs and
required one additional MiB among the capacities tested. All 28 revised
successes opened each FASTQ decoder once. Their request, QC, and compressed
trimmed FASTQ digests matched successful runs of the earlier build.
Reservations were 2.86–3.70 times measured peak RSS.

Formatting, strict workspace Clippy, and 78 focused tests passed,
including exact scientific output replay. Five paired long-read
calibration cases also stayed within the memory bound at 3.18–3.92 times
peak RSS. The immediate before-and-after builds matched the scientific
request, QC, and both compressed FASTQ digests for every long-read case.
The batch added four Rust lines including the tight-memory fixture case.

### Leave room for packed reads when fitting the match cache

When memory already limits the requested exact-match cache, quantification
also checks its wider streaming allowance. It chooses a smaller cache if
that makes the wider read buffers fit. A configured cache that fits the
usual allowance keeps its size. The mapper still admits larger buffers
before forwarding the corresponding reads.

The macOS ARM64 debug sweep compared 20 paired conditions using gzip
libraries of 24,000 fragments, two mapping threads, and one worker. With a
512 MiB requested cache, the old build refused three cases after opening the
decoders. The 100-base control now fits at 256 MiB, and the fixtures with
6,000 late 900/900- or 100/1,150-base pairs fit at 272 MiB. Each ran with a
64 MiB cache. Every revised case opened each FASTQ once, wrote zero decoded
scratch bytes, and matched the request and independently hashed abundance
file from its 1,024 MiB control. Both builds used the full 512 MiB cache in
those controls.

The three newly admitted cases reproduced on a second trial. At 224 MiB,
both builds cleared the `micro-ci` quantification counter gate, opened
12 decoders for 12 inputs, and matched all six abundance digests.
Formatting, strict workspace Clippy, and 96 focused tests passed, including
exact scientific pipeline replay and quantification recovery. The batch
added 57 Rust lines including the cache allocation regression.

### Keep FASTQ growth within a tight single-mapper pool

A pool with CPU capacity for one mapper now fits its optional match cache
against the wider streaming allowance, even when the usual initial buffers
fit with the full cache. Preprocessing retains the shortest observed record
across both mates. Once the observed prefix proves that even one compact
batch exceeds capacity, it reports the minimum required bytes directly.

The macOS ARM64 debug sweep covered 27 paired quantification cases with
24,000 fragments and a 64 MiB requested match cache. Seven cases that had
failed at 200–216 MiB completed with a 32 MiB cache. All revised runs opened
each mate once, wrote zero decoded scratch bytes, and matched the scientific
request and abundance digest from their 512 MiB controls. The controls kept
the full 64 MiB cache.

The preprocessing sweep matched QC and both compressed payload digests in
all 56 successful cases. Direct inspection of resource reservations confirmed
that three refusals at 81–84 MiB skipped the former exact sizing scan. The
batch added 12 Rust lines, including the cache regression checks.

Formatting, strict workspace Clippy, and 125 focused tests passed, including
exact scientific output replay. The `micro-ci` counter gate passed at 224 MiB
with 12 decoder opens for 12 FASTQ files, one hash pass per input byte, zero
decoded scratch bytes, and all six abundance digests unchanged.
[Measurements](../../bench/baselines/2026-11-24-tight-pool-fastq-growth.json)

### Hash export payloads during writing

Tables and survey summaries record their byte lengths and SHA-256 digests
as they are written. The writer shares the JSON encoding digest code.
After syncing, publication checks that the staged path still names the
written file and that its length matches the recorded count.

Paired macOS ARM64 debug exports of the same 16,384-gene by 128-sample
matrix gave these results. Output bytes include the copied provenance.

| Format | Payloads | Output bytes | Whole-file digest reads before | After |
| --- | ---: | ---: | ---: | ---: |
| TSV | 3 | 36,210,286 | 5 | 2 |
| CSV | 3 | 36,210,286 | 5 | 2 |
| AnnData | 2 | 10,844,665 | 4 | 2 |

Both builds recorded identical manifest entries. Independently reading
each exported file reproduced every listed digest and byte count.
Formatting, strict workspace Clippy, and 47 focused tests passed, including
survey publication and exact scientific output replay. The batch added
62 Rust lines.

### Fit preprocessing startup to live capacity

Preprocessing tries smaller batch and input envelopes against the pool's
current memory before waiting. If no speculative claim fits, it waits
for the memory needed to start one batch and grows that claim from
observed records. CPU and disk waits preserve the selected batch geometry.
The owning fence is checked before staging or decoding.

A 12,000-pair fixture starts with two preprocessing threads while a second
claim keeps less memory free than the wider compact startup requires. The
competing claim stays in place through EOF. The smaller reservation
completes within the available memory and reproduces both compressed
outputs and the scientific QC report from the roomy control.

The six-library `micro-ci` quantification counter gate passed with 12
decoder opens for 12 FASTQs. With preprocessing enabled, the final build
opened 24 decoders across the two stages, wrote zero decoded scratch bytes,
and matched all six abundance files from the first startup-policy trial.

Formatting, strict workspace Clippy, and 64 focused tests passed, including
exact scientific replay. The batch added 88 Rust lines, mostly for the
regression fixture.

### Bound paired preprocessing batches by each mate's shortest record

Streaming and exact inspection track the minimum record length of each mate.
The mate that reaches the byte target first bounds the whole batch's record
count. Across the live batch window, the memory estimate charges complete
pairs and can include the producer's one pending first mate. A later shorter
record updates admission before entering the fasterp batch.

A 5,001-pair fixture with late 700,000- and 600,000-byte descriptions
opened two decoders instead of six at 97 MiB. Its largest engine claim was
96.91 MiB against 31.84 MiB peak RSS in the verification run. At 94 MiB
the fixture still needed exact sizing. Three other asymmetric libraries
streamed with two decoder opens at 80 MiB after the earlier build refused
admission at that capacity. Their peak RSS was 29.16–34.63 MiB.

Across 78 configurations per build, all 60 matched successful cases
preserved both trimmed gzip digests and the QC report digest. The focused
reruns independently hashed the trimmed files and matched the roomy control.
The six-library `micro-ci` counter gate passed with 12 decoder opens for
quantification alone and zero decoded scratch. Preprocessing plus
quantification opened 24 decoders across the two stages and also wrote
zero decoded scratch.

Formatting, strict workspace Clippy, and 125 focused tests passed, including
the asymmetric regression and exact scientific output replay. The batch
added 41 Rust lines, including the fixtures.

### Reuse decoder memory after consuming a long FASTQ record

Preprocessing budgets the native batch and the decoder's live scratch
separately. Consuming an oversized refill releases its description storage
from the next growth estimate. The native batch still carries the input
record, and retained sequence and quality buffers stay covered. If the
wide startup window leaves less free memory than it uses for queued batches,
preprocessing starts with the existing compact batch geometry.

Both 5,001-pair description fixtures opened two decoders instead of six
at 94, 95, and 96 MiB. The revised run at 94 MiB peaked at a 91.70 MiB
engine claim and 30.69–30.91 MiB RSS. Both fixtures streamed at 92 and
93 MiB, where the earlier build refused admission. At 91 MiB both builds
refused. A single-end description fixture went from three decoder opens
to one at 86 MiB.

All 23 matched successful cases across the 32 configurations per build
preserved independently checked gzip digests and the QC report digest.
Every successful revised configuration matched its roomy control and
wrote zero decoded scratch. The six-library `micro-ci` quantification
counter gate passed. The paired preprocessing and quantification control
matched six abundance digests, opened 24 decoders across both stages, and
wrote zero decoded scratch in each build. Its debug runs took 10.31 and
10.34 seconds.

Formatting, strict workspace Clippy, and 125 focused tests passed,
including exact scientific output replay and the scratch lifetime check.
The batch added 74 Rust lines.

### Replace the preprocessing sizing scan with a streaming retry

Preprocessing uses the same reader and resource estimate for the initial
attempt and a compact retry. If the wider attempt cannot grow, it releases
its reservation and staged gzip files. The retry admits the observed
prefix before reopening the input, uses a single compact batch, and
validates later records before admitting them. Each successful attempt
authenticates all lanes through EOF. A second growth refusal terminates
with the resource-admission condition used by the non-strict bypass guard.

Of 41 configurations per build, the 27 successful matching cases preserved
both the independently checked trimmed gzip digests and the QC report.
Three long-description single-end cases used two decoder opens instead of
three at 101, 115, and 116 MiB. The two opportunities to open the stream
were processing attempts. A paired long-description fixture completed at
111 and 113 MiB after earlier admission refusals in the sizing path. It
opened each mate twice and matched the roomier control. Its peak RSS was
44.19–44.23 MiB. No revised run reserved a preprocessing sizing phase.

The six-library `micro-ci` quantification gate passed with 12 decoder
opens. Preprocessing plus quantification kept 24 opens and zero decoded
scratch bytes across the two stages, with all six abundance digests
matching between builds. Formatting, strict workspace Clippy, and 133
focused tests passed, including exact scientific output replay and the
compact-retry regression. The batch removed 59 Rust lines.

### Replace the quantification sizing scan with a streaming retry

Quantification can release a run claim after a failed live growth attempt
and reserve the prefixes observed by both readers before reopening the
same witnessed inputs. The second attempt uses the same mapper settings.
Reads beyond the observed prefix can grow the reservation before the
mapper receives them. Removing the exact sizing path also removes its
separate shape checks. Download validation retains its lane scanner.

Three paired debug trials per thread count used 1,500 read pairs at 512
MiB, with a 10 MiB description in the last R1 record and a competing claim
held until the initial mapping attempt released its reservation. Decoder
opens fell from five to three with one mapping thread and six to four with
two. Median wall time fell from 1.356 to 1.298 seconds and from 1.393 to
1.341 seconds, respectively, including the configured one-second wait.
Neither build wrote decoded scratch. Every trial matched the roomy
control's scientific request and independently hashed abundance payload.
Both builds passed the six-library `micro-ci` quantification counter gate
with 12 decoder opens, one hash pass per input byte, and matching abundance
digests. [Measured trials](../../bench/baselines/2026-11-24-quant-streaming-retry.json)

The reader tests exercise the current streaming allowance for record size,
batch growth, changed sources, and decoded limits. The generated-record
oracle checks both download validation and quantification. Formatting,
strict workspace Clippy, 185 ingest tests, 42 focused CLI tests, and 23
scientific reference tests passed. The CLI checks included exact scientific
output replay. The batch removed 182 Rust lines.

### Return consumed quantification scratch to the shared pool

Unstranded counting with sequence-only mapping returns the allowance for a
large discarded record buffer at the next refill. It keeps the retained
sequence and quality allowance, packed batch bounds, and counting capacity.
Large reductions are limited to one per mate per second. The paired reader
shares the revised allowance before either mate can admit more input.

The contention test fills the pool while the first reader has a reservation
for a consumed 2 MiB description. The other claim is refused 4 MiB of growth
before the refill and obtains it afterward. The first reader consumes and
authenticates the remainder of the same input.

Three paired macOS ARM64 debug trials per cohort used two workers with two
mapping threads each and a 512 MiB pool. The second cohort adds a combined
1.5 MiB description and separator to the first record of one mate.

| Cohort | Median wall seconds | Median peak RSS | Final claim for the affected run |
| --- | ---: | ---: | ---: |
| Six ordinary paired libraries | 1.366 → 1.360 | 196.4 → 196.5 MiB | 171.8 → 171.8 MiB |
| Six libraries with an early large record | 1.625 → 1.405 | 195.9 → 198.1 MiB | 177.7 → 171.8 MiB |

Every trial opened 12 decoders, hashed one FASTQ payload's worth of bytes,
and wrote zero decoded scratch. Each cohort matched all six scientific
requests, independently hashed abundance files, and FASTQ summaries.
Formatting, strict workspace Clippy, and 86 focused tests passed, including
the exact scientific pipeline replay. The batch added 188 Rust lines.
[Paired trials](../../bench/baselines/2026-11-25-quant-consumed-scratch-release.json)

### Share the fixed process allowance across quantification workers

The resident index reservation carries the existing 64 MiB fixed process
allowance while any worker uses the index. Each run reserves
their own mapping buffers, thread stacks, match caches, and output work.
A standalone run keeps the same combined index and mapper allowance. An
idle index holds the shared allowance until the group evicts it.

Three paired macOS ARM64 debug trials used two libraries of 24,000 read
pairs, with selected 17 kb reads in each batch. Both builds opened four
decoders for the four FASTQs in every trial.

| Pool | Simultaneous run claims | Median wall seconds | Peak reservation | Peak RSS |
| --- | ---: | ---: | ---: | ---: |
| 420 MiB | 1 → 2 | 0.793 → 0.540 | 328.1 → 395.8 MiB | 142.7 → 217.5 MiB |
| 448 MiB | 1 → 2 | 0.797 → 0.556 | 308.5 → 395.8 MiB | 142.6 → 216.2 MiB |
| 480 MiB | 2 → 2 | 0.519 → 0.545 | 459.8 → 395.8 MiB | 213.8 → 217.6 MiB |
| 512 MiB | 2 → 2 | 0.496 → 0.484 | 459.8 → 395.8 MiB | 215.5 → 213.8 MiB |

The one-pair-per-capacity sweep kept one-pass decoding at 360–408 MiB
and observed overlap at 400 and 408 MiB with the revised build. A
single-worker control and a concurrent preprocessing and quantification
control kept their decoder counts. Across all trials, scientific request
digests, independently hashed abundance files, FASTQ summaries, and
relevant trimmed payloads and QC digests matched. Hash volume did not
change and decoded scratch writes were zero.

Formatting, strict workspace Clippy, and the focused quantification and
admission tests passed. Exact pipeline replay and the public yeast reads
also passed. The batch added 10 Rust lines including the shared
reservation assertion.
[Paired trials](../../bench/baselines/2026-11-25-quant-shared-process-allowance.json)

### Return consumed preprocessing scratch to the shared pool

Preprocessing returns large decoder buffers after the reader hands off an
oversized refill. It retains the fasterp batch allowance, the decoder's
sequence and quality buffers, and the compressed-output disk promise.
Quantification and preprocessing use the same threshold and cadence for
returning decoder memory.

The live contention test admits a competing memory claim during trimming.
The new claim needs 4 MiB beyond the capacity free at the earlier decoder
peak. Trimming completes with that claim held.

Three paired macOS ARM64 debug trials per case used 12,000 read pairs.
The long-description fixtures added 2 MiB to the first or last R1 header.

| Fixture | Threads | Final engine claim | Median wall time |
| --- | ---: | ---: | ---: |
| Ordinary | 2 | 93.0 → 93.0 MiB | 0.875 → 0.873 s |
| First description | 2 | 152.9 → 140.9 MiB | 0.931 → 0.940 s |
| Last description | 2 | 152.9 → 140.9 MiB | 0.924 → 0.927 s |
| First description | 1 | 105.1 → 93.1 MiB | 1.250 → 1.251 s |

Every trial opened each FASTQ decoder once and wrote zero decoded scratch.
The request, trimmed gzip payloads, QC, and hashed byte counts matched.
Peak RSS differed by less than 0.2 MiB across paired case medians.
Formatting, strict workspace Clippy, and 76 focused tests passed, including
the live contention test and exact output replay. The batch added 126
Rust lines.
[Paired trials](../../bench/baselines/2026-11-25-preprocess-consumed-scratch.json)

### Return drained preprocessing batches before waiting

When a larger FASTQ record requires waiting after fasterp drains the batch
window to one, preprocessing returns the drained memory to the shared pool.
It retains the current reader and batch allowance and the compressed-output
disk promise. The consumed-scratch path uses the same reservation update.

Fourteen paired macOS ARM64 debug trials used a 12,000-pair library with
a 4 MiB description on the last R1 record. A second process held memory
until the engine claim shrank by at least 2 MiB or its first attempt
released it. Three pairs each measured both affected capacities and
a 144 MiB control. The other settings used one pair each.

| Initially available | Decoder opens | Engine claims | Median wall time |
| --- | ---: | ---: | ---: |
| 110 MiB | 4 → 2 | 2 → 1 | 3.183 → 1.025 s |
| 116 MiB | 4 → 2 | 2 → 1 | 2.980 → 1.012 s |
| 144 MiB | 2 → 2 | 1 → 1 | 0.958 → 0.974 s |

In the six improvements, the active claim shrank by about 9.3 MiB and
the run avoided hashing the 922,431 compressed input bytes again. The
120 and 124 MiB trials still retried. All trials matched request hashes,
trimmed gzip files and QC, and wrote zero decoded scratch.

The regression test makes a competing claim return only after the
original engine claim shrinks, then checks that the original attempt
finishes. Formatting, strict workspace Clippy, and 77 focused tests
passed, including exact output replay. The batch added 116 Rust lines
including the regression test.
[Paired trials](../../bench/baselines/2026-11-25-preprocess-drained-batch-growth.json)

### Reuse the admitted extractor witness during the private copy

Fresh physical extraction skips cache planning when the leased run has
no committed, unretired extraction history. Evidence selection and
historical reuse keep their existing verification. The native stage uses
the admitted tool size and scientific request. It checks the selected
executable's path and size before copying and authenticates the bytes
during that copy. Source and tool checks still run after native execution
and before publication.

Three paired macOS ARM64 debug trials per case extracted a synthetic
64-pair archive. The project and archive were on APFS. The second case
used a freshly written 8 MiB mock executable on journaled HFS+.

| Executable | SHA-256 bytes during native execution | Median command wall time |
| --- | ---: | ---: |
| Ordinary APFS | 0 → 0 | 348 → 324 ms |
| Recently written HFS+ | 33,554,548 → 16,777,274 | 1,030 → 732 ms |

On HFS+, the removed capture previously required two digest passes
before the copy. Both builds produced the same scientific request and
byte-identical FASTQs in every paired trial. A follow-up run on each
project selected its original extraction generation.
[Paired trials](../../bench/baselines/2026-11-25-extract-first-run.json)

### Return consumed decoder scratch before waiting for growth

Preprocessing now reprices decoder scratch before entering a live memory
wait, including in serial mode. Each mate's scratch allowance can shrink
to its current refill or pending request. The pending allocation is still
gated. Engine batches, retained sequence and quality buffers, and the
compressed-output disk promise stay covered.

Seventeen paired macOS ARM64 debug trials used a 12,000-pair library with
a 4 MiB description on the final R1 record. A peer process held the
difference between the 320 MiB pool and initial availability. It returned
memory when the original engine claim shrank during a wait or ended.

| Initially available | Decoder opens | Median wall time |
| --- | ---: | ---: |
| 102 MiB | 4 → 2 | 3.404 → 1.291 s |
| 110 MiB | 4 → 2 | 3.369 → 1.294 s |
| 118 MiB | 4 → 2 | 3.402 → 1.298 s |
| 122 MiB | 2 → 2 | 1.246 → 1.236 s |

Each table row is the median of three paired trials. The 106 and 114 MiB
checks also went from four decoder opens to two. Eleven improved trials
returned 12,593,640 bytes before waiting and avoided hashing the same
922,431 compressed input bytes again. The 90, 94 and 98 MiB checks still
retried. Ten parallel controls with a long final record on each mate
kept one decode per FASTQ from 144 to 180 MiB. Every pair matched the
request and trimmed gzip and QC digests. Decoded scratch writes stayed
at zero.

The regression fixture covers both serial scratch release and parallel
batch draining while a competing reservation is active. Formatting,
strict workspace Clippy, and 77 focused tests passed, including exact
output replay. The batch added 28 Rust lines including the test changes.
[Paired trials](../../bench/baselines/2026-11-25-preprocess-stalled-decoder-scratch.json)

### Return quantification decoder scratch during live growth

Unstranded sequence-only quantification returns excess decoder scratch
after the mate reaches a refill boundary and before entering a capacity
wait. Packed batches, EC state, retained sequence and quality, and
pending output remain covered. A scratch release updates the allowance
both mates use even when the following growth request is denied.

Eighteen paired macOS ARM64 debug trials used 12,000 read pairs, with a
1,310,720-base sequence in the last R1 record. One mapping thread ran in a
512 MiB pool. The peer process held the balance above the starting
availability until the original mapping claim shrank during a wait or
ended. Selected settings used three paired trials.

| Initially available | Decoder opens | Median wall time |
| --- | ---: | ---: |
| 160 MiB | 4 → 2 | 1.671 → 0.467 s |
| 172 MiB | 4 → 2 | 1.671 → 0.463 s |
| 188 MiB | 4 → 2 | 1.663 → 0.462 s |
| 416 MiB | 2 → 2 | 0.410 → 0.412 s |

The 416 MiB control used two paired trials. Across 13 affected trials
at seven capacities, the active claim returned 4,730,849 bytes before
waiting and the original decoders completed. At 148, 152 and 156 MiB both
builds retried. Every long-read trial matched the scientific request,
abundance file, FASTQ summary and hash volume, with zero decoded scratch
writes. An additional 39 paired controls with long descriptions or
changing mate lengths matched decoder counts and output digests for all
36 successes. The three refusals occurred in both builds before mapping
admission.

The regression tests cover a competing claim gaining 4 MiB before growth
and both mates seeing the smaller allowance after a refused request.
Formatting, strict Clippy, and 121 focused tests passed. The
`micro-ci` counter gate passed at 224 MiB, with 12 decoder opens for 12
inputs and no decoded scratch writes. The batch added 139 Rust lines
including the regression tests.
[Paired trials](../../bench/baselines/2026-11-25-quant-stalled-decoder-scratch.json)

### Lend idle CPU during serial quantification growth

When the only mapping thread pauses on memory admission, it can return
its CPU slot while retaining its live memory, disk and decoder state.
It reacquires CPU and memory together before reading further. Parallel
mapping and preprocessing retain their existing reservation policy.

Nine paired macOS ARM64 debug trials used 12,000 read pairs and a
1,310,720-base sequence in the last R1 record. A live competing process
held the rest of a 512 MiB pool. It needed the pool's single CPU slot to
finish and release memory. In the new runs it held the borrowed slot
for 350 ms. In the earlier runs the fixture released the competing
claim when the first mapping attempt ended.

| Initially available | Decoder opens | Median wall time |
| --- | ---: | ---: |
| 148 MiB | 4 → 2 | 1.685 → 0.826 s |
| 152 MiB | 4 → 2 | 1.684 → 0.828 s |
| 156 MiB | 4 → 2 | 1.697 → 0.826 s |

All 18 runs reproduced the same scientific request, abundance digest,
FASTQ summary and compressed FASTQ hash volume, with zero decoded
scratch writes. The `micro-ci` counter gate also reproduced all six
abundance files and opened each FASTQ once. Formatting, strict
workspace Clippy, and 93 focused tests passed. The regression fixture
checks that the decoder remains open while both CPU slots in its test
pool are occupied and sees its CPU claim restored before completion.
The batch added 51 Rust lines.
[Paired trials](../../bench/baselines/2026-11-25-quant-idle-cpu-growth.json)

### Return unused mapping capacity during a serial FASTQ wait

When an unstranded serial mapper waits for its next refill, the
reservation can shrink to the bounds common to the admitted and pending
prefixes. These bounds cover live decoder scratch, retained sequence
lengths, packed reads and accumulated counts. Further decoding still
requires the pending reservation. Parallel mappers keep their prior
allowance for queued work.

The mixed-length fixture added 3,000- and 3,100-base R2 records before
the existing late 1,310,720-base R1 record. A competing process held
the remaining memory in a 512 MiB pool and needed another 128 KiB to
finish. It took no CPU slots. At 156 MiB initially available, the
revised mapper returned 473,960 bytes while paused. All three paired
trials went from four decoder opens to two. Median wall time fell
from 1.693 to 0.565 seconds.

The mixed fixture still retried at 148 and 152 MiB. The original
fixture, with ordinary R2 reads, still retried at all three capacities.
Across 30 runs, each fixture matched its own scientific request,
abundance digest, FASTQ summary and input hash volume, with zero
decoded scratch writes. The `micro-ci` counter gate matched all six
abundance digests with one decode per input. Formatting, strict
workspace Clippy and 90 focused tests passed. This batch added 40
Rust lines including the regression test.
[Paired trials](../../bench/baselines/2026-11-25-quant-retained-prefix-growth.json)

### Fit the quantification cache around active memory claims

When only one mapper fits the CPU budget and CPUs are idle, quantification
now sizes the optional match cache around live memory claims. A graph that
the same index group already holds counts once. Admission still applies
the full memory and disk bounds, including the engine's cache restoration
allowance. The result manifest records the actual cache allocation.

Three paired trials per setting repeated both 12,000-pair fixtures on
macOS ARM64. A separate process held the rest of a 512 MiB pool and
needed another 128 KiB to finish. With 148, 152 or 156 MiB initially free,
the mapper allocated a 16 MiB cache from a 32 MiB request. It returned
5,359,073 to 5,820,713 bytes while paused, so the peer could finish before
the decoders closed. The ordinary fixture went from four decoder opens
to two at all three capacities. The mixed fixture did the same at the two
lower capacities and kept two opens at 156 MiB.

Where a retry was avoided, median wall time changed from 1.64–1.71 seconds
to 0.52–0.54 seconds. The uncontended controls retained the 32 MiB cache
and opened each mate once. Across 48 runs, each fixture matched its
scientific request, abundance digest, validated read summary and input
hash volume, with zero decoded scratch writes. The `micro-ci` counter
gate matched all six abundance digests with one decode per input.
Formatting, strict workspace Clippy and 82 focused tests passed.
The measurements cover peers already holding memory when mapping starts.
[Paired trials and counter gate](../../bench/baselines/2026-11-25-quant-live-cache-fit.json)

### Return the temporary copy allowance while a preprocessing refill waits

A preprocessing decoder can enter a memory wait before extending a line
buffer or copying a normalized record. During that wait, the active mate
returns the allowance for the temporary allocation. Its current lines, the
other mate's buffers, engine batches, and the output promise stay covered.
The pending allocation must be admitted before the refill resumes.

The macOS ARM64 debug fixture used 12,000 read pairs and a 4 MiB
description on the last R1 record. A separate process held the rest of
the 320 MiB pool and needed another 128 KiB. With 82, 85, 87 or 89 MiB
initially available, all 12 paired trials went from four decoder opens to
two. The paused reservation returned 1.74–4.19 MB to the pool. Each trial
avoided hashing the same 822,239 compressed input bytes again.

| Initially available | Decoder opens | Median wall time |
| --- | ---: | ---: |
| 82 MiB | 4 → 2 | 3.449 → 1.466 s |
| 85 MiB | 4 → 2 | 3.460 → 1.454 s |
| 87 MiB | 4 → 2 | 3.591 → 1.582 s |
| 89 MiB | 4 → 2 | 3.684 → 1.664 s |
| 102 MiB | 2 → 2 | 1.367 → 1.381 s |
| No competing claim | 2 → 2 | 1.234 → 1.241 s |

All 36 runs matched the scientific request, validated FASTQ summary,
trimmed gzip files and QC report. Decoded scratch writes stayed at zero.
The six-library `micro-ci` pipeline reproduced all abundance digests,
with 24 decoder opens across preprocessing and quantification. Formatting,
strict workspace Clippy, and 47 focused tests passed. The measurements
cover the tested settings from 82 through 102 MiB.
[Paired trials and pipeline counters](../../bench/baselines/2026-11-25-preprocess-paused-refill.json)

### Lend idle CPU during serial preprocessing growth

When the serial fasterp reader waits for more memory, it can lend its CPU
slot while retaining its live memory, disk allowance and open readers. The
next refill starts only once the reservation covers both CPU and memory.
Parallel preprocessing retains its CPU allocation while workers may be active.

The macOS ARM64 debug fixture used 12,000 read pairs and a 4 MiB
description on the final R1 record. A competing process held the remaining
memory in a 320 MiB pool. It needed the pool's only CPU slot for 350 ms to
finish and release that memory. In the earlier runs the peer released its
claim when the first preprocessing attempt ended so the retry could proceed.

| Initially free | Decoder opens | Median wall time |
| --- | ---: | ---: |
| 82 MiB | 4 → 2 | 3.520 → 1.785 s |
| 86 MiB | 4 → 2 | 3.561 → 1.822 s |
| 89 MiB | 4 → 2 | 3.753 → 1.983 s |
| 102 MiB | 4 → 2 | 3.428 → 1.645 s |
| No competing claim | 2 → 2 | 1.262 → 1.268 s |

Each row summarizes three alternating pairs. All 30 runs matched the
scientific request, trimmed gzip files, QC report, and validated read
summary. The 12 revised contended runs each saved one complete hash pass
of 822,239 compressed input bytes and wrote no decoded scratch. The
regression case confirms that a competing claim can hold both available CPU
slots through an admission check while the original readers stay open. The serial
claim has its CPU slot back at completion. The batch added 23 Rust lines,
including the expanded fixture. Formatting, strict workspace Clippy,
22 preprocessing tests and both exact scientific output tests passed.
The six-library `micro-ci` run opened 24 decoders across preprocessing and
quantification, wrote zero decoded scratch and matched all six prior
abundance digests. The paused-refill fixture also matched its prior FASTQ
and QC digests. Its historical request digest differs from the one shared
by both builds in this comparison.
[Paired trials and pipeline counters](../../bench/baselines/2026-11-25-preprocess-idle-cpu-growth.json)

### Lend idle worker slots during parallel preprocessing growth

The parallel reader already drains submitted batches before waiting for
more memory. It now lends the idle worker slots on that wait and keeps
one slot for gzip cleanup if it has to stop. It reacquires every slot
before reading again. Serial preprocessing and quantification use the
same reservation method to state how many idle slots they can lend.

The macOS ARM64 debug fixture reused 12,000 read pairs with a 4 MiB
description on the final R1 record. A second process held the rest of the
320 MiB pool and needed the idle slots for 350 ms. The earlier build
reopened both decoders after that process released its claim. Each row
summarizes three alternating pairs of runs.

| Worker threads | Initially free | Decoder opens | Median wall time |
| ---: | ---: | ---: | ---: |
| 2 | 106 MiB | 4 → 2 | 2.891 → 1.349 s |
| 2 | 110 MiB | 4 → 2 | 2.889 → 1.309 s |
| 4 | 125 MiB | 4 → 2 | 2.926 → 1.341 s |
| 4 | 130 MiB | 4 → 2 | 2.823 → 1.320 s |
| 2 | No competing claim | 2 → 2 | 0.931 → 0.929 s |
| 4 | No competing claim | 2 → 2 | 0.926 → 0.927 s |

All 36 runs matched the scientific request and validated read summary.
The trimmed gzip and QC digests matched within each thread setting. Each
revised contended run saved 822,239 bytes of FASTQ hashing and wrote zero
decoded scratch. All revised commands restored their slots before
publication and released the reservations when finished. The six-library
`micro-ci` pipeline matched all six abundance digests, opened 24 decoders
across both stages, and wrote zero decoded scratch. Formatting, strict
Clippy on the affected targets, and 75 focused tests passed. The batch
removed 13 Rust lines. [Paired trials and pipeline counters](../../bench/baselines/2026-11-25-preprocess-parallel-cpu-growth.json)

### Return the temporary copy allowance while serial quantification waits

When an unstranded serial quantification reader pauses for memory, the
mapping claim can return the allowance for its pending line allocation or
normalized refill copy. The existing line buffers, the other mate's
decoder and the mapper's state stay covered. The reader must reacquire
the full allowance before decoding further.

The macOS ARM64 debug fixture used 12,000 read pairs and a 1,310,720-base
sequence on the last R1 record. Its peer waited until mapping started
before claiming memory in the 512 MiB pool. Quantification kept its 32 MiB
match cache in every run. The peer needed another 128 KiB to finish and
released the claim after acquiring those bytes or after the first mapping
attempt ended. Each row summarizes three alternating pairs.

| Memory left by peer | Decoder opens | Median wall time |
| --- | ---: | ---: |
| 148 MiB | 4 → 2 | 1.854 → 0.637 s |
| 152 MiB | 4 → 2 | 1.706 → 0.565 s |
| 156 MiB | 4 → 2 | 1.767 → 0.599 s |
| 160 MiB | 2 → 2 | 0.627 → 0.570 s |
| 164 MiB | 2 → 2 | 0.545 → 0.576 s |
| No competing claim | 2 → 2 | 0.516 → 0.457 s |

All 36 runs matched the scientific request, abundance digest and read
summary. Each hashed 832,753 compressed FASTQ bytes and wrote zero bytes
of decoded scratch. The regression fixture requires a peer to take both
CPU slots and grow its memory while the reader stays open, then verifies
that the reader restores its claim. Formatting, strict Clippy on the
affected targets, 16 streaming tests and two exact output tests passed.
The six-library `micro-ci` counter gate at 224 MiB reproduced all six
abundance digests, opened each FASTQ once and wrote zero decoded scratch.
[Paired trials](../../bench/baselines/2026-11-25-quant-paused-refill.json)

### Return the temporary copy allowance during parallel quantification

An unstranded quantification reader now returns its temporary copy allowance
at a memory wait with parallel mapping too. The remaining reservation covers
both readers' live buffers and the mapper's in-flight work and CPU slots. The
reader restores the full allowance before it resumes decoding.

The 12,000-pair debug fixture used a 655,360-base final R1 record, two
mapping threads and a 32 MiB cache in a 512 MiB pool on macOS ARM64. A
competing process arrived after mapping started and needed another 128 KiB to
finish. The fixture observed the mapping memory wait and the available bytes
before asking the peer to grow. Each row summarizes three alternating pairs.

| Memory left by peer | Decoder opens | Median wall time |
| --- | ---: | ---: |
| 174 MiB | 2 → 2 | 0.468 → 0.481 s |
| 175 MiB | 4 → 2 | 1.497 → 0.457 s |
| 176 MiB | 4 → 2 | 1.487 → 0.439 s |
| 177 MiB | 4 → 2 | 1.482 → 0.473 s |
| 178 MiB | 2 → 2 | 0.430 → 0.463 s |
| No competing claim | 2 → 2 | 0.313 → 0.310 s |

All 36 runs matched the scientific request, abundance digest, read summary
and hash volume, with zero decoded scratch writes. The six-library
`micro-ci` gate preserved all six abundance digests and opened each FASTQ
once. The regression test requires the pending copy allowance in addition
to consumed scratch and checks the restored reservation. Formatting,
strict Clippy on the affected crates and all 27 focused tests passed.
[Paired trials](../../bench/baselines/2026-11-25-quant-parallel-paused-refill.json)

### Keep FASTQ readers open with strand inference

Positional quantification admits memory for its byte-limited strand-inference
prefixes separately. Automatic and explicit strand modes therefore use the
same decoder scratch release as unstranded mapping. The single-thread paired
trace uses a full-record allowance because its diagnostic output needs the
headers and qualities.

The macOS ARM64 debug fixture used 12,000 read pairs, a 655,360-base final R1
sequence and a 32 MiB match cache. A peer entered after mapping began in the
512 MiB pool and needed another 128 KiB. Each tested contended setting went
from four decoder opens to two.

| Case | Memory left by peer | Median wall time |
| --- | ---: | ---: |
| Automatic, balanced pairs | 168–224 MiB | 1.676–1.689 → 0.532–0.542 s |
| Explicit forward | 184 MiB | 2.088 → 0.792 s |
| Explicit reverse | 184 MiB | 2.100 → 0.785 s |
| Automatic, prefix ends inside the first header | 184 MiB | 1.657 → 0.525 s |
| Automatic, inferred forward, one thread | 184 MiB | 1.656 → 0.526 s |
| Automatic, inferred forward, two threads | 208 MiB | 1.564 → 0.491 s |

All 70 runs matched their paired scientific requests, orientation evidence,
abundance digests, read summaries and hash counts, with no decoded scratch
writes. The forward-inferred library also matched across one and two threads.
When the prefix ended inside the first header it supplied zero complete
samples, while quantification still processed all 12,000 pairs. The six-library
`micro-ci` counter gate reproduced all six abundance digests and used one decode
per FASTQ. Formatting, strict Clippy and 22 focused tests passed.
[Paired trials](../../bench/baselines/2026-11-25-quant-orientation-paused-refill.json)

### Verify the first shared view at replacement

Shared publication verifies every producer file before acquiring its blobs.
After all blob locks are held, it checks the later targets as a group and
checks the first target in its existing materialization step. That step
authenticates the target before the first rename. Each subsequent
materialization still checks its own target before replacing it.

Three paired macOS ARM64 debug trials per layout used a fresh project and a
loopback HTTP origin. The archive was 9 MiB. The paired fixture contained
30,000 read pairs with 100- and 125-base mates.

| Layout and input | Median SHA-256 bytes before → after | Median wall time before → after |
| --- | ---: | ---: |
| HFS+ project and store, archive | 113,278,785 → 103,845,869 | 1.605 → 1.538 s |
| HFS+ project and store, paired FASTQ | 31,626,044 → 30,296,029 | 1.495 → 1.572 s |
| HFS+ project without a store, archive | 28,342,278 → 28,342,278 | 0.806 → 0.829 s |
| APFS project and store, archive | 66,075,529 → 66,075,529 | 0.891 → 0.856 s |

The shared HFS+ archive saved about one payload pass. The FASTQ-only digest
counter fell by exactly 1,334,283 bytes in every paired trial, the compressed
length of the first view in hash order. All 24 runs matched their requests and
published bytes with one GET and one publisher MD5 pass per file. Shared and
project files were independent read-only inodes. Formatting, strict Clippy and
56 focused tests passed, including staged corruption, cancellation and exact
scientific output identity.
[Paired transfer measurements](../../bench/baselines/2026-11-25-first-shared-view-verification.json)

### Reuse archive authentication inside extraction source checks

Extraction verifies its archive against the payloads authenticated by the
complete download seal. Each check still requires that exact path, size,
and digest to be physically present. The retained cleanup test confirms
that a trashed archive can prove lineage and becomes eligible for extraction
again only after restoration. Extraction still authenticates its frozen copy.

Three paired macOS ARM64 debug trials per case timed quantification after
the archive download and reference preparation. An opaque synthetic archive
and a controlled decoder supplied the same 32 reads to both builds. A second
HFS+ control advanced only the archived file's modification time by one hour
before the measured command, keeping its digest cache ineligible.

| Filesystem and archive | Median SHA-256 bytes before → after | Median wall time before → after |
| --- | ---: | ---: |
| Journaled HFS+, 8 MiB | 109.28 → 84.11 MB | 1.423 → 1.243 s |
| Journaled HFS+, 24 MiB | 176.37 → 100.87 MB | 1.956 → 1.397 s |
| Journaled HFS+, uncached 8 MiB | 109.28 → 84.12 MB | 1.442 → 1.248 s |
| Journaled HFS+, uncached 24 MiB | 327.37 → 251.85 MB | 2.912 → 2.370 s |
| APFS, 8 MiB | 44,011 → 44,011 bytes | 0.330 → 0.318 s |
| APFS, 24 MiB | 44,013 → 44,013 bytes | 0.347 → 0.340 s |

The uncached control saved approximately three archive lengths in each of
its six pairs. One ordinary 24 MiB HFS+ pair used more hashing after the
change. Those runs can become eligible for digest reuse during the command.
All 18 pairs matched four scientific requests and the archive, FASTQ, and
abundance digests. Each run opened the FASTQ once and wrote zero decoded
scratch bytes. Formatting, strict workspace Clippy and 59 focused tests
passed, including archive cleanup and restoration, shared views, and both
exact scientific output checks. The batch added 19 Rust lines.
[Paired archive measurements](../../bench/baselines/2026-11-25-archive-presence-verification.json)

### Authenticate archives under the extraction allowance

The scheduler selects the committed archive witness for an owned attempt.
Extraction authenticates the complete download under its own resource claim
before decoding. Recovery still verifies the physical archive before choosing
extraction over restoration or another download. Publication verifies the
archive and tool before preparing shared views and again before committing.
Those checks cover changes during decoding without a separate post-decode
hash. The existing mutation tests now require the typed input-changed error.

The previous archive-verification binary served as the exact baseline for
three paired trials per case. Each trial used the same synthetic archive
and 32 reads as the earlier comparison. Reference preparation and the
loopback download finished before the timed command.

| Filesystem and archive | Median SHA-256 bytes before → after | Median wall time before → after |
| --- | ---: | ---: |
| Journaled HFS+, uncached 8 MiB | 84.11 → 67.34 MB | 1.258 → 1.129 s |
| Journaled HFS+, uncached 24 MiB | 251.85 → 201.51 MB | 2.466 → 2.066 s |
| Journaled HFS+, ordinary 24 MiB | 176.37 → 75.68 MB | 1.892 → 1.221 s |
| APFS, ordinary 24 MiB | 43,748 → 43,748 bytes | 0.390 → 0.356 s |

All six uncached pairs saved approximately two archive lengths of hashing.
The savings in the ordinary HFS+ pairs varied from near zero to four archive
lengths as files became eligible for caching. All 12 pairs matched four
scientific requests and the recorded archive, FASTQ, and abundance digests.
Each run opened the FASTQ once and wrote zero decoded scratch bytes.

Formatting, strict workspace Clippy, and 74 focused tests passed on macOS
ARM64. The tests cover changed sources during extraction, cancellation,
recovery, shared publication, and exact scientific outputs. This batch
added 10 Rust lines.
[Paired scheduler and publication measurements](../../bench/baselines/2026-11-25-archive-handoff-verification.json)

### Verify each bound producer once

A binding groups its inputs by committed producer and verifies each complete
seal once. It matches each dependency against that same seal and its
authenticated payload inventory. Missing managed inputs still require the
producer's pruning proof. The test accepts a lawfully pruned input and
rejects a corrupt file recreated at that path. External inputs still receive
their own content and retention checks.

Three checks per build used the same synthetic producers and historical
count requests on macOS ARM64 with the digest cache disabled for the timed
operation. The paired producer held two 8 MiB inputs. The archive producer
held one 24 MiB input. Each producer also held a three-byte manifest.

| Binding | SHA-256 bytes before → after | SQLite statements before → after | Median check time before → after |
| --- | ---: | ---: | ---: |
| Two inputs from one producer | 50,331,654 → 16,777,219 | 65 → 30 | 341 → 115 ms |
| One archive input | 50,331,651 → 25,165,827 | 40 → 30 | 336 → 172 ms |

Each measured check hashed one complete producer inventory after the change.
All request and input digests matched. Formatting, strict workspace Clippy,
and 77 focused tests passed, including both exact scientific output checks.
An extractor validation test failed in parallel and passed by itself. The
grouped rerun passed with that case using the existing isolated runner.
This batch added 52 Rust lines.
[Binding verification measurements](../../bench/baselines/2026-11-25-producer-binding-verification.json)

### Fit the match cache to live memory with multiple CPU slots

An idle quantification pool now supplies its live memory limit when it has
more than one mapper slot. When the configured cache fits the total pool
limit, the live limit reduces the optional cache only if the smaller
allocation makes the wider streaming estimate fit beside the existing claim.

The macOS ARM64 debug comparison used 12,000 pairs with a 1,310,720-base
final R1 record. The pool had two CPUs and 512 MiB. Quantification used
one worker and one thread. The peer held memory without CPU slots and
needed another 4 MiB. Each row is based on three alternating pairs of runs.

| Initial memory available | Decoder opens | Median wall time |
| --- | ---: | ---: |
| 148 MiB | 4 → 2 | 1.664 → 0.530 s |
| 152 MiB | 4 → 2 | 1.670 → 0.531 s |
| 156 MiB | 4 → 2 | 1.689 → 0.525 s |
| No competing claim | 2 → 2 | 0.391 → 0.392 s |

The revised contended trials used 16 MiB of the requested 32 MiB cache.
All nine returned 7,980,534 bytes during the wait and finished with their
original decoders. Uncontended trials kept the 32 MiB cache. All 24 runs
matched the request, abundance digest, and FASTQ summary. Each hashed
832,753 FASTQ bytes and wrote zero decoded scratch bytes.

The six-library `micro-ci` counter gate passed with 12 decoders and matching
abundance digests. The extra pool inspection added 24 SQLite statement
starts in the paired `micro-ci` comparison. Formatting, strict workspace
Clippy, and 104 focused tests passed. The batch added 11 Rust lines.
[Paired trials and counter gate](../../bench/baselines/2026-11-25-quant-multi-slot-cache-fit.json)

### Fit the match cache when another worker holds a CPU slot

The cache planner uses live memory when the requested CPU slots are free.
It counts the other workers' claims even when they share a loaded index,
and charges that index once. The reservation still checks current capacity
before starting the worker.

The macOS ARM64 debug fixture used 12,000 pairs with a late 1,310,720-base
record. A competing process held one of two CPU slots and most of the
512 MiB pool, then took another 4 MiB for 100 ms. Each row represents three
before-and-after pairs.

| Initially available | Decoder opens per pair of FASTQs | Median wall time |
| --- | ---: | ---: |
| 148 MiB | 4 → 2 | 2.103 → 0.877 s |
| 152 MiB | 4 → 2 | 2.108 → 0.945 s |
| 156 MiB | 4 → 2 | 2.236 → 0.889 s |
| No competing claim | 2 → 2 | 0.764 → 0.763 s |

The revised contended trials used 16 MiB of the requested 32 MiB cache.
All nine returned 7,980,534 bytes during growth and kept both decoders open.
The uncontended control retained the 32 MiB cache. All 24 commands matched
the scientific request, abundance digest, and FASTQ summary. Each hashed
832,753 FASTQ bytes and wrote zero decoded scratch bytes. Formatting,
strict ingest and CLI Clippy, and 33 focused tests passed.

The `micro-ci` control compared one and four workers, with and without
preprocessing, at 384, 420 and 512 MiB. All 24 commands stayed within their
memory estimates, decoded each file once per stage, and reproduced the
request, abundance, trimmed reads and QC digests. The four-worker mapping
peaks matched at two, three and four workers across the three capacities.
At 420 MiB, the revised mapping-only cohort used both 32 MiB and 64 MiB
caches while sharing the index.
[CPU contention and cache measurements](../../bench/baselines/2026-11-26-quant-cache-under-cpu-contention.json)

### Check for competing claims before inspecting the pool

The quantification cache planner checks for competing reservation rows in
the pool catalog version query. With another row present it validates
owners and reads active limits as before. It releases the index lock
before reading the catalog and skips the optional hint while a local run
holds the resident index. Reservation admission still verifies live owners
and the complete resource request.

The six-library `micro-ci` benchmark used two CPU slots and a 512 MiB pool.
In each of three single-worker pairs, catalog statement starts fell from
1,912 to 1,894, with 25 periodic ownership queries in every run. Parallel
statement counts ranged from 1,902 to 1,991 before and 1,925 to 1,974 after.
Parallel timing was variable across the three pairs. All 12 runs passed
the counter gate and reproduced all six abundance digests.

At 148, 152 and 156 MiB initially free, all 18 contended trials kept the
16 MiB cache and opened each mate once. The six uncontended runs kept
32 MiB and also opened each mate once. All 24 trials matched their
scientific request, abundance digest, FASTQ summary and input hash volume,
with zero decoded scratch writes.

Formatting, strict workspace Clippy and all 134 focused tests passed on
macOS ARM64. The batch added 60 Rust lines.
[Pool inspection comparisons](../../bench/baselines/2026-11-25-quant-pool-snapshot.json)

### Inspect text inputs while capturing their digests

Gene-list planning counts separators while capturing the source digest.
Plain correlation annotation tables share the same shape capture as the two
metadata planners. A new plain input with a stable subsecond filesystem
observation takes one planning read where capture and inspection used to read
it separately. A matching process digest still avoids hashing during the
planning read. Coarse filesystem observations still receive an independent
digest confirmation. Native sparse edge tables still use their verified
decoder to determine decoded shape and size.

The storage test exercises cached and uncached capture against the same byte
count and SHA-256, including cancellation and a source change during inspection.
Formatting, strict workspace Clippy and all 139 focused tests passed on
macOS ARM64. The batch added 24 Rust lines.

### Choose compact preprocessing batches under sustained memory contention

Parallel preprocessing now checks live reservations before choosing the
initial batch geometry. If competing claims leave little room for a larger
record and the queued batches, the readers start with smaller batches.
The actual growth and publication paths still admit their resource requests.
The paired regression keeps the competing memory claim alive throughout the
original attempt, including its 4 MiB final R1 description.

The macOS ARM64 debug comparison used 12,000 pairs, a 320 MiB pool, and three
alternating before-and-after pairs per setting. The competing process held
everything above the stated free memory until the original engine claim ended.

| Fasterp threads | Initially free | Decoder opens | Median wall time |
| ---: | ---: | ---: | ---: |
| 2 | 125 MiB | 4 → 2 | 2.844 → 0.951 s |
| 2 | 128 MiB | 2 → 2 | 0.941 → 0.934 s |
| 4 | 130 MiB | 4 → 2 | 2.814 → 0.929 s |
| 2 | No competing claim | 2 → 2 | 0.919 → 0.925 s |
| 4 | No competing claim | 2 → 2 | 0.915 → 0.930 s |

The six revised trials that avoided replay saved 822,239 FASTQ hash bytes
each. All 30 trials matched the request and validated read summary.
Trimmed gzip and QC digests matched within each thread setting, and
decoded scratch writes stayed at zero. The two uncontended settings each
added nine SQLite statement starts. Exploratory runs at 124 MiB with two
threads and 128 MiB with four still needed the retry.

Formatting, strict workspace Clippy, and all 83 focused tests passed,
including cancellation, input integrity, and both exact scientific output
checks. The six-library `micro-ci` counter gate passed with 12 decoder opens
for quantification alone and 24 across preprocessing and quantification.
Both scenarios matched all six abundance digests and wrote zero decoded
scratch. The batch added 78 Rust lines.
[Paired trials and pipeline counters](../../bench/baselines/2026-11-25-preprocess-live-window.json)

### Choose and reserve the preprocessing batch in one transaction

The startup planner computes its candidate batch envelopes before opening
the pool transaction. Admission chooses an envelope against the live
limits and checks the matching memory, CPU, and disk request together.
If a claim has to wait, the next attempt selects from the live capacity
again. The same rule handles wide, compact, and single-batch starts.
The streaming growth and retry paths still reserve their required sizes.

Three alternating pairs per setting used 12,000 synthetic read pairs on
macOS ARM64. The pool had 320 MiB and four CPU slots. A competing process
kept its claim until preprocessing exited. The long-description fixture
placed a 4 MiB description on the final R1 record.

| Fixture | Initially free, two / four threads | SQL statements before → after |
| --- | --- | ---: |
| Long description, uncontended | 320 / 320 MiB | 347 → 338 |
| Long description, contended | 125 / 130 MiB | 379 → 367 |
| Ordinary descriptions | 86 / 91 MiB | 134 → 122 |
| Ordinary descriptions, one batch | 81 / 85 MiB | 217 → 137 |

All 48 trials opened each FASTQ once and wrote zero decoded scratch bytes.
Every comparison matched the request, batch geometry, read summary, trimmed
gzip digests, QC digest, and periodic ownership query count. Median wall
times stayed within 27 ms between builds in every setting.

Formatting, strict workspace Clippy, and all 97 focused tests passed,
including the changing-capacity fixture, exact output identity, and the
parallel preprocessing contention cases. The six-library `micro-ci`
counter gate passed. Quantification used 12 decoder opens and preprocessing
plus quantification used 24. Both scenarios reproduced all six prior
abundance digests with zero decoded scratch. The batch removed five Rust lines.
[Paired trials and pipeline counters](../../bench/baselines/2026-11-25-preprocess-atomic-admission.json)

### Size paired preprocessing for shared batch buffers

Parallel paired preprocessing now estimates the raw batch buffers and the
writer's reusable record buffers separately. Workers pass record slices
through to the writer, so their results share the batch storage. The
estimate covers buffer reallocation, record offsets and output slices,
and statistics for each queued batch. The preprocessing engine and its
scientific settings stayed the same.

Three alternating macOS ARM64 debug pairs per setting used 12,000 synthetic
read pairs and a 4 MiB description on the last R1 record. A separate process
held the rest of the 320 MiB pool from before startup until the command
exited. It kept its reservation through any retry.

| Threads | Initially free | Previous result | Revised peak claim | Revised median |
| ---: | ---: | --- | ---: | ---: |
| 2 | 124 MiB | 3 memory timeouts | 116.22 MiB | 0.919 s |
| 2 | 120 MiB | 3 memory timeouts | 116.22 MiB | 0.945 s |
| 4 | 128 MiB | 3 memory timeouts | 120.22 MiB | 0.945 s |
| 4 | 124 MiB | 3 memory timeouts | 120.22 MiB | 0.963 s |

All 12 revised contended runs opened each FASTQ once. Both uncontended
settings held steady in median wall time within 10 ms. Their peak claims
fell from 201.52 to 146.45 MiB at two threads and from 278.79 to 178.99 MiB
at four threads. Peak RSS stayed near 43 MiB. With ordinary descriptions at
91 MiB free, both builds opened each FASTQ once and the peak claim fell
from 89.10 to 86.03 MiB. Across all successful trials, matching fixtures
and thread settings reproduced the request, validated read summary, trimmed
gzip files, and QC report with zero decoded scratch writes.

Formatting, strict workspace Clippy, and all 95 focused tests passed.
Five long-read calibration cases reserved 3.09–3.41 times measured peak RSS
and opened each input once. The six-library `micro-ci` quantification gate
passed with 12 decoder opens. Preprocessing plus quantification used 24.
Both scenarios reproduced all six abundance digests with zero decoded
scratch. The batch added 12 Rust lines and tightened the existing
sustained-contention test to exercise 120 and 124 MiB.
[Paired trials and long-read calibration](../../bench/baselines/2026-11-25-preprocess-paired-memory.json)

### Share FASTQ reservation growth rules

Preprocessing and quantification share the rounding rule for growing a read
bound and the threshold for returning consumed record scratch. Each uses
its own capacity ceilings and retry path. Formatting, strict
workspace Clippy, 34 FASTQ and streaming tests, and the exact tiny-pipeline
output check passed. The Rust changes added six lines.
[Tight-pool cohort checks](WP6.md#calibrate-concurrent-ingest-under-tighter-pool-limits)

### Verify fresh shared copies at the staged and final names

The exclusive copy operation carries the staged file's authenticated
observation up to installation. It checks that observation before linking,
then checks the recorded inode and link counts at both names before
removing the staging alias. The final blob is authenticated after
staging cleanup and before the copy receipt is cleared. When recovery
finds an existing linked pair, it authenticates that pair before proceeding.

Two alternating macOS ARM64 debug pairs per case used a 9 MiB opaque
archive and synthetic paired FASTQs over loopback. Every pair matched its
request, payload digests, and run state. The shared cases verified the
independent read-only views and all committed owners.

| Fresh shared payload | SHA-256 bytes before → after | Median wall time |
| --- | ---: | ---: |
| 9 MiB archive on APFS | 66,075,323 → 56,638,139 | 876.15 → 801.52 ms |
| 9 MiB archive on journaled HFS+ | 103,845,499 → 94,406,180 | 1,635.03 → 1,603.22 ms |
| Two FASTQs on APFS | 1,888,510 → 1,621,841 | 500.89 → 482.91 ms |

Both APFS archive controls had identical SHA-256 counts across builds.
The local download hashed 9,446,557 bytes and the existing shared blob
case hashed 37,763,813 bytes. The paired reads used two decoder opens
on each build. The fresh shared archive measured about six archive
sizes of hashing on APFS and ten on HFS+.

A regression fixture changes bytes while both names exist and after
staging cleanup. Both cases refuse completion and read pins, retain the
receipt, and recover after the expected bytes are restored. Formatting,
strict workspace Clippy and 95 focused tests passed, including both
exact-output checks. The batch added 14 Rust lines.
[Copy and hash measurements](../../bench/baselines/2026-11-25-shared-copy-link-verification.json)

### Protect shared copies before linking

Shared copy installation makes the authenticated private prefix read-only
before creating the shared link. Installation checks that the prefix still
has the recorded inode, link count, and protected observation. Completion
authenticates the final blob after staging cleanup. Permission hardening
has already happened, so view replacement can reuse the qualified digest
of the final blob.

Two alternating debug pairs per case on macOS ARM64 used a 9 MiB opaque
archive and synthetic paired FASTQs over loopback. Every pair matched its
request, payload digests, run state, and completed job state. Shared cases
also verified independent read-only views and committed owners.

| Payload and store | Median SHA-256 bytes before → after | Median wall time |
| --- | ---: | ---: |
| APFS fresh shared archive | 56,638,125 → 47,200,941 | 0.815 → 0.759 s |
| APFS fresh shared FASTQs | 1,621,813 → 1,355,144 | 0.487 → 0.510 s |
| HFS+ fresh shared archive | 94,404,013 → 94,408,288 | 1.568 → 1.633 s |
| APFS project-local archive | 9,446,550 → 9,446,550 | 0.417 → 0.426 s |
| APFS existing shared archive | 37,763,757 → 37,763,757 | 0.627 → 0.653 s |

The APFS fresh cases each saved exactly one payload's worth of hashing. The
paired FASTQs still used two decoder opens. The fresh archive took about
five payload-sized hash passes on APFS and ten on journaled HFS+.

The cancellation fixture exercises both writable and protected prefixes.
Recovery refuses a same-size altered source with the protected prefix intact.
After the source is restored, recovery installs the original staging inode.
Corruption at either existing late-installation checkpoint still prevents
completion and preserves the intent. Formatting, strict workspace Clippy
and 95 focused tests passed, including both exact-output checks. The batch
added 36 Rust lines.
[Permissions and digest measurements](../../bench/baselines/2026-11-25-protected-shared-copy.json)

### Reuse a qualified digest when cloning a shared view

The APFS shared-view path uses the existing verified-clone operation when
the opened read-only blob has a matching qualified digest. The clone proof
binds the digest to the independent read-only file at its private staging
name. The existing candidate check can then use that digest and still checks
the opened file and the name. An unqualified source or an ordinary copy uses
the existing candidate checksum. Publication also checks the original
producer before replacing it, and the generation seal verifies the installed
file after the rename.

Two alternating macOS ARM64 debug pairs per case downloaded a 9 MiB opaque
archive or 3,200 synthetic read pairs over loopback. The APFS fresh and
existing shared archive cases and the paired FASTQs each saved exactly one
payload's worth of hashing. The CLI reported reflinks for those views and
copies for views built on or across HFS+.

| Project / store, payload | Median SHA-256 bytes before → after | Median wall time |
| --- | ---: | ---: |
| APFS / APFS, fresh archive | 47,200,913 → 37,763,729 | 0.7585 → 0.6880 s |
| APFS / APFS, existing archive | 37,763,729 → 28,326,545 | 0.6230 → 0.5650 s |
| APFS / APFS, fresh paired FASTQs | 1,355,088 → 1,088,419 | 0.5525 → 0.5770 s |
| HFS+ / HFS+, fresh archive | 94,403,961 → 94,408,228 | 1.5600 → 1.5750 s |
| HFS+ / APFS, fresh archive | 84,971,020 → 84,968,892 | 1.3370 → 1.3555 s |
| APFS / HFS+, fresh archive | 56,638,101 → 56,638,101 | 1.0520 → 1.0155 s |
| Project-local APFS archive | 9,446,536 → 9,446,536 | 0.4180 → 0.4285 s |

The fresh archive on APFS measured about four payload-sized hash passes.
The HFS+ paths still measured about six to ten, depending on placement.

All 28 measured commands matched their paired request digest, artifact
digests and completion states. Shared cases also verified independent
read-only inodes and the committed owner for each artifact. The paired
FASTQs still opened two decoders. A regression test rewrites the original
producer and staged candidate separately before replacement. Both changes
are refused and the blob is preserved. Formatting, strict workspace Clippy
and 95 focused tests passed, including both exact-output checks. The batch
added eight production and 21 test lines.
[Shared clone measurements](../../bench/baselines/2026-11-25-shared-view-clone-digest.json)

### Verify streamed shared copies at the installed name

An active copy compares the retained prefix against the authenticated source
stream and writes the remaining bytes through the same private descriptor.
It checks the recorded inode, link count, size, and named observation before
protecting and linking the file. The final shared blob is authenticated
after staging cleanup and before the copy intent is cleared. A protected
prefix or linked pair found during recovery is authenticated again before
installation resumes.

Two alternating debug pairs per layout on macOS ARM64 used a 9 MiB opaque
archive and 3,200 synthetic read pairs over loopback. Every fresh layout
saved about one payload pass. Both archive controls had identical hash
counts across builds.

| Project / store, payload | Median SHA-256 bytes before → after | Median wall time |
| --- | ---: | ---: |
| APFS / APFS, fresh archive | 37,763,743 → 28,326,559 | 0.6875 → 0.6415 s |
| APFS / APFS, fresh paired FASTQs | 1,088,447 → 821,778 | 0.5695 → 0.5765 s |
| HFS+ / HFS+, fresh archive | 94,408,264 → 84,968,946 | 1.6145 → 1.6370 s |
| HFS+ / APFS, fresh archive | 84,971,056 → 75,533,872 | 1.3565 → 1.2795 s |
| APFS / HFS+, fresh archive | 56,638,115 → 47,200,931 | 0.9600 → 0.8950 s |
| APFS / APFS, existing archive | 28,326,559 → 28,326,559 | 0.6015 → 0.5725 s |
| Project-local APFS archive | 9,446,543 → 9,446,543 | 0.4210 → 0.4315 s |

The fresh archive took about three payload-sized hash passes on APFS and
nine on journaled HFS+. All 28 commands matched their paired request and
payload digests and completion states. Shared cases also verified the
independent read-only files, committed owners, and absence of copy intents
after publication. Each paired FASTQ command opened two decoders.

The corruption fixture now also rewrites a chunk during the streamed
copy. All three cases refuse completion and a read pin, hold the intent
through collection, and resume after restoring the expected bytes.
Formatting, strict workspace Clippy, and all 97 focused tests passed,
including the process-kill recovery fixture and both exact-output checks.
All 11 copy tests passed again on HFS+. The batch added 30 Rust lines.
[Streamed copy measurements](../../bench/baselines/2026-11-25-streamed-shared-copy.json)

### Authenticate the sole installed blob once during recovery

When an interruption leaves a `WRITING` receipt after removal of the
temporary link, recovery checks the recorded final inode and advances
the receipt. Copy completion authenticates that same inode after staging
cleanup and before clearing the receipt. If both names remain, recovery
still authenticates the linked pair before removing the temporary name.
The regression test interrupts the copy after the unlink and changes its
bytes. Recovery refuses the changed blob, collection keeps it, and a
retry after restoring the bytes completes with the original inode.

Two alternating debug pairs on journaled HFS+ saved exactly 9 MiB of
SHA-256 input each. Median hash input fell from 90.03 to 81.03 MiB, and
median download time fell from 1.404 to 1.304 seconds. The 9 MiB archive
fixture used a future shared-blob modification time to force checksum
reads on that filesystem. APFS already reused the digest in the sole-name
case. Linked-pair controls had the same hash counts across builds. All
eight pairs matched request and payload digests, kept the original
shared inode and producer registration, committed the incoming owner,
and cleared the copy intent.

Formatting, strict workspace Clippy, and 31 focused tests passed,
including two exact scientific output checks. All 12 shared-copy tests
also passed on journaled HFS+. The batch added two production and 38
test lines.
[Shared copy recovery measurements](../../bench/baselines/2026-11-25-shared-copy-recovery.json)

### Verify staged metadata against its source checksum

The `add --metadata` command compares the staged copy with the original
checksum and size before rechecking the source. That removes the second
hash of a fresh staged file when its timestamp cannot support reuse. The
command still checks both files before registering the new copy.

Two alternating debug pairs per size and filesystem registered 2 MiB
and 8 MiB metadata files. On journaled HFS+, SHA-256 input fell from
10 to 8 MiB and from 40 to 32 MiB, respectively. APFS used 4 and 16 MiB
in both builds. All eight pairs registered independent copies with exact
bytes, matching permissions, and the same merge policy.
[Metadata registration measurements](../../bench/baselines/2026-11-25-metadata-registration-hashing.json)

### Keep a protected APFS download when its fresh shared blob is cloned

A building download with a private, read-only input and a qualified
checksum can create an independent APFS clone in the existing protected
copy prefix. The same copy intent records its inode, installation
authenticates the final blob, and recovery checks the prefix and source
normally. Publication retains the original project file when both the
download and its verified clone still have their recorded identities.
Otherwise the regular view materializer authenticates the available
bytes. The optimization applies to newly prepared blobs.

Two alternating debug pairs on macOS ARM64 saved one full payload hash
pass each for a fresh 9 MiB archive and 3,200 FASTQ read pairs. The
archive fell from 28,326,742 to 18,889,558 SHA-256 bytes and the paired
FASTQs from 821,995 to 555,326 bytes. The median archive download fell
from 0.967 to 0.813 seconds. The paired FASTQ median fell from 0.592 to
0.552 seconds with two decoder opens in both builds.

All 12 pairs matched scientific request and payload digests. The shared
cases verified independent read-only inodes, the actual view method,
committed owners, and absence of copy intents. APFS existing-blob and
project-local controls had equal hash counts. The HFS+ and mixed
layouts still used verified copies.

Strict workspace Clippy and 68 focused tests passed, including exact
scientific output checks and both process-kill copy recovery tests.
The new APFS test verifies that the original download's inode stays in
place and that changing either file separately refuses publication.
All 12 shared-copy tests also passed on journaled HFS+. The batch added
171 Rust lines, including the test changes.
[Fresh APFS shared download measurements](../../bench/baselines/2026-11-25-fresh-shared-download-reflink.json)

### Keep the original project download on filesystems that require copies

On macOS, a building download can keep its original private read-only
file as the project view when cloning is unavailable across volumes
or on HFS+. Both the local file and independent shared blob are checked
against the expected bytes before the view is registered. This removes
the copy back from the shared store and its staged-file verification.

Two alternating debug pairs per layout used a 9 MiB archive or 3,200
paired FASTQ records on macOS ARM64. Median SHA-256 input was:

| Project / store | Payload | Before | After |
|---|---|---:|---:|
| Journaled HFS+ / HFS+ | Fresh archive | 84,967,011 | 75,529,829 |
| Journaled HFS+ / HFS+ | Existing archive blob | 75,531,966 | 66,096,921 |
| APFS / journaled HFS+ | Fresh archive | 47,201,045 | 28,326,678 |
| Journaled HFS+ / APFS | Fresh archive | 75,529,811 | 66,092,627 |
| Journaled HFS+ / HFS+ | Fresh paired FASTQs | 2,753,633 | 2,498,123 |

APFS fresh shared, existing shared, and project-local controls stayed
within two SHA-256 bytes. All 16 pairs matched their request and payload
digests, completion states, and decoder counts. Shared cases checked
independent read-only inodes, the recorded view method, committed
owners, and cleared copy intents.

Formatting, strict workspace Clippy, and 59 focused tests passed,
including exact scientific output replay and process-kill recovery.
All 25 shared-view and copy tests passed on journaled HFS+, including
the fixture that keeps the original inode and rejects altered bytes
on either side. The batch added 72 Rust lines.
[Independent download copy measurements](../../bench/baselines/2026-11-25-independent-download-copies.json)

### Read the metadata needed for progress and QC reconciliation

Status, scheduler progress, and QC reconciliation use the current run
records and just the metadata field required to validate declared sample
identity. The selected-cohort query does one indexed metadata lookup per
requested run and preserves the cohort order. Status passes its initial
verified set to download reconciliation, which still checks candidates
under the run lock. Scientific snapshots continue to read full metadata.

Three alternating macOS ARM64 debug pairs per project reproduced exact
status JSON, the selected run counts, and the expected download bytes.
All nine pairs preserved the stored notes and used 57 SQLite statements
instead of 63.

| Catalog | Peak RSS before | Peak RSS after | Median wall time |
|---|---:|---:|---:|
| 32 imported runs | 31.8 MiB | 31.8 MiB | 0.033 → 0.034 s |
| 1,024 imported runs with 64 KiB notes | 111.3 MiB | 42.2 MiB | 0.303 → 0.198 s |
| 2,048 selected of 2,304 runs with 32 KiB notes | 122.2 MiB | 58.4 MiB | 0.721 → 0.601 s |

Both binaries reported the same cohort error after a declared sample
identity changed. The bounded cohort test covers that refusal and confirms
the initial progress read fits the smaller budget. Formatting, strict
workspace Clippy, and 39 focused tests passed, including exact scientific
output replay. The batch added 95 Rust lines including the regression test.
[Status progress measurements](../../bench/baselines/2026-11-25-status-progress-metadata.json)

### Reuse native export size estimates after capacity waits

Export keeps scalar projection bounds by verified SHA-256, file size, and
projection kind. After admission it authenticates the selected
generations again and computes bounds for any different input. The cache
retains no HDF5 handles, labels, or tables. Output conversion still opens
and verifies each source.

Three alternating debug pairs per APFS scenario on Apple M5 used sealed
DE and correlation results from 12 samples and 16,000 transcripts.
They reproduced all 43 output digests and dimensions, the selected
scientific requests, and the inspection and write reservations.

| Command | HDF5 metadata bytes before | After | Median wall time |
|---|---:|---:|---:|
| Export all as TSV | 44,277 | 31,672 | 0.623 → 0.626 s |
| Export normalized counts as AnnData | 7,120 | 4,920 | 0.220 → 0.227 s |
| Survey with current design | 52,293 | 39,688 | 1.060 → 1.040 s |

HDF5 hashing and SQLite statement counts matched on APFS. The HDF5
metadata counter measures parser reads separately from file hashing.

Three alternating pairs on journaled HFS+ exported a sealed 65,536 by
128 normalized matrix to AnnData. A future source modification time
kept the synthetic file outside digest-cache qualification. HDF5
hashing fell from 425,594,244 to 354,661,870 bytes, saving one full pass
over the 70,932,374-byte matrix. Median wall time fell from 13.475 to
12.612 seconds. Both output digests and reservations matched.

Formatting, strict workspace Clippy, and 91 focused tests passed.
Verification included the exact tiny-pipeline output replay and a new
test that changes a sealed matrix at the same size during a write
capacity wait. The export refused publication and released its claim.
The batch added 105 Rust lines including the counter and regression test.
[Paired export measurements](../../bench/baselines/2026-11-25-export-projection-inspection.json)

### Bound paired preprocessing writer copies

The fasterp paired merger uses one shared buffer for records up to 64 KiB.
It writes larger records directly from the input batch, preserving record
order and the four FASTQ lines. The single-end merger uses the same slices
with the standard partial-write loop. The reservation covers the shared
writer buffer and the full in-flight batch storage.

Three alternating macOS ARM64 debug pairs per setting used 12,000 FASTQ
pairs, with a 4 MiB description on the final R1 record. Every revised run
opened each FASTQ once and matched the roomy controls' request, compressed
trimmed reads and QC digest.

| Threads | Pool capacity | Previous result | Revised result |
| ---: | ---: | --- | --- |
| 2 | 110 MiB | Resource refusal | One decode per mate, 109.37 MiB peak claim |
| 2 | 116 MiB | Two decodes per mate | One decode per mate, 109.37 MiB peak claim |
| 4 | 114 MiB | Resource refusal | One decode per mate, 113.37 MiB peak claim |
| 4 | 120 MiB | Two decodes per mate | One decode per mate, 113.37 MiB peak claim |
| 2 or 4 | 135 MiB | One decode per mate | One decode per mate |

Revised peak RSS reached 46.58 MiB. At 135 MiB, the two-thread peak claim
fell from 132.40 to 120.59 MiB. The four-thread claim rose from 125.20 to
126.10 MiB under the selected batch geometry. A separate regression holds
a competing claim for the duration of trimming at 110 and 114 MiB free.
Avoiding the retry saved 868,568 FASTQ hash bytes in each of the 116 and
120 MiB trials.

Formatting, strict Clippy for the affected crates, 30 ingest unit tests and
18 CLI integration tests passed, including exact pipeline output replay.
The six-library `micro-ci` counter gate opened 12 decoders for quantification
alone and 24 across preprocessing and quantification. Both configurations
reproduced all six prior abundance digests and wrote zero temporary FASTQ
bytes.
[Paired writer measurements](../../bench/baselines/2026-11-26-preprocess-paired-writer-memory.json)

### Stream long FASTQ descriptions during unstranded quantification

The sequence-only mapper can skip descriptions and separator text. RNAA
validates their full UTF-8 and line limits in the input buffer, keeping
paired read identifiers for lane verification. Decoded byte counts, record
sizes, and the normalized size of the original stream still reflect all
input bytes. Admission sizes the retained record scratch. Preprocessing,
strand inference, and full-record paired tracing retain their original
record representation.

Three paired macOS ARM64 debug trials per setting used 12,000 gzip read
pairs, with an 8 MiB description on the last R1 header and 4 MiB of text
on the last R2 separator. The previous build refused at 128 MiB with one
thread, 160 MiB with two, and 192 MiB with four. The revised build decoded
each mate once and published at all three settings. All successful runs
on that input reproduced the same scientific request, abundance digest
and FASTQ summary.

At two threads and 192 MiB, median peak RSS fell from 105.9 to 78.1 MiB.
At 384 MiB it fell from 137.4 to 110.0 MiB. The ordinary-read control
remained at 110.1 MiB and matched its request, abundance, decoder counts
and bytes hashed. Every successful trial wrote zero temporary FASTQ bytes.
[Paired quantification measurements](../../bench/baselines/2026-11-26-quant-streamed-fastq-descriptions.json)

Formatting, strict Clippy, and 97 focused tests passed, including exact
pipeline replay and the public yeast fixture. Regression cases exercise
UTF-8 split at a buffer boundary, preservation of paired identifiers and
original summary sizes, and a genuinely oversized sequence that still
refuses without reopening its input. The six-library `micro-ci` scenarios
kept their 12 and 24 decoder opens and matched all prior abundance digests,
FASTQ hash counts, and zero temporary FASTQ bytes. The batch added 224
Rust lines including the regression coverage.

### Compact FASTQ descriptions during strand inference

Automatic, forward, and reverse quantification can stream long descriptions
and separator text through validation. Replay samples only complete records
within the original normalized 1 MiB window per mate. The first record that
crosses that boundary stays buffered for the mapper. The cap on sampled
fragments and the full-record representation used in paired tracing still
apply.

Thirty-six paired debug trials used 12,000 gzip read pairs. An 8 MiB R1
description and a 4 MiB R2 separator were placed either inside the sample
window or near the end of the library. The early case sampled 170 fragments,
and the late and ordinary cases sampled 2,000. All 18 previously refused
trials completed with one decoder per mate and zero temporary FASTQ bytes.

| Strand and input | Pool | Threads |
| --- | ---: | ---: |
| Automatic, early metadata | 144 MiB | 1 |
| Automatic, early metadata | 176 MiB | 2 |
| Automatic, early metadata | 208 MiB | 4 |
| Forward or reverse, early metadata | 176 MiB | 2 |
| Automatic, late metadata | 176 MiB | 2 |

All mutually successful pairs matched the scientific request, abundance,
orientation evidence, read summary, and FASTQ hash volume. The full-record
trace control matched byte for byte. In the 512 MiB automatic early case
with one thread, median peak RSS fell from 131.9 to 107.1 MiB. The late
two-thread case fell from 148.9 to 121.3 MiB. The ordinary control was
steady at 79.9 MiB.

Formatting, strict Clippy, and 67 focused tests passed, including the exact
pipeline and public yeast checks. The replay regression covers a large
CRLF record on either side of the original normalized sampling limit.
The six-library `micro-ci` quantification scenario passed its configured
counter limits. With preprocessing enabled, the six abundance digests,
24 decoder opens, FASTQ hash counts, and zero temporary writes matched
the recorded baseline.
This batch added 70 Rust lines, including the regression coverage.
[Paired strand and replay measurements](../../bench/baselines/2026-11-26-quant-compact-strand-prefix.json)

### Stream long mate identifiers through the pairing check

Quantification hashes a refill-spanning identifier as it reads the header.
Keeping its final two bytes is enough to recognize the optional mate suffix.
Each normalized identifier ends with a newline in the digest, and an extra
newline marks a lane boundary. The complete header still passes UTF-8 and
line-length checks. Quantification preserves the original byte and sequence
totals, including the strand-inference sample boundary. Full-record tracing
receives the original headers.

A 12,000-pair gzip fixture used matching 8 MiB identifiers in both mates
at record 171. Six trials that previously refused completed with one decode
per mate and zero decoded scratch writes. The unstranded case used 128 MiB
and one mapper thread. The automatic strand case used 176 MiB and two
threads. Both reproduced their 512 MiB controls' abundance, requests, and
FASTQ summaries. Automatic inference still sampled 170 fragments.

At 512 MiB, all six paired long-identifier abundance files matched byte for byte.
Median peak RSS fell from 132.7 to 106.7 MiB for unstranded quantification
and from 136.4 to 118.5 MiB for automatic inference. The ordinary-pair
control stayed near 59 MiB. Both builds rejected a same-length identifier
mismatch without publishing counts.

Formatting, strict Clippy, and 68 focused tests passed, including exact
pipeline replay and the public yeast fixture. The six-library `micro-ci`
controls matched all abundance digests, FASTQ hash counts, and the
expected 12 and 24 decoder opens. This batch added 92 Rust lines including
regression coverage.
[Paired identifier and counter measurements](../../bench/baselines/2026-11-26-quant-streamed-mate-identifiers.json)

### Hand off memory growth between live readers

A live reader that has returned spare scratch can wait up to two 50 ms
polling intervals for another reader to finish resizing. Both readers can
lend idle CPU slots before the handoff. The wait counts against the
existing growth deadline, and sustained contention still follows the
bounded retry path.

The resource-pool regression starts two readers with claims of 40 in a
pool of 100. Both need to grow to 70. The second returns 15 so the first
can grow and finish. The second then grows to 70 with the same reservation
ID. A separate ingest test checks that a decoder survives a live memory
wait followed by a CPU wait and still emits the complete FASTQ.

Formatting, strict Clippy for the affected crates, and 66 focused tests
passed. The exact tiny pipeline reproduced its scientific outputs. The
six-library `micro-ci` controls matched every abundance digest, FASTQ
hash count, and the expected 12 and 24 decoder opens, with no decoded
scratch writes. This batch added 71 Rust lines including the regression.

The 320 MiB concurrency probe passed all four one- and four-worker
cases. With four workers, quantification reached three simultaneous
mappers. Preprocessing reached three simultaneous trimmers and overlapped
with quantification. The largest reservation was 315.8 MiB, and all
four reservations covered 1.51–2.30 times measured peak RSS. The worker
counts produced identical requests, abundance files, trimmed reads, and
QC reports. Both modes still opened each mate once per stage.

### Return unused input volume during preprocessing growth

While a refill waits for memory, the preprocessing claim caps input bytes,
per-mate bytes, and fragments at the observed prefix or the existing
allowance, whichever is smaller. The reservation still covers the
admitted record sizes and current decoder buffers. The reader reacquires
the pending record's full estimate before it resumes.

The macOS ARM64 debug fixture put a 4 MiB description on the fourth R1
record of a 12,000-pair library. Two preprocessing threads started with
96 MiB free in a 320 MiB pool. The competing process needed another
8,960,000 bytes. Returning an additional 358 KB let it finish while
both decoders stayed open. Each of three paired trials went from four
preprocessing decoder opens to two. Median pipeline wall time fell from
2.900 to 1.821 seconds. Three paired runs without the competing claim
used two preprocessing decoder opens in both builds.

All 12 runs matched their scientific request, FASTQ summary, compressed
trimmed mates, QC report, and abundance digest. FASTQ hash counts matched
and decoded scratch writes were zero. Formatting, strict Clippy on the
affected crates, 22 preprocessing tests and two exact output tests passed.
The six-library `micro-ci` controls matched all six abundance digests and
the expected 12 and 24 decoder opens, with zero decoded scratch writes.
[Paired trials and pipeline counters](../../bench/baselines/2026-11-26-preprocess-prefix-wait.json)

### Keep preprocessing open while the writer waits for disk

When a compressed write cannot reserve even its exact byte count and another
claim is live, the sink keeps its file and waits within the configured pool
deadline. It checks cancellation between attempts and writes only after the
pool admits the metadata and pending output bytes. Native fasterp's scoped
writers borrow the same cancellation check as their readers.

The paired-gzip regression uses a competing reservation with a higher disk
headroom. Holding the claim through the deadline verifies a typed resource
refusal and two empty outputs. A flush retry shares the original deadline.
When the claim releases during the wait, the same invocation consumes both
input readers and produces two gzip files byte for byte equal to the
unrestricted control.

All 37 focused Rust tests passed, including exact pipeline replay. The
fasterp native suite passed 212 tests, and the final split-writer binding
passed the 35 compatibility tests and the WebAssembly build. The six-library
`micro-ci` controls matched all abundance digests and FASTQ hash counts,
with 12 decoder opens for quantification alone and 24 with preprocessing.
Both wrote zero decoded scratch bytes.
[Regression and counter evidence](../../bench/baselines/2026-11-26-preprocess-output-disk-wait.json)

### Keep reserved disk capacity when FASTQ buffers grow

A preprocessing reader that resizes its memory reservation carries forward
the unused output and metadata bytes on the same disk path. It deducts bytes
already written from the reservation. Gzip writes that need fresh capacity
still acquire it before writing. The same storage operation lets a live
memory waiter lend its idle CPU slots while keeping the disk it already holds.

An eight-pair gzip fixture puts a 2 MiB description in its first R1 record.
A competing reservation raises the pool's disk headroom after the initial
preprocessing admission. The reader grows its memory before that peer releases
capacity and keeps the same disk reservation throughout the growth. The first
attempt completes, and both trimmed FASTQs, the QC report and the validated
read summary match the unrestricted run. A separate check confirms the disk
pool still refuses an increase in pending metadata during the shortage.

The macOS ARM64 `micro-ci` calibration passed all four one- and four-worker
cases in a 320 MiB pool. Reservations covered 1.40–1.58× peak RSS. Both
worker counts opened each mate once per stage, wrote zero decoded scratch
bytes, and matched their scientific requests, abundance digests, and
preprocessing outputs. The abundance digests also matched the prior control.
Formatting, strict Clippy, and 79 focused tests passed, including the exact
pipeline replay.
[Disk-growth regression and calibration](../../bench/baselines/2026-11-26-preprocess-held-disk-credit.json)

### Use the held output reservation during quantification growth

Quantification reserves its output before starting the mapper. The regular
FASTQ resize now uses that reservation's disk path and keeps its unspent
bytes, just like the blocking memory-growth path. The resize can proceed
while both mates are active. New disk bytes still go through normal admission.

The paired regression models a 2 MiB R1 description while its mate is
active. A competing claim raises disk headroom after mapping admission.
The nonblocking grow admits the record without enabling replay, and the
existing reservation keeps the same CPU and disk allowances.

All four 320 MiB cohort cases matched the previous scientific requests,
abundance files, trimmed reads and QC reports. Each opened its FASTQ
decoders once per mate per stage. The one- and eight-thread automatic
strand cases passed all ten phase and two process checks and matched their
previous requests, orientations and abundance digests. Formatting, strict
Clippy, and 15 focused tests passed, including exact pipeline replay.
[Quantification regression and calibration](../../bench/baselines/2026-11-26-quant-held-disk-credit.json)

## Check source and preprocessing size policy from one configuration read

Preprocessing checks the size cap alongside source selection, layout, and
QC policy before execution and publication. The final catalog transaction
and historical reattachment use the same policy. Disk validation compares
against the pre-override settings when a command supplies a size cap.
Current count inspection keeps its recorded sampling policy.

On macOS ARM64, two fresh projects used the same deterministic paired
fixture with two samples, 100 genes, 2,000 fragments per sample, one worker,
and one thread in each stage. The preprocessing and quantification command
started 1,257 SQLite statements, down from 1,267. The eight decoder opens
and 537,540 FASTQ digest bytes matched. Both runs recorded zero index digest
bytes and zero private copies. All four trimmed FASTQs and both abundance
HDF5 files matched byte for byte.

The 27 ingest unit tests and 61 CLI integration tests passed. They cover
policy changes on disk and in the catalog, one-command overrides, historical
preprocessing reattachment, and the exact 45-table scientific replay.

## Check only the queued run before a download claim

Download scheduling still validates the cohort when it builds the queue.
Before claiming a run, a worker checks the current selectors, membership,
and that run's biological identity. The membership check no longer loads
the run records or source lists for its peers. The queue, lease, and
reconciliation share the same ready states. Selector and cohort lookups
reuse prepared statements and decode JSON directly from the catalog rows.

A macOS ARM64 debug microbenchmark used a 512-run synthetic catalog with
eight source records per run. Across 21 interleaved observations per path,
the median membership check fell from 13.04 ms with the full cohort load
to 2.62 ms with the targeted read. The ranges were 12.90–13.24 ms and
2.51–2.78 ms respectively. Both paths ran against the same catalog and
build. These timings cover membership validation before the claim.

The batch added 35 production lines and 29 regression test lines. The
cached test build took 24.92 seconds. All 59 focused tests passed, including
the bounded cohort check, worker cancellation, historical download reuse,
and exact replay of 45 scientific tables.

## Reuse FASTQ extraction buffers and selected input seals

The xsra stream decoder reuses four line buffers and a header buffer across
records. Archive extraction and the FASTQ reader share sequence and Phred+33
validation. Extraction, direct-read selection, and recovery use the seal
they already read to verify the payload and resolve its registered outputs
under a generation pin. This removes an independent catalog inventory
lookup from each of those paths.

The Apple M5 debug probe ran `rnaa-bench archive extract` on fresh projects
with a synthetic xsra stream of 100,000 paired spots and 56,444,670 input
bytes. After one warm-up per build, four interleaved trials per build had
median command times of 4.689 seconds before and 4.651 seconds after. The
ranges were 4.669–4.789 and 4.629–4.669 seconds respectively. All ten runs
matched the extraction request digest and both FASTQ SHA-256 digests. The
timings cover file I/O, hashing, mock xsra streaming, and publication.

Formatting and 108 focused tests passed. They cover FASTQ parsing, sealed
generation inspection, archive extraction, dependency recovery, and exact
replay of all 45 scientific tables. The batch added 15 Rust lines.

## Carry local reference digests into planning

Local FASTA and GTF resolution retains the witnessed size with the SHA-256.
Planning checks those witnesses while decoding and copying. A failed parser
rechecks the source before returning the parsing diagnostic, so malformed
same-size rewrites still report an input change. Fresh builds check original
sources during publication admission after any resource wait. Reuse checks
the original sources against the digest from resolution.

Four interleaved debug pairs per filesystem used the 221,317 encoded FASTA
and GTF bytes from `micro-ci` on Apple M5. Each prepared a fresh project on
APFS with two CPUs and 3 GiB, then ran preparation again to reuse the same
generation. Both source files were touched immediately before each command.
All 32 commands matched their scientific request and all five independently
hashed output digests. Every seal retained both original source paths.

| Sources and operation | Whole-file digests before → after | SHA-256 bytes before → after | Median wall time before → after |
| --- | ---: | ---: | ---: |
| HFS+ fresh build | 27 → 19 | 2,922,999 → 2,037,718 | 1,454.0 → 1,435.1 ms |
| HFS+ reuse | 8 → 6 | 885,268 → 663,951 | 24.7 → 25.9 ms |
| APFS fresh build | 9 → 9 | 931,149 → 931,138 | 1,420.0 → 1,402.5 ms |
| APFS reuse | 2 → 2 | 221,317 → 221,317 | 9.9 → 9.8 ms |

Fresh preparation started 16 fewer SQLite statements on either filesystem
after removing the separate local-source verification reservations. APFS
already reused the original digests within fresh builds. Its small byte
difference is from the changed telemetry in the manifest.

Formatting and 30 focused tests passed, including same-size source
replacement, shared reference views, cancellation, and exact replay of all
45 scientific tables. The batch added three Rust lines overall.

## Verify reference annotation tables using their writer digests

The two annotation writers report the SHA-256 and byte count of the TSV
bytes they emit. Index validation checks the mapping table as it consumes
it, reusing one CSV record buffer. The original FASTA and GTF copy digests
and both table digests go directly into the publication manifest. The
generation seal still checks all payload bytes against the expected digests.

Four interleaved Apple M5 debug pairs per filesystem used fresh `micro-ci`
projects with two CPUs and 3 GiB. The sources were on APFS. The HFS+ projects
used a 512 MiB test image and zero disk headroom so the build allowance fit.
All 16 trials matched the request, all five independently hashed outputs,
the mapping summary for 528 transcripts, and both original seal inputs.

HFS+ whole-file digest counts fell from 23–25 to 19. SHA-256 bytes fell
from 2,815,064–3,032,542 to 2,794,685, including hashing during table writes.
APFS recorded nine whole-file digests in each build and 27,114 more SHA-256
bytes in the new build. APFS wall time medians were 1,423.7 and 1,420.1 ms.
The HFS+ timings overlapped integration checks and varied across trials.

All 30 focused tests passed, including shared reference views, source-change
rejection, and exact replay of the 45 scientific tables. The batch added
one Rust line overall.

## Qualify direct single-CPU concatenated gzip indexing

[Kallistors 0.6.2](https://github.com/deminden/kallistors/releases/tag/v0.6.2)
uses the single-member `flate2::read::GzDecoder` in its index builder. An
isolated copy replaced it with `MultiGzDecoder`. From a 256-transcript
fixture with member boundaries inside FASTA lines, the released builder
read five transcripts. The patched builder indexed all 256 and produced
the same 68,981-byte index as the released builder on plain FASTA. The
patched plain, single-member, and multi-member inputs matched at one and
two threads. A corrupt CRC in the last member was rejected.

An isolated RNAA build used that dependency and passed the verified gzip
copy directly to the native builder. It removed 163 lines from three
production files by eliminating member classification, pipe handling,
and decoded staging. The 528-transcript `micro-ci` FASTA was split at
16,381-byte intervals before compression. Three interleaved debug pairs
per CPU budget ran in fresh APFS projects on Apple M5 with 3 GiB. All 12
trials matched the mapping summary, the two original seal inputs, and all
five independently hashed payloads. The dependency lock was the sole
request-field difference between builds.

| Reserved CPUs | Temporary bytes before → direct | SHA-256 bytes before → direct | Median wall time before → direct |
| ---: | ---: | ---: | ---: |
| 1 | 900,236 → 0 | 1,909,020 → 1,008,415 | 1,446.2 → 1,433.4 ms |
| 2 | 0 → 0 | 1,908,732 → 1,008,415 | 1,442.3 → 1,428.6 ms |

This proof used the 0.6.2 lockfile with an isolated patch. Its temporary
build and projects were removed.

## Use the released single-CPU gzip index builder

The published Kallistors 0.6.3 release reads concatenated gzip directly.
RNAA removed the decoded temporary file, descriptor pipe, and gzip member
classification. Reference planning still authenticates the encoded copy
and checks decoded limits and graph shape. The native builder reads the
protected copy after RNAA checks its witness.

A debug comparison on macOS ARM64 used 256 synthetic transcripts and a
single admitted CPU. The FASTA was split every 16,381 bytes before gzip
compression so members crossed FASTA lines. One 0.6.2 build and three
0.6.3 builds matched all five independently hashed reference payloads.
Decoded temporary bytes fell from 232,340 to zero. SHA-256 volume fell
from 551,203 to 318,546–318,547 bytes. Each 0.6.3 trial mapped all 256
transcripts.

The dependency update removed the hdf5-pure 0.47 lock entry. The 124
focused formats, ingest, and CLI tests passed, including HDF5 abundance
and exact replay of all 45 scientific tables. Strict Clippy and formatting
passed. The opt-in source calibration was skipped. Wall time and peak RSS
were unmeasured.

## Verify the preprocessing source once before execution

The preprocessing worker passes its authenticated source to historical
reuse and fresh execution. Source capture checks the current selected
download or extraction. Publication verifies the current source again
after resource admission. The worker records a preprocessing failure when
registered originals exist and their source is unavailable or unverified.

Two interleaved debug pairs on Apple M5 used a single loopback-downloaded
paired run from `micro-ci`, one CPU, and a journaled HFS+ project. The
downloaded files were touched just before quantification. FASTQ hashing
fell from 25,372,532 to 23,953,973 bytes in both pairs, saving exactly one
pass over the 1,418,559-byte download. Each command opened four FASTQ
decoders. SQL statement starts fell from 734–736 to 729. Median command
time was 2,553.0 ms before and 2,548.7 ms after.

Three APFS pairs used two loopback-downloaded runs. Both builds hashed
2,806,070 FASTQ bytes and opened eight FASTQ decoders. Median wall times
were 4,461.1 ms and 4,470.4 ms. All trials matched their scientific
requests, trimmed FASTQs, QC reports, and abundance files. The batch added
two Rust lines. The focused CLI test build took 2.82 seconds.

Formatting and all 10 focused CLI tests passed. They covered source
reselection, retained preprocessing reuse, resource admission, SRA input,
and exact replay of all 45 scientific tables.

## Authenticate quantification outputs once before shared publication

Quantification compares the expected file paths, sizes and publication
allowances after waiting for resources. It authenticates the producer
witnesses once before preparing shared views. The generation seal and
catalog commit still verify the outputs. A same-size replacement is
refused at the content check before a shared blob can be prepared.

One debug before-and-after pair per filesystem on Apple M5 used the six
paired libraries in `micro-ci`, one CPU and no preprocessing. The six
abundance files totaled 164,712 bytes.

| Project filesystem | HDF5 digest bytes before → after | Full file digests before → after | Wall time before → after |
| --- | ---: | ---: | ---: |
| Journaled HFS+ | 988,272 → 823,560 | 116 → 99 | 3,328.4 → 3,333.5 ms |
| APFS | 164,712 → 164,712 | 39 → 39 | 2,456.1 → 2,473.9 ms |

Both pairs matched all six requests, abundance SHA-256 digests, and run
statistics after excluding the invocation and start timestamp. Each run
opened 12 FASTQ decoders and hashed 8,479,566 FASTQ bytes. The HFS+ run
saved one full hash pass over the abundance outputs. Cache reuse already
covered that pass on APFS. The wall times are individual observations.

Formatting, four publication unit tests, and nine CLI tests passed,
including shared-result races, resource admission, and exact replay of
all 45 scientific tables. The batch removed 15 Rust lines. The temporary
benchmark projects, disk image, and baseline executable were removed.

## Capture native count digests during writes on HFS+

The native count writers compute SHA-256 during output encoding on HFS+.
The generation still protects the finished files and verifies their
bytes before shared publication and during sealing and commit. Other
filesystems use the existing digest-cache path. The run statistics are
written directly as bounded JSON, with the engine's one-decimal percentages
and the existing field names.

Three debug HFS+ pairs and one APFS pair on Apple M5 used six paired
`micro-ci` libraries, one CPU and no preprocessing. The outputs were
164,712 bytes of abundance HDF5 and 58,331 bytes of run statistics.

| Project filesystem | Full file digests before → after | HDF5 digest bytes before → after | Wall time before → after |
| --- | ---: | ---: | ---: |
| Journaled HFS+ | 99 → 75 | 823,560 → 658,848 | 3,282.2 → 3,284.5 ms (median) |
| APFS | 39 → 39 | 164,712 → 164,712 | 2,573.2 → 2,452.3 ms (one pair) |

On HFS+, the writers avoided two initial digest reads per output file and
processed 223,361 fewer SHA-256 bytes overall. The protection checks used
six additional SQL statements per command. One changed HFS+ trial took
5,194.0 ms. The other two changed trials took 3,284.5 and 3,250.6 ms. All
pairs matched every request, abundance digest, and run statistic except
the invocation and start time. The benchmark independently hashed every
abundance and statistics file and matched its seal. All commands opened
12 FASTQ decoders and hashed 8,479,566 FASTQ bytes.

Formatting, four publication unit tests and ten focused CLI tests passed,
including shared results, SRA input and exact replay of all 45 scientific
tables. The batch added 31 Rust lines. The temporary benchmark projects,
disk image and baseline executable were removed.

## Verify analysis views against prepared output records

Shared DE and correlation publication verify each file against its
prepared output record before acquiring any blob owner. The ordered
records must produce the admitted view fingerprint. This avoids a
confirmation read for recently written files and reuses the admitted
resource estimate. Later sealing and commit checks remain in use.

One debug pair per filesystem on Apple M5 ran DE followed by top-20
Pearson correlation on `matrix-ci` with two CPUs and separate shared stores.

| Project filesystem and stage | SHA-256 bytes before → after | Full file digests before → after | Wall time before → after |
| --- | ---: | ---: | ---: |
| HFS+ DE | 22,829,155 → 21,771,350 | 154 → 149 | 2,365.3 → 2,395.6 ms |
| HFS+ correlation | 70,074,381 → 66,747,818 | 142 → 140 | 4,662.1 → 4,664.9 ms |
| APFS DE | 9,093,910 → 9,093,680 | 56 → 56 | 1,215.5 → 1,197.7 ms |
| APFS correlation | 17,564,166 → 17,564,080 | 47 → 47 | 3,417.0 → 3,410.3 ms |

Both requests and all 13 numerical and sample payloads matched within
each pair. The comparison used basenames because the projects had
independent generation and project IDs. Each DE command published five
shared views and each correlation command three. The observed APFS
HDF5 digest volume was the same for both builds.

Formatting, seven publication unit tests and 14 focused CLI tests passed.
The updated unit case rejected a same-size change after preparing a record
and before installing any shared blob. The CLI tests reproduced the 45
scientific tables exactly. The batch added seven test lines. The temporary
projects, disk image and baseline executable were removed.

## Capture filtered sample-sheet bounds while writing

The atomic filtered-sheet writer computes the SHA-256 digest and the decoded
TSV bounds from the bytes it writes. DE, correlation and strict export use
that plan when reading the filtered sheet. DE skips the separate
`request-inspect` reservation. Shared DE reuses the admitted bounds for the
verified copy, and stage design inspection uses the frozen digest. The
bounded readers still validate consumed bytes and the original sheet is still
checked before publishing the filtered copy.

Debug before-and-after pairs on Apple M5 used `matrix-ci`, two CPUs and
4 GiB. The HFS+ control added a 32 KiB unused metadata field for each of 12
samples. It let existing files settle across two timestamp ticks before each
command, so both builds read the same index and HDF5 digest bytes. The APFS
pair used the original fixture.

| Project filesystem and stage | SHA-256 read bytes before → after | Full file digests before → after | Wall time before → after |
| --- | ---: | ---: | ---: |
| HFS+ DE | 33,517,665 → 32,336,035 | 121 → 118 | 1,366.2 → 1,350.1 ms |
| HFS+ correlation | 49,515,172 → 48,727,539 | 92 → 90 | 3,983.6 → 3,975.5 ms |
| APFS DE | 6,977,817 → 6,977,588 | 46 → 46 | 782.1 → 781.4 ms |
| APFS correlation | 10,436,589 → 10,436,504 | 41 → 41 | 3,124.2 → 3,175.7 ms |

Each pair matched both requests and all nine independently hashed TSV and
HDF5 outputs. DE used eight fewer SQLite statements in both controls.
Unsettled HFS+ inputs produced variable index and HDF5 reads. These pairs
measure the digest savings, with too few trials to estimate wall-time gains.

Formatting and 55 focused tests passed, including 23 independent scientific
reference tests and exact replay of all 45 pipeline tables. The writer
regression reproduces the read-based shape plan and rejects a same-size edit.
The 256-sample normalization calibration covered both request phases.
Planning peaked at 45,367,296 of 95,794,084 admitted bytes. Preparation
peaked at 48,578,560 of 101,731,236 admitted bytes. The batch added 23
production and 27 test Rust lines.

## Carry the sample-sheet plan into DE fitting and reuse

Fresh DE fitting and shared-result admission use the plan built during
request preparation. The fitting and reuse readers apply those bounds to
the generation's copied sheet once its witness matches the admitted bytes.
A same-size change to that copy still fails during parsing. The shared-copy
reservation no longer carries a second copy of the plan.

One debug HFS+ pair per path used `matrix-ci` on Apple M5 with two CPUs,
4 GiB and a 32 KiB unused metadata field per sample. Each build published
fresh DE in one project and reused it from an independent project. Files
settled across two timestamp ticks before each command. Both paths matched
the request and all six independently checked TSV and HDF5 payloads. Index
and HDF5 digest bytes were identical in each pair.

| DE path | SHA-256 read bytes before → after | Full file digests before → after | Wall time before → after |
| --- | ---: | ---: | ---: |
| Fresh | 37,891,411 → 37,497,293 | 146 → 145 | 2,527.2 → 2,555.6 ms |
| Shared result | 40,419,523 → 40,025,082 | 147 → 146 | 1,542.1 → 1,591.2 ms |

Fresh and shared DE saved 394,118 and 394,441 read bytes respectively.
Fresh SQLite statements stayed at 1,073 and shared statements rose from
1,124 to 1,126. The two pairs establish the read reduction. Wall time was
higher in the changed trials and has only one sample per build and path.

Formatting and 40 focused tests passed, including all 23 independent
scientific reference tests and exact replay of all 45 pipeline tables.
The batch removed 13 production Rust lines and added four test lines.

## Reuse the authenticated sample-sheet plan in strict export

The design-only check rebuilds the DE model from the verified, bounded TSV
reader. Correlation metadata uses the same reader. Full request validation
rebuilds the DE model as part of its request digest comparison, so it skips
the separate DE design fit. The export still checks the editable sample
sheet and any external matrix before validation and again after all request
checks. The private filtered sheet is authenticated when it is consumed.

Three interleaved debug pairs per mode on Apple M5 used one settled HFS+
`matrix-ci` project with two CPUs, 4 GiB and a 32 KiB unused note per
sample. The two exported DE tables and every validation record matched
across all trials of each mode. HDF5 digest bytes were identical.

| Export mode | SHA-256 read bytes before → after | Full file digests before → after | Median wall time before → after |
| --- | ---: | ---: | ---: |
| Current design | 11,498,753 → 10,711,239 | 31 → 29 | 281.0 → 279.6 ms |
| Current request | 13,111,971 → 11,536,943 | 47 → 43 | 328.5 → 312.4 ms |

The digest and SQL counters were stable within each build and mode. The
first changed design-only run took 2,035.5 ms. The other two took 279.6
and 278.8 ms. The small trial count limits the timing comparison.

Formatting and 45 focused tests passed, including all 23 independent
scientific-reference tests and exact replay of all 45 pipeline tables.
The design check rejects a same-size mutation to an unused metadata field
after planning. A fresh plan accepts the changed field with the same model.
The batch removed 11 production Rust lines and added 18 test lines.

## Verify adjusted matrix sample order during current-request export

Full current-request export rebuilds the correlation model from the original
matrix and verifies the adjusted matrix's exact sample order against the
recorded model using its registered digest. The request comparison checks
the new model against that same record. Design-only export still rebuilds
the model from the adjusted matrix and compares the captured digest with
the registered digest. Current export and shared analysis use the same
native column comparison, which checks the count and label-byte bound
before loading the labels.

Three interleaved debug pairs per mode on Apple M5 used one settled HFS+
`matrix-ci` project with two CPUs, 4 GiB, top-20 Pearson edges, and a 32 KiB
unused note per sample. All three TSV payloads and every validation record
matched across all trials of each mode.

| Export mode | Median SHA-256 read bytes before → after | Full file digests before → after | Median wall time before → after |
| --- | ---: | ---: | ---: |
| Current design | 23,600,834 → 23,600,834 | 34 → 34 | 670.8 → 671.0 ms |
| Current request | 31,841,247 → 28,689,567 | 71 → 63 | 781.8 → 743.0 ms |

Full request validation saved 3,151,680 SHA-256 read bytes in every pair.
Its changed trials took 765.9, 743.0, and 739.9 ms. The first changed
design-only run took 2,527.3 ms, followed by 671.0 and 658.2 ms. Timing
comparisons describe these trials only.

Formatting and 51 focused tests passed, including the native sample-order
check, strict export, shared reuse, all 23 scientific-reference tests, and
exact replay of all 45 pipeline tables. The batch added eight production
and 14 inline test Rust lines.

## Carry the authenticated matrix into correlation request preparation

Correlation preparation and strict export pass the matrix's existing
digest to model input inspection. Native inspection authenticates the
opened descriptor. Text inspection scans the header and verifies the
consumed stream using the same fixed-buffer reader as table inspection.
Correlation requests carry one matrix input through later checks.

Debug pairs on Apple M5 used `matrix-ci`, two CPUs, 4 GiB, and HFS+.
The settled DE-producer pair used 2,000 genes. The external-matrix pair
used 1,000 genes and touched the unchanged source immediately before each
command. Requests and all three producer-matrix payloads or four external
payloads matched within each pair. Each repeat retained its generation.

| Correlation path | SHA-256 read bytes before → after | Full file digests before → after | Wall time before → after |
| --- | ---: | ---: | ---: |
| Settled producer, fresh | 36,406,714 → 36,405,151 | 92 → 92 | 3,764.0 → 3,811.4 ms |
| Settled producer, reuse | 10,431,892 → 10,431,815 | 46 → 46 | 220.9 → 216.2 ms |
| Recently touched external matrix, fresh | 37,422,808 → 35,217,505 | 158 → 151 | 1,869.5 → 1,841.6 ms |
| Recently touched external matrix, reuse | 14,229,725 → 12,970,969 | 58 → 54 | 205.4 → 198.5 ms |

Each row is one pair. The settled comparisons reuse existing digest cache
entries. The external pair measured a larger change in read volume, with
too few wall-time samples for a general timing claim. A trial that touched
the older DE producer was refused because the fixture's count declarations
were stale. The external comparison used fresh projects.

Formatting and 94 focused tests passed, including same-size mutation
rejection in adjusted and unadjusted capture, strict export, historical
reuse, 23 scientific-reference tests and exact replay of all 45 pipeline
tables. The batch removed five production lines and added 80 test lines.

## Stop reading after the authenticated header

Correlation header inspection stops parsing after the first TSV record. The
artifact reader verifies the open file and its pathname at completion. When
the opened file has a reusable digest, it skips the remaining bytes. On a
cache miss it reads and hashes the rest in 64 KiB chunks. Reference-file
prefixes use the same operation. Gene-list inspection uses the shared parsed
capture and still counts every newline.

The reader regression authenticated a one-byte prefix of a cached 512 KiB
file without reading its remaining 524,287 bytes. With the cache bypassed,
it rejected a same-length edit to the last byte after reading the prefix.
No command wall-time comparison was performed for this change.

The batch removed 92 Rust lines. Formatting and 133 focused tests passed on
macOS ARM64. These included all 23 scientific-reference tests, the custom
reference and export paths, and exact reproduction of all 45 pipeline tables.

## Verify the generation under the export write reservation

Initial export sizing reads registered output evidence and authenticates
any files opened for projection estimates. The admitted plan verifies the
complete generation before staging outputs. The pre-publication check
verifies the selected heads again. A capacity-wait regression rejected a
same-length edit to the VST while exporting only counts.

Three interleaved pairs on Apple M5 used one journaled HFS+ project,
`matrix-ci`, two CPUs and 4 GiB. The trials updated the payload timestamps
before each invocation. The file digests, generation records and validation
proofs matched across all trials of each mode.

| Mode | SHA-256 bytes before → after, median | Full digests before → after, median | SQL statements before → after | Wall time before → after, median |
| --- | ---: | ---: | ---: | ---: |
| Counts | 4,202,017 → 3,087,609 | 38 → 27 | 96 → 92 | 158.2 → 149.2 ms |
| Strict correlation | 77,357,113 → 67,971,305 | 126 → 107 | 759 → 749 | 1,341.6 → 1,278.0 ms |

The timestamp boundary produced two digest totals for strict correlation.
All three pairs used fewer SHA-256 bytes. The batch added 16 Rust lines.
Formatting and 41 focused tests passed, including 23 scientific references
and exact replay of all 45 pipeline tables.
[Raw paired measurements](../../bench/baselines/2026-11-27-export-admission.json)

## Recheck fresh archive hashing on coarse timestamps

Three interleaved pairs on macOS ARM64 downloaded the same 9 MiB opaque
archive fixture from loopback. Each invocation used a fresh project,
local transfer cache, one CPU, and 256 MiB. All six commands issued one
GET, computed one publisher MD5 pass, and agreed on the scientific request,
registered SHA-256, and independently hashed archive bytes.

| Destination | Total SHA-256 bytes across individual commands | Archive SHA-256 passes |
| --- | ---: | ---: |
| APFS | 9,445,080 / 9,445,080 / 9,445,080 | 1 |
| Journaled HFS+ | 28,331,307 / 28,331,311 / 28,331,311 | 3 |

The HFS+ archive had whole-second timestamps. The two extra payload
passes are consistent with verification at sealing and at commit, where
the digest cache refuses a fresh coarse observation. A narrower change
to reuse the stored inventory JSON removes a duplicate encoding without
changing these payload checks.

## Check committed payloads directly against the seal

Commit walks the payload once against the already admitted seal. It
borrows the recorded file witnesses and rejects an unexpected path before
hashing it. It checks missing files, read-only permissions, the anchored
directory, and the digest of each expected file. Publication builds,
encodes, and sorts its file inventory at sealing.

Three interleaved debug pairs per filesystem on macOS ARM64 downloaded
the same 9 MiB opaque archive from loopback into fresh projects. Every
trial matched the scientific request, registered output digest, and
independently hashed archive. Each used one publisher MD5 pass.

| Destination | Payload SHA-256 passes before and after | Median wall time before → after |
| --- | ---: | ---: |
| APFS | 1 | 383 → 375 ms |
| Journaled HFS+ | 3 | 757 → 774 ms |

The timing comparison was inconclusive. These builds verified bytes at
both sealing and commit on coarse filesystems. The verification
fixture covers unexpected and missing files, writable payloads, and a
same-size overwrite made read-only before the check. The bounded walk
continues after finding an unexpected file so an exceeded depth or entry
budget still returns the resource refusal. All 91 generation tests and
12 CLI integration tests passed, including the tree-limit regression
and exact replay of all 45 scientific tables. Formatting and strict
storage Clippy passed.

## Verify retired files against their recorded digests

Generation trash, restore, and purge verify payload files against the
stored digests at their current location. They still compare the complete
inventory, or the remaining subset when resuming a partial purge. Cleanup
also verifies the exact disk seal bytes. The move-recovery fixture rejects
a same-size payload rewrite, and the partial-purge fixture now leaves a
sealed file for the resumed verifier to check.

Three paired debug trials on Apple M5 used journaled HFS+, local projects,
one CPU, and a 9 MiB retired archive. Each measured command began with a
recent archive timestamp. All trials preserved the active head and matched
the archived request, payload digest, and seal after restore.

| Command | Median SHA-256 bytes before → after | Median wall time before → after |
| --- | ---: | ---: |
| Trash | 28,334,007 → 18,890,735 | 163.1 → 122.1 ms |
| Restore | 47,221,927 → 28,335,395 | 249.6 → 151.3 ms |
| Purge | 37,756,221 → 18,881,844 | 193.7 → 116.0 ms |

One APFS control pair used essentially the same hash volume in both
builds. An initial HFS+ diagnostic without controlled timestamps sometimes
reused a settled digest during baseline purge. The table covers the
fresh-timestamp case. The batch added nine production and 19 test lines.
Formatting and 57 focused tests passed, including all 23 scientific
references and exact replay of all 45 pipeline tables.
[Raw paired measurements](../../bench/baselines/2026-11-30-retirement-witness-hashing.json)

## Verify unpublished cleanup against its receipt

The first cleanup scan records the tree, including file digests and empty
directories. Trash marking, restore, and purge verify each observed entry
against that receipt. The verifier rejects unexpected entries and requires
the complete tree except when resuming an interrupted purge. Trash marking
still flushes the tree in postorder. The restore fixture now checks that a
same-size payload rewrite leaves the diagnostic data in trash.

Three paired debug trials on Apple M5 used a recently touched 9 MiB
diagnostic file and an empty directory on journaled HFS+. All trials
preserved the expected file digest and empty directory through restore,
and purge removed the container without creating a published head.

| Command | Median SHA-256 bytes before → after | Median wall time before → after |
| --- | ---: | ---: |
| Trash | 56,623,104 → 37,748,736 | 311.0 → 234.2 ms |
| Restore | 37,748,736 → 18,874,368 | 178.1 → 95.6 ms |
| Purge | 37,748,736 → 18,874,368 | 180.3 → 97.1 ms |

The APFS control pair used one payload pass in each command for both
builds. The batch added 49 production and 13 test lines. Formatting and
45 focused tests passed, including all 23 scientific-reference tests and
exact replay of all 45 pipeline tables.
[Raw paired measurements](../../bench/baselines/2026-11-30-unpublished-witness-hashing.json)

## Pin the quantified cohort in one pass

QC capture and verification batch the count generation lookup and pin the
observed paths once per pass. The final catalog check compares all captured
generation IDs. Current QC decisions are compared using both their typed
descriptors and exact fingerprints.

Three interleaved pairs on macOS ARM64 used the six-library `micro-ci`
dataset on APFS. Each build started from a fresh project with preprocessing
and quantification complete. The test measured an initial DE invocation
and a repeat with the same contrast. All paired trials matched the request
digest and five independently verified HDF5 digests.

| Invocation | Median SQLite opens | Median SQL statements | Median time | Median peak RSS |
| --- | ---: | ---: | ---: | ---: |
| Initial DE | 25 → 10 | 754 → 749 | 557.7 → 557.0 ms | 49.6 → 49.6 MiB |
| Repeat DE | 18 → 8 | 491 → 486 | 217.6 → 210.5 ms | 38.7 → 38.5 MiB |

[Paired measurements](../../bench/baselines/2026-11-30-qc-cohort-heads.json)

## Check QC and count inputs under one run lock

DE and normalization assess run QC and verify eligible count inputs while
holding the same run lock. An invalid count is demoted as before and is
omitted from the frozen quantified cohort. Correlation's DE-producer
validation rechecks the count inputs and QC under its own run lock.

Three paired debug trials on Apple M5 used fresh six-library `micro-ci`
projects on APFS. The same executable prepared and quantified both sides
of each pair. With two CPUs and 1 GiB, the initial DE command used
749 → 695 SQL statements and the repeat used 486 → 432 in every pair.
Median wall times were 551.1 → 549.1 ms and 209.3 → 208.9 ms. Each repeat
reused its original generation. All six QC fingerprints, the scientific
request digest, and the five independently hashed HDF5 outputs matched.

Formatting and 21 focused tests passed, including bad-count demotion, QC
exclusion, shared reuse and exact replay of all 45 pipeline tables. The
batch added 14 Rust lines.
[Paired measurements](../../bench/baselines/2026-12-01-de-cohort-admission.json)

## Trim coarse-timestamp reads during reference publication and retirement

Local reference publication checks settings at admission and authenticates
both source files as part of sealing. Commit checks the source witnesses
again. Shared publication still checks the sources before writing to the
shared store. Generation retirement and restore compare the disk seal
directly with the SHA-256 recorded in the retirement receipt.

Three interleaved debug pairs per filesystem used the same 528-transcript
`micro-ci` reference on Apple M5, with two CPUs and 3 GiB. Each fresh HFS+
build started near a whole-second tick with the source mtime set to the
next second. This kept the source digest observations unqualified during
the entire build. The retirement runs allowed the payloads to settle and
touched the 3,390-byte HFS+ seal before each measured command.

| Filesystem and operation | Median SHA-256 bytes before → after | Median elapsed before → after |
| --- | ---: | ---: |
| HFS+ fresh reference | 10,758,998 → 9,765,953 | 1,315 → 1,309 ms |
| HFS+ trash | 10,170 → 6,780 | 43 → 42 ms |
| HFS+ restore | 1,492,523 → 1,485,743 | 50 → 52 ms |
| APFS fresh reference | 2,501,235 → 2,501,235 | 1,082 → 1,083 ms |

The HFS+ build saved exactly the 993,045 source bytes at the median.
One early trash trial hashed additional payload bytes with a cold
digest cache. Both builds matched the request and all five independently
hashed reference outputs on both filesystems. The HFS+ restore rejected
a same-size JSON rewrite and a same-size inode replacement with the
original mtime. Restoring the original seal bytes allowed the operation
to finish with the selected reference unchanged.

The batch added 18 Rust lines. Formatting, strict Clippy for storage,
ingest and the CLI, and 164 focused tests passed. The opt-in source
calibration stayed ignored. The exact pipeline reproduced all 45 tables.
These measurements predate [the single archive publication verification](#authenticate-fresh-archives-once-after-the-source-check).

[Raw measurements and digest checks](../../bench/baselines/2026-12-01-coarse-reference-and-retirement-macos-arm64.json)

## Authenticate both cleanup names through one inode

After creating a hard link during trash or restore, input cleanup
authenticates the opened file and checks that both names still resolve
to its observed inode before removing the source name. It verifies the
remaining name after the unlink. Cross-device copies keep independent
byte checks at each location.

Three interleaved pairs per filesystem on macOS ARM64 moved and restored
the 28,928,362-byte pinned `SRR1574235` archive. The disposable projects
had native counts from a separate paired SRA fixture. They registered
the measured archive as an unused local input. The HFS+ trials set the
archive mtime ahead of the command start to force the coarse-timestamp
verification path.

| Filesystem and operation | SHA-256 bytes before → after | Median elapsed before → after |
| --- | ---: | ---: |
| HFS+ trash | 173,594,059 → 144,665,673 | 784.5 → 668.4 ms |
| HFS+ restore | 144,641,810 → 115,713,448 | 643.7 → 527.5 ms |
| APFS trash | 115,737,244 → 86,808,859 | 513.9 → 393.2 ms |
| APFS restore | 115,713,448 → 86,785,086 | 497.7 → 378.4 ms |

Every trial preserved all selected heads, the native abundance digest,
and the exact archive bytes and registration after restore. The new
regression substitutes a different inode with identical bytes between
linking and removal. Verification refused it and preserved both names.
Formatting, strict Clippy for storage and the CLI, and 41 focused tests
passed, including process interruption and the exact pipeline replay.
The batch added 57 Rust lines, including 24 test lines.

[Raw archive cleanup measurements](../../bench/baselines/2026-12-01-input-cleanup-link-verification-macos-arm64.json)

## Authenticate cross-device cleanup while copying

When Unix reports distinct source and destination devices, trash and restore
verify the source during the staged copy. The copy is bounded by the recorded
file size and polls the existing ownership fence. It replaces the separate
source digest read before copying. The staged file is verified after sync, and
both names are checked before unlinking the source. Staging refuses symlinks
and additional hard links on Unix before it truncates any partial copy.

Five interleaved pairs on macOS ARM64 moved a registered 28.9 MB public SRA
archive from a journaled HFS+ image to the project's APFS trash and restored it
to HFS+. Both binaries used the same unoptimized profile without debug
symbols or incremental compilation. All trials preserved selected generation
heads, the archive digest and its restored registration, and the paired
quantification output.

| Operation | SHA-256 bytes before → after | Median wall time before → after |
| --- | ---: | ---: |
| Trash from HFS+ to APFS | 173,593,876 → 173,593,853 | 810.1 → 804.9 ms |
| Restore from APFS to HFS+ | 115,713,448 → 115,713,448 | 557.2 → 556.2 ms |

The digest now runs within the copy, so hash volume is effectively unchanged.
Wall times were similar for this cached fixture. The 12 focused storage tests
passed, including a partial-stage retry and refusal of changed or grown
sources. Formatting and strict storage Clippy passed.

[Raw cross-device cleanup measurements](../../bench/baselines/2026-12-01-cross-device-input-cleanup-macos-arm64.json)

## Authenticate fresh archives once after the source check

The archive path flushes and protects the complete payload and prepares a
receipt from producer witnesses. It validates the current source, then
authenticates the payload against the receipt before writing the seal. The
final catalog transaction advances the existing state, checks the frozen
request and source, and selects the generation. Archive hashing happens
outside the writer transaction. The standalone seal and commit operations
retain their verification boundaries.

Five alternating pairs per filesystem downloaded the 28,928,362-byte
SRR1574235 archive over loopback into fresh one-CPU, 256 MiB projects on
Apple M5. Both binaries used the same unoptimized profile without debug
symbols or incremental compilation. Each trial issued one GET and one MD5
pass and matched the request, committed archive digest, independently
hashed file, and `EXTRACT_PENDING` run state.

| Destination | Archive SHA-256 passes before → after | Total SHA-256 bytes before → after, median | Wall time before → after, median |
| --- | ---: | ---: | ---: |
| APFS | 1 → 1 | 28,938,037 → 28,938,037 | 642 → 636 ms |
| Journaled HFS+ | 3 → 2 | 86,812,247 → 57,878,099 | 1,212 → 1,089 ms |

The regression fixture rejected a same-size archive rewrite after the
source check and preserved the old head on transaction rollback. The 94
generation tests and 40 CLI tests passed, including shared archive workflows
and exact replay of all 45 scientific tables. Formatting and strict Clippy
for storage, ingest, and the CLI passed.

[Raw archive publication measurements](../../bench/baselines/2026-12-01-archive-commit-verification-macos-arm64.json)

## Measure archive verification across cache and generation volumes

The current release build downloaded the pinned 28.9 MB archive three
times for each placement, with one CPU and 256 MiB. The journaled HFS+
volume was a disposable image with ownership enabled on the Apple M5.
All 12 trials issued one GET, verified the publisher MD5 once, and
published the same scientific request and read-only archive SHA-256.

| Transfer cache | Generation | Archive SHA-256 passes | Median wall time |
| --- | --- | ---: | ---: |
| APFS | APFS | 1 | 0.346 s |
| Journaled HFS+ | APFS | 1 | 0.417 s |
| APFS | Journaled HFS+ | 2 | 0.681 s |
| Journaled HFS+ | Journaled HFS+ | 2 | 0.723 s |

The installed archive filesystem determined the hash count in this
fixture. Descriptor cloning succeeded on APFS and returned `ENOTSUP`
on HFS+. A read lease on the transfer descriptor returned `EPERM`
for the normal user on both volumes.
[Darwin file lease interface](https://github.com/apple-oss-distributions/xnu/blob/main/bsd/sys/fcntl.h)

All eight HFS+ same-size rewrites through a previously opened descriptor
changed the digest while preserving device, inode, length, mode, mtime,
and ctime. The same eight APFS probes changed the file observation. In
four more HFS+ trials the user immutable flag remained set, the descriptor
could still write, and the observation including flags stayed equal.
Both existing generation regressions passed on HFS+. The publication
path retains its final digest check there.
[Placement and rewrite measurements](../../bench/baselines/2026-12-01-archive-filesystem-boundary-macos-arm64.json)

## Authenticate complete ingest bundles after the source check

The admitted download, extraction, preprocessing and reference publishers
all provide witnesses for every file. They now use one final payload
verification after the caller validates the current source, before the
seal is written and selected inside the catalog transaction. The
standalone seal and the analysis and quantification lifecycles retain
their early verification.

Five alternating pairs per filesystem prepared fresh references from
the uncompressed `micro-ci` sources on macOS ARM64. Every trial matched
the request digest, both input witnesses, the annotation mapping summary,
and all five independently hashed reference outputs.

| Destination | Total SHA-256 bytes before → after, median | Whole-file digests | Median wall time before → after |
| --- | ---: | ---: | ---: |
| Journaled HFS+ | 9,765,978 → 8,287,054 | 27 → 21 | 1,312 → 1,307 ms |
| APFS | 2,501,248 → 2,501,248 | 9 → 9 | 1,083 → 1,076 ms |

The timing ranges overlapped on both filesystems. The complete-payload
check still rejected a same-size FASTQ rewrite after admission. The
generation tests covered retained heads and rollback on a same-size
archive rewrite or a catalog failure. Formatting, strict Clippy for
storage, ingest and the CLI, 103 focused unit tests, and 44 CLI tests passed.
The CLI tests included exact replay of all 45 scientific tables.
The batch added 12 Rust lines including six test lines.

[Raw reference publication measurements](../../bench/baselines/2026-12-01-ingest-payload-verification-macos-arm64.json)

## Authenticate ingest inputs in the final publication check

The admitted ingest publisher verifies its inputs alongside the payload
after the source check. This removes the earlier input digest pass from
that path. Standalone sealing still authenticates inputs before writing
the seal. Producer lineage uses the sorted seal inventory, and required
outputs borrow the registered paths during sealing.

Three alternating pairs per filesystem prepared the same uncompressed
`micro-ci` reference on macOS ARM64. Each pair matched the recorded
input digests, request digest, annotation mapping and all five published
reference digests. On journaled HFS+, median SHA-256 volume fell from
8,287,219 to 7,294,174 bytes and whole-file digests fell from 21 to 19.
The difference matches the combined 993,045 bytes of the input FASTA
and GTF. APFS used 2,501,413 bytes of SHA-256 input in both builds.
Wall-time ranges overlapped.

The publication regression rewrote a same-size input after the source
check and verified that the previous head remained selected. All 103
focused unit tests and 18 CLI tests passed, including the exact 45-table
scientific replay. Formatting and strict Clippy for the affected crates
passed. The batch added ten Rust lines including eight test lines.

[Raw input verification measurements](../../bench/baselines/2026-12-01-ingest-input-verification-macos-arm64.json)

## Keep durable HTTP checkpoints at the same offset

The transfer seals a checkpoint when it first writes the receipt or the
offset advances. EOF, an interrupted body, or an admission failure can
arrive immediately after a checkpoint. Those paths still poll the fence
and reuse the already synced data and receipt at the same offset. A
loopback regression closes a declared eight-byte response before sending
the body. It observes the initial receipt and checks that interruption
leaves the same receipt inode, zero offset, and empty-prefix digest.

A separate filesystem probe rewrote 4,096 bytes in place and restored
read-only permissions. All 32 journaled HFS+ trials changed SHA-256 while
preserving the device, inode, length, mtime, ctime, permissions, and link
count. All 32 APFS trials changed the observed metadata. The archive
publication regression also passed with its project on the HFS+ image.
The installed HFS+ payload still needs the final digest check against the
transfer witness.

All 40 focused ingest tests and 55 CLI integration tests passed on macOS
ARM64, including transfer recovery and exact replay of all 45 scientific
tables. Formatting and strict ingest and CLI Clippy passed. The batch
added seven production and 48 regression test lines. End-to-end timing
was unmeasured.

## Require current version proof for completed-range responses

The HTTP downloader uses the same strong ETag parser for resume requests
and historical version checks. With no publisher MD5, an HTTP 416 can
confirm a saved prefix only when its strong ETag, effective URL and complete
length still match. The regression fixture exercises a changed tag with the
same Last-Modified date and a matching tag associated with a different
effective URL. Both results discard the saved prefix. A publisher MD5 still
authenticates completed bytes when supplied.

All 83 focused tests passed on macOS ARM64, including transfer recovery,
download publication and exact replay of all 45 scientific tables.
Formatting and strict Clippy for ingest and the CLI passed. The batch
added one production line and ten regression lines. Runtime was unmeasured.

## Classify digested files once per stream

Whole-file verification and its confirmation pass share one hashing loop.
Artifact parsing and HTTP transfer resolve the digest byte counter once
per file stream. Download attempts also share the selected remote files
between transfer, history lookup, and manifest writing. The canonical
request continues to sort a copy of the list.

Three interleaved pairs on macOS ARM64 downloaded 65,536 100-base reads per
mate over loopback. Each mate was 14,417,920 bytes. The earlier and current
unoptimized binaries published identical request and payload digests in all
six trials. Each made two GET requests, decoded two FASTQ streams, and
reported 28,835,840 FASTQ digest bytes and the same SHA-256 and MD5 totals.
Median elapsed times were 892.5 and 884.8 ms, with overlapping trials.

The batch added 20 production Rust lines. All 133 focused tests passed,
including interrupted transfers, shared-result and file cleanup workflows,
and exact replay of all 45 scientific tables. The multi-file retry test
uses basenames whose sort order differs from transfer order. Formatting
and strict Clippy for the touched crates passed.

[Raw download measurements](../../bench/baselines/2026-12-01-digest-accounting-download-macos-arm64.json)

## Hold the authenticated descriptor through named HTTP resume

Named resume uses one opened file for hashing the saved prefix, dropping
uncommitted bytes, and appending the response. Before advancing a durable
receipt, publication checks the synced descriptor against the checkpoint
path and declared length. The APFS anonymous writer still refreshes the
named checkpoint with its independent snapshot.

A loopback fixture exchanged the checkpoint for a different inode with
identical bytes after the range request. Both a valid partial response and
a valid complete-range response rejected the substitution. Neither changed
the replacement, the old inode's contents, or the saved receipt.

All 84 focused tests passed on macOS ARM64, including transfer recovery,
download publication and exact replay of all 45 scientific tables. Five
resume tests also passed with their temporary projects on journaled HFS+.
Formatting and strict Clippy for ingest and the CLI passed. The batch
removed 19 production lines and added 38 test lines. Wall time was unmeasured.

## Reuse HTTP connections across downloads

Each download thread keeps one Reqwest client for the current origin and
effective connect and read limits. A tighter transfer deadline still
uses the shorter limits. The client keeps up to one idle socket per host
for ten seconds. Both transfers and history validation request identity
encoding with the same client construction.

The before and after debug binaries each downloaded 48 FASTQ files for
24 fresh runs on Apple M5 with one worker and one admitted CPU. The
loopback HTTP/1.1 server counted accepted connections and GETs. Every
trial made 48 GETs and matched the before and after request digests, all
48 independently hashed payloads and all five digest and decode counters.

| Loopback server | Interleaved pairs | TCP connections before → after | Median elapsed before → after |
| --- | ---: | ---: | ---: |
| No added delay | 5 | 48 → 1 | 6.69 → 6.70 s |
| 25 ms added per accepted socket | 3 | 48 → 1 | 8.39 → 6.73 s |

The delay measures sensitivity to connection setup in a controlled fixture.
All 119 focused tests passed, including keep-alive, resume, stalled
transfers and exact replay of all 45 scientific tables. The opt-in
reference source calibration stayed skipped. Formatting and strict
Clippy passed. The batch added 39 production and 35 test lines.

[Raw connection measurements](../../bench/baselines/2026-12-01-http-connection-reuse-macos-arm64.json) · [Reqwest connection pooling](https://docs.rs/reqwest/0.13.5/reqwest/blocking/struct.Client.html)

## Inspect correlation shape while authenticating a new TSV

Matrix header and full-shape planning use one authenticated input path.
For a fresh TSV, the shape inspector consumes the same bytes as the
SHA-256 stream. A coarse timestamp still requires confirmation. Header
inspection can stop after its parsed prefix when an authenticated digest
is cached. Native HDF5 retains descriptor-based inspection.

Five interleaved pairs per filesystem used a fresh 783,648-byte matrix
with 128 genes and 1,024 samples and ran single-threaded Pearson top-8
on Apple M5. All 20 trials matched the edge file SHA-256, resource estimate
and network statistics. The benchmark includes planning and network output.

| Filesystem | SHA-256 bytes before → after | Whole-file digests before → after | Median elapsed before → after |
| --- | ---: | ---: | ---: |
| APFS | 828,254 → 828,254 | 2 → 2 | 76.3 → 74.7 ms |
| Journaled HFS+ | 4,007,452 → 3,223,804 | 7 → 6 | 102.9 → 99.6 ms |

APFS removed a separate traversal for shape inspection. HFS+ saved one
full input digest. Timing ranges overlapped. All 181 focused tests passed,
including scientific references, strict export and exact replay of all 45
scientific tables. Formatting and strict Clippy passed. The batch added
six Rust lines.

[Raw matrix inspection measurements](../../bench/baselines/2026-12-01-correlation-input-inspection-macos-arm64.json)

## Verify generation payloads once per cleanup run

Cleanup verifies the selected count payload and each distinct producer
payload when it checks the complete run group. Each source path still
checks its own registration after the producer check restores any
qualified cached digest. Receipt validation retains the exact catalog
and per-file ownership checks.

Five interleaved pairs per filesystem previewed cleanup of 16 paired
lanes downloaded and quantified in disposable projects on Apple M5.
Every preview selected the same 32 files and preserved the catalog heads
and payload digests. The HFS+ fixture used future modification times to
exercise the coarse-timestamp fallback.

| Filesystem | SHA-256 bytes before → after | SQLite statements before → after | Median elapsed before → after |
| --- | ---: | ---: | ---: |
| APFS | 63,255 → 47,710 | 587 → 434 | 165.1 → 102.4 ms |
| Journaled HFS+ | 20,779,072 → 1,132,667 | 555 → 401 | 294.8 → 108.7 ms |

The final binary moved and restored all 32 FASTQs as one operation on
each filesystem, with matching registrations, payload digests and
selected heads. A damaged count manifest holds the group before marking
any file for cleanup. All 83 focused tests passed on the final code,
including crash recovery, count reuse and exact replay of 45 scientific
tables. Formatting and strict Clippy passed. The batch added 32 Rust lines.

[Raw cleanup measurements](../../bench/baselines/2026-12-01-cleanup-run-proof-macos-arm64.json)

## Verify the cleanup catalog once per producer

Cleanup planning reads the selected count proof and each registered
producer output set once per run group. Planning and durable receipt
verification share the exact per-file checks for consumed inputs and
producer registrations. Apply and recovery still authenticate the
stored receipt before moving a file.

Five interleaved pairs on macOS ARM64 and APFS previewed cleanup of a
run with 16 paired lanes. Every trial selected the same 32 files and
hashed 47,642 bytes. Statements fell from 434 to 179, and median elapsed
time fell from 149.8 to 51.5 ms. An applied trial moved and restored all
32 FASTQs as one operation. Independent checks matched the registrations,
payload digests and selected generation heads after restoration.

All 89 focused storage and CLI tests passed, including exact replay of
45 scientific tables. An expanded regression confirmed that changing
one sealed FASTQ registration's role holds the entire group. Formatting
and strict Clippy passed. The batch added 78 Rust lines.

[Raw catalog measurements](../../bench/baselines/2026-12-01-cleanup-catalog-proof-macos-arm64.json)

## Share catalog verification across durable cleanup receipts

Status, cleanup application, recovery, restore, and purge verify a committed
consumer and producer once per receipt batch. Each referenced input binding
is checked against its consumer. Every receipt still checks its own archived
descriptor, per-file provenance, and on-disk witness. Historical receipts
continue to accept retired committed seals during catalog verification.

Five interleaved pairs on macOS ARM64 and APFS read the same 32 receipts
created by the previous binary from a 16-lane paired run. Status output
matched byte for byte. SQLite statements fell from 265 to 17 and median
elapsed time fell from 69.5 to 13.6 ms. The candidate restored all 32 files
with matching registrations, SHA-256 digests, and generation heads.

All 89 focused storage and CLI tests passed. The purge regression corrupts
the last receipt in the batch and confirms that purge refuses it. Formatting
and strict Clippy for the affected crates passed. The batch added 32 Rust
lines.

[Raw receipt measurements](../../bench/baselines/2026-12-01-cleanup-receipt-catalog-macos-arm64.json)

## Plan cleanup from one count selection per run

Cleanup now groups registrations by run before preparing descriptors. The
run metadata, selected count seal and input binding are loaded once for
each group. Each producer's verified seal supplies its digest to all of
its descriptors. Individual paths still require exclusive ownership and
matching bytes. Publication requires a complete eligible group, and all
files in an operation share a creation time and expiration deadline.

Five interleaved pairs on macOS ARM64 and APFS selected the same 32 files
in the same order, excluding generated receipt identities. Median preview
time fell from 54.3 to 16.7 ms and SQLite statements fell from 179 to 84.
Both builds performed three whole-file digests over 47,720 bytes. Apply
and restore preserved registrations, SHA-256 digests, and generation
heads. In a separate mixed-run replay, the eligible group moved all 32
files and the uncounted run kept its file.

All 89 focused storage and CLI tests, formatting and strict Clippy for
the affected packages passed. The batch added five Rust lines.

[Raw planning measurements](../../bench/baselines/2026-12-01-cleanup-planning-macos-arm64.json)

## Carry download witnesses directly into publication

The verified output witnesses move into the download manifest and then
the generation publisher. Final admission accounts for one set of these
records. The source check compares an unchanged catalog declaration with
the original declaration directly, and still compares selected requests
when the catalog changes.

Three alternating pairs per filesystem replayed the same 28,928,362-byte
archive on macOS ARM64 using fresh one-CPU, 256 MiB projects. All 12 trials
matched the request, HTTP evidence, registered output, independent archive
digest, selected committed generation, and successful job state. Every
trial used one GET and one publisher MD5 pass.

| Destination | Retained publication allowance before → after | Archive SHA-256 passes | Median wall time before → after |
| --- | ---: | ---: | ---: |
| APFS | 392,032 → 379,712 bytes | 1 | 650.1 → 649.3 ms |
| Journaled HFS+ | 393,376 → 380,736 bytes | 2 | 1,105.6 → 1,110.6 ms |

Peak process RSS was within 0.05 MiB of the previous median on each
filesystem. A journaled HFS+ regression still rejected a same-size edit
after the source check and preserved selection on transaction rollback.
All 124 focused ingest, storage, and CLI tests passed, including exact
scientific replay. Formatting and strict Clippy for ingest and the CLI
passed. The batch removed two Rust lines.

## Size analysis publication from frozen receipts

The first inventory uses existing receipts for metadata copied into the
generation and for private request data placed there. After the capacity
wait, the inventory authenticates those bytes with the producer output
receipts before preparing shared views. A same-size edit to a copied sample
sheet now fails admission against its frozen receipt.
[Inventory API](../../docs/adr/0061-size-analysis-publication-from-frozen-receipts.md)

Two paired debug replays per filesystem on macOS ARM64 ran DE with a
condition contrast and top-five Pearson correlation over 500 selected genes
on the 12-library `matrix-ci` fixture. The sample sheet had a 64 KiB unused
column value per run. Each replay configured the analysis settings in the
project file before execution. Eight strict exports independently verified all
19 files within their respective manifests. Both scientific request digests
and all 13 scientific file digests matched across replays.

| Filesystem and stage | Median SHA-256 volume before → after | Median elapsed time before → after |
| --- | ---: | ---: |
| Journaled HFS+ DE | 89.69 → 87.25 MB | 1,725.0 → 1,687.2 ms |
| Journaled HFS+ correlation | 51.30 → 46.72 MB | 1,345.2 → 1,332.8 ms |
| APFS DE | 14.04 → 14.04 MB | 892.7 → 895.8 ms |
| APFS correlation | 15.90 → 15.90 MB | 666.5 → 669.5 ms |

APFS used 45 whole-file passes for DE and 41 for correlation in both builds.
On HFS+, median counts were 208 to 215 for DE and 146.5 to 138 for correlation.
Individual elapsed times varied across pairs. The batch added 23 Rust lines,
including regression coverage. All 48 focused tests passed, including exact
pipeline output identity, shared publication, and failed admission and retry
cases. Formatting and strict Clippy for the affected packages passed.

## Authenticate copied inputs through the payload inventory

Sealing checks external inputs before protecting the payload. Inputs copied
into the generation can use the bytes already authenticated by the inventory
when the path, size and digest agree. Commit verifies the inventory again
and checks input receipts against that result. Inputs outside the inventory
still receive an independent check.

Three HFS+ pairs and one APFS pair reused the 12-library debug fixture above
with a 64 KiB unused metadata field per run. Each strict export authenticated
all 19 files in its manifest. Both scientific requests and all 13 scientific
file digests matched across the eight exports.

| Filesystem and stage | SHA-256 volume before → after | Whole-file passes before → after | Elapsed time before → after |
| --- | ---: | ---: | ---: |
| Journaled HFS+ DE | 86.89 → 83.67 MB | 204 → 199 | 1,689.3 → 1,663.9 ms |
| Journaled HFS+ correlation | 46.08 → 43.88 MB | 136 → 135 | 1,346.0 → 1,332.8 ms |
| APFS DE | 14.03 → 14.03 MB | 45 → 45 | 907.0 → 906.0 ms |
| APFS correlation | 15.90 → 15.90 MB | 41 → 41 | 668.0 → 672.1 ms |

HFS+ measurements are medians. The same-size copied-input rewrite regression
passed on APFS and HFS+, rejecting rewrites both before sealing and before
commit while preserving the previous selected generation. Formatting, strict
Clippy and 53 focused tests passed, including shared publication, retention,
and exact pipeline output identity. The batch added 64 Rust lines, including
37 lines of regression coverage.

## Read the active FASTQ registry directly

Direct FASTQ download already retires extracted read registrations when
it selects the download generation. Lookup now uses that active registry
directly. A restore can put a superseded extraction's bytes back at their
original paths, while its registrations stay retired. The regression keeps
both source URLs, prunes the current direct reads, restores the old bytes
and reuses the direct count generation.

Eight alternating pairs of debug `quant` invocations reused the same six
`micro-ci` count generations on Apple M5 and APFS. Every invocation kept
the six heads, request digests and abundance digests. Both builds decoded
zero FASTQs and performed 32 whole-file digests per invocation. SQLite
statements fell from 323 to 305 in every pair. Median elapsed time moved
from 108.72 to 105.73 ms, with overlapping ranges.
[Measurements and digests](../../bench/baselines/2026-12-01-fastq-registry-macos-arm64.json)

The batch removed 15 production Rust lines and added 41 regression-test
lines. Formatting, strict Clippy and 81 focused tests passed, including
source switching, restore and crash recovery, exact scientific output
identity, and strict export.

## Verify the installed cross-device cleanup copy

The staged copy authenticates the source as it reads and syncs the
destination. After installing the copy, cleanup verifies both names
before unlinking the source. It still checks the surviving name. Trash
directory validation uses the receipt state held under the maintenance
pin. The interrupted-copy regression confirms that corrupt installed
bytes leave the original intact and the move pending.

Four alternating pairs on Apple M5 moved the same 28,928,362-byte archive
between a journaled HFS+ image and APFS. Every trial preserved all heads,
the native abundance digest, and the archive bytes and registration.

| Median | Trash before → after | Restore before → after |
| --- | ---: | ---: |
| SHA-256 bytes | 173,593,922 → 144,665,537 | 115,713,448 → 86,785,086 |
| Whole-file digests | 9 → 8 | 4 → 3 |
| SQLite statements | 39 → 38 | 33 → 31 |
| Debug elapsed time | 1,219 → 1,027 ms | 831 → 636 ms |

Formatting, strict Clippy and 56 focused tests passed, including copy
recovery, shared storage, retention and exact scientific output identity.
The batch added 10 Rust lines outside test files and 29 test lines.
[Paired cleanup measurements](../../bench/baselines/2026-12-01-cleanup-installed-copy-macos-arm64.json)

## Store one transcript ID during reference mapping validation

The mapping pass records whether each transcript has occurred in the
index using one map keyed by normalized ID. It counts mapped transcripts,
preserves index order for the first 20 unmatched examples, and refuses
duplicates whether or not they have a mapping.

Four alternating pairs on Apple M5 built a 12,000-transcript reference
with 25 intentionally omitted GTF mappings. All eight builds matched
the mapping summary, reference request digest and all five payload
digests. Median index and mapping validation fell from 65.65 to 53.57 ms.
Median full reference preparation moved from 3.564 to 3.556 s, and
median process peak RSS from 98.84 to 96.93 MiB.

Formatting, strict Clippy and 51 focused tests passed, including duplicate
ID rejection, index resource checks and exact scientific output identity.
The batch added 11 production Rust lines and 36 regression-test lines.
[Paired reference builds](../../bench/baselines/2026-12-01-reference-mapping-membership-macos-arm64.json)

## Remove unused ingest states

The catalog and scheduler no longer accept `DOWNLOADED`, `VERIFY_FAILED`,
or `CLEANED`. Current download publication records `EXTRACT_PENDING` for
archives and `VERIFIED` for FASTQs. Transfer and verification failures
record `DOWNLOAD_FAILED`. Quantified runs keep `QUANT_DONE` when input
cleanup records file disposition. The archive test and calibration producers
now use the same archive completion state as the downloader.

RNAP catalog version 2 constrains the state column to current labels.
Read-only and writable open paths reject version 1 without writing its
catalog. Formatting, strict Clippy for the affected packages and 106
focused tests passed on macOS ARM64. The tests covered SQL state rejection,
downloads, extraction, retention and analysis progress.
[Run-state contract](../../docs/adr/0056-require-current-run-states-and-lineage.md)

## Write the catalog inventory directly to the seal file

Generation publication encodes a bounded inventory once. It writes the
same compact JSON to the durable seal witness in 64 KiB chunks. On Unix
the atomic writer already syncs the generation directory. Publication
syncs its ancestors and checks ownership before the catalog commit.

The 12-library `matrix-ci` replay restored the same project before each
build. The DE seal went from 14,191 to 11,980 bytes and the correlation
seal went from 6,281 to 5,370 bytes. Both candidate seals matched the
catalog inventory byte-for-byte. The two scientific request digests
and all 16 scientific payload digests matched across the replay. The
candidate verified lineage and completed export with current-design
validation.

Formatting, strict Clippy and 52 focused tests passed on macOS ARM64,
including seal refusal, cancellation, rollback, retirement and retained
view migration. The batch added eight Rust lines, including two lines
that assert byte identity in the existing publication test.

## Read progress and biological identity in one query

The progress reader joins each run to its one declared sample identity
through the metadata primary key. Cohort rows are restored to the
requested ordinal after the read budget has checked the borrowed SQLite
cells. Full scientific reads continue to load all fields and preserve
the requested sample order.

Five alternating pairs per scope on macOS ARM64 matched the complete
status JSON and preserved every stored note. The resolved fixture placed
its selected accessions in descending order. After one declared identity
changed, both builds produced the same cohort error.

| Catalog | SQLite statements before → after | Median elapsed before → after |
| --- | ---: | ---: |
| 1,024 directly registered, 64 KiB notes | 58 → 55 | 97.88 → 97.43 ms |
| 2,048 selected of 2,304, 32 KiB notes | 58 → 55 | 295.15 → 286.58 ms |

Elapsed ranges overlapped. Each scope prepared one fewer statement.
Formatting, strict Clippy and 47 focused tests passed, including cohort
narrowing, malformed identity, admission and scientific metadata reuse.
The batch added ten Rust lines.
[Paired progress runs](../../bench/baselines/2026-12-01-progress-identity-macos-arm64.json)

## Read QC decisions for pending scheduler work

The scheduler reads stored QC decisions for pending count workers,
preprocessing repair, and completed-run cleanup. It authenticates every
selected decision. Quantification still refreshes eligibility under its
run lease. A dispatch that fills all local CPU slots waits for worker
notification or the existing external polling timeout.

The macOS ARM64 debug benchmark ran 48 paired libraries of 5,000
fragments through strict preprocessing and quantification, with four
workers at two threads each. All six runs matched 96 request digests and
144 independently hashed output files. Each used 192 FASTQ decodes and
zero decoded scratch bytes.

| Median across three trials per build | Before | After |
| --- | ---: | ---: |
| SQLite statements | 22,689 | 21,928 |
| SQLite statements prepared | 10,167 | 9,879 |
| Wall time | 11.35 s | 10.85 s |
| User CPU time | 31.68 s | 29.71 s |

Both timing ranges overlapped. All three updated trials issued fewer
statements than every baseline trial. Formatting, strict CLI Clippy and
20 focused checks passed, including the exact 45-table pipeline replay.
[Paired scheduler runs](../../bench/baselines/2026-12-01-scheduler-eligibility-macos-arm64.json)

## Capture the reference selection and settings together

Quantification, count reuse, and analysis now read the selected reference
and persisted project settings together when capturing a reference.
The selection cursor stays open while checking the committed registration,
so both reads observe the same catalog snapshot. Publication still
checks the selected reference and relevant settings under its own fence.

Three interleaved pairs of macOS ARM64 debug runs processed 24 paired
libraries with 5,000 fragments each. All runs reproduced 48 scientific
request digests and 72 independently hashed count and trimmed-read files.
The warm command retained all selected generations and opened zero
FASTQ decoders.

| Median across three trials per build | Before | After |
| --- | ---: | ---: |
| Fresh SQLite statements | 11,078 | 10,962 |
| Warm SQLite statements | 1,688 | 1,616 |
| Fresh wall time | 5.410 s | 5.578 s |
| Warm wall time | 0.212 s | 0.206 s |

Every warm trial saved 72 statements, three per library. Fresh timing
ranges overlapped. Formatting, strict Clippy for storage and the CLI, and
18 focused tests passed, including the exact 45-table pipeline replay.
[Reference capture measurements](../../bench/baselines/2026-12-01-reference-pin-snapshot-macos-arm64.json)

## Validate references during startup for runs with counts to recover

Startup reconciles QC under run exclusion and reads the selected count
generation. Pending runs without a count selection return from count
recovery at that point. Counted runs still verify the reference during
recovery, and quantification workers validate it before using the index.

Three interleaved pairs on macOS ARM64 each exercised 96 paired libraries.
The queued fixture had no selected counts and remained `RESOLVED` without
opening FASTQ decoders. In the separate fresh workflow every run reached
`QUANT_DONE`. All 192 request digests and 288 independently hashed
trimmed-read and abundance payloads matched.

| Median across three trials per build | Before | After |
| --- | ---: | ---: |
| Queued startup, SQLite statements | 1,247 | 1,055 |
| Queued startup, wall time | 63.16 ms | 45.93 ms |
| Fresh workflow, SQLite statements | 44,527 | 44,259 |
| Fresh workflow, wall time | 19.52 s | 16.83 s |

Each queued trial saved exactly two statements per library. Fresh timing
ranges overlapped. Formatting, strict CLI Clippy and 22 focused tests
passed, including input and crash recovery and the exact 45-table replay.
[Count recovery measurements](../../bench/baselines/2026-12-01-empty-count-snapshot-macos-arm64.json)

## Reuse the current QC decision and historical count request

Count reconciliation uses the QC decision it just recorded under the run
lock. Historical selection checks the count manifest against the request
digest that found the candidate. The original source, preprocessing, payload,
and publication checks still apply. The two changes removed 36 Rust lines.

Four interleaved pairs on macOS ARM64 used 48 paired libraries with 1,000
fragments each and strict preprocessing. Repeating the one-thread request
kept the same 48 count generations. Alternating one and two sampling threads
reselected the exact expected generations from 96 recorded requests. Both
builds opened zero FASTQ decoders and preserved all 288 verified count
files and trimmed reads.

| Median across four trials per build | Before | After |
| --- | ---: | ---: |
| Repeat quantification, SQLite statements | 3,219 | 3,171 |
| Repeat quantification, wall time | 0.423 s | 0.434 s |
| Historical reselection, SQLite statements | 8,067 | 8,067 |
| Historical reselection, wall time | 1.037 s | 0.975 s |

Each repeat trial saved one statement per library in its matched pair.
Wall-time ranges overlapped. The first repeat trial of the candidate took
1.90 seconds and remains in the record.
Formatting, strict Clippy for the touched crates, and 47 focused CLI tests
passed. The tests covered corrupt count history, pruned reads, QC repair,
shared results, and exact scientific output identity.
[Paired count reuse measurements](../../bench/baselines/2026-12-01-current-count-reuse-macos-arm64.json)

## Read current reference and run settings in one snapshot

Reference admission and publication checks read the selected head, its
committed inventory and registrations, and effective settings in one
catalog statement. The same registration checks apply to selecting a
reference for publication. Ingest policy checks observe the run and its
project settings together. Filesystem verification and writer fences
remain in place.

Six interleaved pairs on macOS ARM64 ran 48 paired libraries with 3,000
fragments each and strict preprocessing. All 96 scientific request
digests and 144 independently hashed count and trimmed-read payloads
matched. Repeat invocations kept every selected generation and opened
zero FASTQ decoders.

| Median across six trials per build | Before | After |
| --- | ---: | ---: |
| Fresh quantification, SQLite statements | 21,743 | 21,281 |
| Fresh quantification, wall time | 9.565 s | 10.270 s |
| Repeat quantification, SQLite statements | 3,075 | 2,930 |
| Repeat quantification, wall time | 0.443 s | 0.466 s |

Fresh quantification was slower in five pairs. In the second round,
median combined process CPU time was 21.73 seconds before and 21.46
seconds after. Median cumulative fasterp time was 14.22 and 14.16 seconds.
The measurements establish fewer SQLite statements and consistent catalog
reads. The wall-time regression remains unexplained.
Formatting, strict Clippy for the affected crates, and 41 focused tests
passed. The tests covered missing reference heads, concurrent reference
selection, changed ingest settings, and exact scientific output identity.
[Paired catalog measurements](../../bench/baselines/2026-12-01-current-reference-and-run-settings-macos-arm64.json)

## Prioritize counts when the queue exceeds the worker limit

The scheduler dispatches ready count jobs before preprocessing when their
queue exceeds the configured count worker limit. Short queues keep the
prior order. CPU, worker, and memory limits govern both orders.

An unconditional count-first control reduced the 48-library queue wait from
1.594 seconds to 0.016 seconds. It also loaded the index 13 to 16 times,
against one load in every original run. Median batch wall time rose from
9.320 to 10.285 seconds. This trial was discarded.

The retained policy used one index load in every trial. Four interleaved
pairs used 48 paired libraries with 3,000 fragments apiece. Two more pairs
used 96 libraries with 5,000 fragments apiece. The Apple M5 ran with an
eight-CPU budget and two threads per worker. The two fixtures matched all
288 scientific request digests and 432 independently hashed abundance and
trimmed-read payloads across their respective builds. Each workflow decoded
each original and trimmed FASTQ once.

| Median across trials | 48 libraries, before → after | 96 libraries, before → after |
| --- | ---: | ---: |
| Per-library queue wait | 1.240 → 0.698 s | 1.433 → 0.642 s |
| Time to the median completed count | 6.048 → 5.230 s | 12.208 → 11.361 s |
| Combined process CPU time | 20.996 → 19.756 s | 63.576 → 60.856 s |
| Batch wall time | 9.281 → 9.068 s | 20.639 → 20.588 s |

Queue wait measures the interval from the preprocessing attempt's durable
success to the start of the corresponding count attempt. Time to a
completed count starts with the first preprocessing attempt. Wall-time
ranges overlapped for both cohort sizes.
Formatting, strict CLI Clippy, and 44 focused tests passed. Coverage
includes the constrained resource pool, extraction recovery, count index
sharing, and exact scientific output identity.
[Paired dispatch measurements](../../bench/baselines/2026-12-01-count-dispatch-waves-macos-arm64.json)

## Use spare CPU for preprocessing before counts are ready

The scheduler makes all available worker slots eligible for preprocessing
when the count queue is empty. A short queue preserves space for a count
worker. When a full count wave dispatches first, preprocessing can use
the remaining slots. The CPU budget still caps dispatch and the resource
pool still admits each job's CPU, memory, and disk request.

Four paired trials used 48 libraries with 3,000 fragments apiece. One
paired trial used the pinned 200-library dataset with 50,000 fragments
apiece. Both builds used fresh projects with pre-registered local FASTQs,
strict preprocessing, and eight CPU slots on the same Apple M5. All 496
scientific request digests and 744 independently hashed abundance and
trimmed-read payloads matched across their respective workloads.

| Measure, before → after | 48 libraries, medians | 200 libraries, one pair |
| --- | ---: | ---: |
| Batch wall time | 9.515 → 8.509 s | 297.285 → 288.381 s |
| Time to first count | 0.734 → 0.829 s | 4.884 → 6.349 s |
| Time to the median completed count | 5.506 → 4.894 s | 138.680 → 157.287 s |
| Combined process CPU time | 20.656 → 20.215 s | 1,245.353 → 1,324.261 s |
| Index loads | 1 → 1 | 67 → 140 |
| Peak concurrent preprocessing jobs | 3 → 4 | 3 → 4 |

The code favors batch throughput. The 200-library replay completed sooner
and used more CPU, loaded the index more often, and delivered the median
count later. The pair measures local quantification and leaves the earlier
download-to-export timing difference open.

Formatting, strict CLI Clippy, and 45 focused tests passed, including
constrained-memory scheduling and exact scientific output verification.
[Paired preprocessing capacity measurements](../../bench/baselines/2026-12-01-preprocess-spare-capacity-macos-arm64.json)

## Keep the index across short gaps between count jobs

The scheduler keeps the graph through a short gap while local
preprocessing feeds the next count wave. A preprocessing memory refusal
can release the idle graph after the pool lock is free. The same check
applies when its existing allowance grows. The index's memory claim
stays live through retention, and active mappers keep the graph pinned.
The idle deadline is at most two seconds and at most half the configured
resource wait, so other processes can obtain the capacity.

Two paired debug trials used 24 paired libraries with 50,000 fragments
each on the Apple M5, with eight CPU slots and strict preprocessing.
Each build started from fresh projects with pre-registered FASTQs. All
48 scientific request digests and 72 independently hashed count and
trimmed-read payloads matched.

| Measure | Before | After |
| --- | ---: | ---: |
| Index loads in the two trials | 12 and 11 | 1 and 3 |
| Median combined process CPU time | 160.567 s | 156.123 s |
| Median batch wall time | 37.544 s | 39.033 s |

One pair finished sooner and the other took longer. The trials establish
fewer index loads at this library size. They leave the 200-library wall-time
target open.

Formatting, strict Clippy for the affected crates, and 78 focused tests
passed. The tests covered memory-triggered release during admission and
resize, protection for active mappers, constrained-memory scheduling,
and exact scientific output verification.
[Paired index retention measurements](../../bench/baselines/2026-12-01-index-idle-pressure-macos-arm64.json)

## Replay index retention on the pinned 200-library cohort

The current debug build ran strict preprocessing and quantification in
a fresh project. The run used eight CPU slots, four workers, and two
threads per job. The 400 FASTQ payloads, reference archives, and sample sheet
passed the pinned dataset digest checks before registration.

All 200 libraries completed in 279.481 seconds with one index load, 800
FASTQ decode passes, and 92,963 SQL statements. The previous local debug
trials took 297.285 and 288.381 seconds and loaded the index 67 and 140
times. The current run used a different binary while other work ran on the
host. The result qualifies index retention at this cohort size. The paired
release-profile workflow measures the six commands from download through
strict export. [Paired workflow replay](WP6.md#compare-both-download-to-export-workflows-in-release-builds)

Independent hashes matched the earlier full workflow for all 200 abundance
files and all 400 trimmed FASTQs. Across the 400 requests, the dependency
lock fingerprint changed and quantification recorded Kallistors 0.6.3
instead of 0.6.2. Every other request field matched.
[Measured counters and request comparison](../../bench/baselines/2026-12-01-index-retention-200-macos-arm64.json)

## Compare preprocessing threads and batch size on 200 libraries

The optimized Apple M5 replays restored the same sealed downloads and
reference before each timed strict preprocessing and quantification run.
All runs used eight CPU slots and two mapping threads. The thread comparison
used two pairs in reverse order. A third pair kept two preprocessing threads
and tested a 512 KiB limit in place of 256 KiB. Both used the same 2,048-record
limit.

| Comparison | Wall time | Process CPU | Peak RSS |
| --- | ---: | ---: | ---: |
| Two to one preprocessing thread, medians | 43.27 → 42.67 s | 76.88 → 94.30 s | 322.1 → 556.0 MiB |
| 256 to 512 KiB batch limit, one pair | 36.86 → 48.43 s | 79.92 → 78.43 s | 391.9 → 457.5 MiB |

The thread trials traded wall time across the pairs and one thread used
23% more CPU. The 512 KiB trial took longer and used more memory than its
control. The replays support retaining two preprocessing threads on this
fixture and the 256 KiB limit in code. Host load varied over the trials.

All six runs matched 400 scientific requests, 400 trimmed FASTQs, and 200
abundance files. At two preprocessing threads, all 200 QC reports matched
as well. The one-thread reports matched after normalizing the recorded
thread count. Each run opened 800 FASTQ decoders and made zero private
copies. These stage-only measurements preceded the paired full workflow
qualification. [Full workflow qualification](WP6.md#qualify-buffered-workflows-on-both-pinned-cohorts)
[Release preprocessing measurements](../../bench/baselines/2026-12-01-preprocessing-batch-200-macos-arm64.json)

## Profile resource release on the 200-library replay

A separate optimized Apple M5 profile sampled 26 seconds of strict
preprocessing and quantification. The scheduler main thread waited for
worker notifications in 4,320 of 4,449 samples. Worker stacks included
compressed output writes, waits for the resource catalog lock, and
directory syncs during reservation release.

The candidate released the pool lock after deleting the catalog row and
unlinking its owner file. It still synced the owner directory before
returning. Two unprofiled pairs used the same sealed inputs and reversed
execution order. All trials used eight CPU slots, two preprocessing
threads, and two mapping threads.

| Median across trials | Control | Earlier unlock |
| --- | ---: | ---: |
| Wall time | 40.14 s | 46.53 s |
| Process CPU | 80.80 s | 79.68 s |
| Peak RSS | 327.5 MiB | 302.1 MiB |

Both candidate trials took longer than their own controls, so the change
was discarded. Across all four runs, 400 requests, 400 trimmed FASTQs,
200 abundance files, and 200 QC reports matched. The resource pool returned
to zero reservations after each run. Each trial opened 800 FASTQ decoders
and made zero private copies.
[Resource release measurements](../../bench/baselines/2026-12-01-quant-reservation-unlock-macos-arm64.json)

## Buffer compressed preprocessing output

The engine reserves a 64 KiB buffer per mate for compressed output. Each
flush writes through the existing disk allowance. The last flush completes
before staged output is installed, and a failed flush returns its error.

Two paired release trials on the pinned 200 libraries used eight CPU slots,
two preprocessing threads, and two mapping threads on Apple M5. The pairs
reversed execution order and used Kallistors 0.6.3 in both builds.

| Median across trials | Control | Buffered writes |
| --- | ---: | ---: |
| Wall time | 46.50 s | 42.27 s |
| Process CPU | 78.21 s | 76.38 s |
| Cumulative fasterp time | 91.07 s | 73.60 s |
| Peak RSS | 332.9 MiB | 364.0 MiB |

Both pairs finished sooner with buffering. All 400 requests, 400 trimmed
FASTQs, 200 abundance files, and 200 QC reports matched in all four trials.
Each run opened 800 FASTQ decoders and made zero private copies.

The build with Kallistors 0.6.4 matched the five reference payloads and all
800 checked preprocessing and quantification payloads. Its 200 sample
manifests reported one successful index load in one in-process group. The
400 requests recorded the new lock fingerprint and quantification recorded
0.6.4. DE, correlation, and strict TSV export completed with the new build.
Formatting, strict Clippy for ingest and the CLI, and 95 focused tests passed.
[Paired buffer measurements and upgrade replay](../../bench/baselines/2026-12-01-preprocessing-output-buffer-macos-arm64.json)

## Check HFS+ write generations during archive staging

The macOS descriptor attribute `ATTR_CMN_GEN_COUNT` caught all eight completed
same-size HFS+ rewrites even though the inode, length, mode, flags, link count,
and timestamps stayed equal. It returned zero with writable mappings active.
A vnode watch reported no write event when bytes changed through a live
mapping. In 13 clean HFS+ trials, the generation increased by the number of
staging writes and stayed equal across the directory rename. Eight extra
writes during staging were visible in the final count. The APFS control
also observed the count changes.
[Apple HFS+ attribute implementation](https://github.com/apple-oss-distributions/hfs/blob/d1bac2f062e6e9c0dfcce302d9aacb10173d0eea/core/hfs_vnops.c#L1158)

In all 12 concurrent HFS+ trials, a reader saw the first changed byte of a
64 MiB in-place rewrite while both the file observation and write generation
still matched the original. The counter advanced after the write completed.
That interval prevents RNAA from relying on the counter to authenticate the
installed archive. The final SHA-256 pass remains in place. Darwin's kernel
also gates file leases behind a private entitlement, which accounts for the
earlier `EPERM` on both filesystems.
[Apple HFS+ write implementation](https://github.com/apple-oss-distributions/hfs/blob/d1bac2f062e6e9c0dfcce302d9aacb10173d0eea/core/hfs_readwrite.c#L635) ·
[Darwin lease implementation](https://github.com/apple-oss-distributions/xnu/blob/f6217f891ac0bb64f3d375211650a4c1ff8ca1ea/bsd/vfs/vfs_subr.c#L12734) ·
[Staging and concurrent-write measurements](../../bench/baselines/2026-12-02-archive-write-generation-macos-arm64.json)

## Verify installed HFS+ archives against the private transfer

Fresh archive transfers on APFS can retain the unlinked file that received
the hashed HTTP bytes. When the destination is HFS+, RNAA can now compare
the installed archive byte for byte with that file after the source check
and before committing the generation. The comparison reads both files
with bounded buffers and checks the installed descriptor and path. It does
not use the HFS+ timestamps to infer matching content. When the private
transfer is unavailable, RNAA checks the installed SHA-256.

Seven paired release downloads used pinned SRR1574235. Five pairs used a
289.3 MB opaque fixture made by repeating those bytes. Both cases used one
CPU and 256 MiB on an Apple M5. All 64 downloads, including controls,
matched the independent payload SHA-256, publisher MD5, request, permissions
and committed state.

| Cache / generation | Input | SHA-256 passes | Median time before → after |
| --- | --- | --- | ---: |
| APFS / HFS+ | 28.9 MB | 2 → 1 | 0.755 → 0.727 s |
| APFS / HFS+ | 289.3 MB | 2 → 1 | 2.164 → 2.084 s |
| HFS+ / HFS+ | 28.9 MB | 2 → 2 | 0.657 → 0.657 s |
| APFS / APFS | 28.9 MB | 1 → 1 | 0.336 → 0.333 s |

The last two rows use the repeated controls. The initial three HFS+ control
pairs measured a slowdown that did not reproduce across nine further pairs.
The standalone optimized comparison was faster at 28.9 MB and 512 MiB with
private sources on either filesystem. Providing such a source for an HFS+
transfer cache still needs a measured approach that avoids an extra copy.

The HFS+ publication regression rejected a same-size rewrite after the
source check and preserved the old head. All 11 focused storage tests and
16 download tests passed, along with formatting and strict Clippy for
storage and ingest.
[Verification and complete download measurements](../../bench/baselines/2026-12-02-archive-private-reference-macos-arm64.json)

## Measure retained bytes and a write barrier on HFS+

A standalone probe wrote and synced an HFS+ transfer, copied it to an
HFS+ payload, and authenticated the installed file. It compared rehashing
against keeping the transferred bytes in RAM or writing an extra unlinked
APFS file. All three methods rejected a same-size rewrite. The larger
fixture repeated the pinned archive bytes ten times.

| Proof | 28.9 MB median | 289.3 MB median | Peak RSS at 289.3 MB |
| --- | ---: | ---: | ---: |
| Rehash the installed file | 96.8 ms | 1,110.1 ms | 2.1 MB |
| Retain the transfer in memory | 89.8 ms | 1,130.5 ms | 291.4 MB |
| Write a private APFS mirror | 102.6 ms | 1,166.6 ms | 2.1 MB |

The probe omitted HTTP and publication admission. Both reference-retention
methods took longer on the larger fixture. The HFS+ transfer path keeps its
current SHA-256 verification.

A separate probe observed changed bytes with the old write-generation
counter in 16 concurrent 64 MiB rewrites. A zero-byte `F_PREALLOCATE`
call through an independently opened writable descriptor returned after
the write generation had advanced in all 16 cases. It allocated no blocks.
Quiet calls preserved size, inode, block count, mode, ctime, and write
generation. The counter still returned zero while a writable mapping was
active. Apple's HFS+ implementation takes the exclusive truncate lock for
this allocation request. These probes establish the observed write barrier.
They leave transfer and staged-copy verification across the entire
publication sequence unqualified.
[Apple HFS+ allocation implementation](https://github.com/apple-oss-distributions/hfs/blob/d1bac2f062e6e9c0dfcce302d9aacb10173d0eea/core/hfs_readwrite.c#L4395) ·
[Retained bytes and barrier measurements](../../bench/baselines/2026-12-02-hfs-archive-retention-and-write-barrier.json)

## Exercise a write-generation proof across HFS+ staging

An optimized standalone probe wrote irregular chunks to a new HFS+
transfer file while computing SHA-256. It checked the count of successful
writes after a zero-byte preallocation call, copied from the original
descriptor, and checked the source again. It used the corresponding write
count and barrier on the installed file after the staging directory was
renamed. The probe kept only the existing two files.

| Input | Alternating pairs | Installed SHA-256 | Write-generation proof |
| --- | ---: | ---: | ---: |
| 28.9 MB | 9 | 112.5 ms | 100.9 ms |
| 289.3 MB | 6 | 1,116.2 ms | 1,007.2 ms |

All accepted files matched an independent SHA-256 read. The proof rejected
42 mutations across seven cases, including source rewrites before and
during copying, a same-size destination rewrite and restoration of the
original byte, truncation, a live writable mapping, and replacement with
an identical file. Six source rewrites after copying left the installed
files exact and the proof accepted them. In eight additional probes,
turning on HFS+ compression changed the logical data and advanced the
generation. The hole-punch operation returned `ENOTTY` on the tested
volume and preserved the first byte.

Three Apple HFS+ source revisions take the exclusive truncate lock before
the physical-length check in the allocation operation. The stopwatch
covered the local transfer and staging sequence. The CLI qualification below
exercises the same proof across the HTTP and publication lifecycle.
[Apple HFS+ allocation source](https://github.com/apple-oss-distributions/hfs/blob/hfs-715.120.4/core/hfs_readwrite.c#L4395) ·
[Staging and mutation measurements](../../bench/baselines/2026-12-02-hfs-archive-staged-write-proof.json)

## Qualify journaled HFS+ archive verification in the download CLI

Fresh HFS+-to-HFS+ archive downloads use the original transfer descriptor
to copy authenticated bytes into staging. The writer barrier and
generation count account for the writes at HTTP checkpoints and through the
copy. Before committing, RNAA checks the installed file's identity and write
count after verifying the selected source. The proof uses the existing
descriptor quota and reserves the full write allowance for the copy. A
resumed prefix, a stale or unavailable proof, or a mismatch in the write
count leaves the installed-file SHA-256 check in effect.

The paired CLI trials used a loopback origin, fresh projects, and a journaled
HFS+ disk image. The larger input repeated the archive ten times for
download-only timing. Each run made one GET, verified the publisher MD5,
and committed the same request and independently verified archive SHA-256.

| Bytes | Cache to generation | Pairs | Baseline median | Candidate median | SHA-256 passes |
| ---: | --- | ---: | ---: | ---: | --- |
| 28,928,362 | HFS+ to HFS+ | 9 | 0.767 s | 0.674 s | 2 to 1 |
| 289,283,620 | HFS+ to HFS+ | 7 | 2.656 s | 2.505 s | 2 to 1 |
| 28,928,362 | APFS to HFS+ | 11 | 0.667 s | 0.659 s | 1 |
| 28,928,362 | APFS to APFS | 11 | 0.387 s | 0.393 s | 1 |

The APFS rows use the repeated controls. The measurements retain the initial
controls and each trial's counters and peak RSS. The same-size rewrite test
rejected changed bytes after the source-currency callback and preserved the
previous head. Restoring the original bytes triggered SHA-256 verification
and allowed publication. The HTTP restart test resumed the durable prefix
and completed without a fresh write proof. The focused publication, HTTP,
copy, and download tests passed on HFS+. Format and strict Clippy checks also
passed for the affected code.
[Paired CLI measurements](../../bench/baselines/2026-12-02-hfs-archive-cli-qualification.json)
