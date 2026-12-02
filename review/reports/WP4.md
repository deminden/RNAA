# Phase 4 — structure

The committed scientific output digests serve as the regression check for
this phase.

| WP | Status |
| --- | --- |
| 4.1 context instead of ten arguments | done. The allowance target is met (36 to zero). `ProjectCtx` carries project paths, catalog and effective settings. `StageCtx` adds the resource pool and owning fence for DE, correlation, shared quantification and publication, preprocessing publication, and export. Production scientific library APIs accept a typed fence and work without a database. |
| 4.2 collapse wrapper families | done. The named operations have one fenced entry point each. TSV and HDF5 selection share one row-source interface, model design uses one owned contract, and residualization and header reading consume typed input plans. |
| 4.3 one stage lifecycle | done. Normalization, DE, correlation, quantification, preprocessing and references use the shared runner. Sealing, final fencing and the catalog transaction use a common publication method. Fresh and shared correlation each check current settings at execution. CLI production functions are at most 120 lines. |
| 4.4 typed manifests and artifact kinds | done. Stage manifest writers, artifact outputs and lease stages are typed. Shared publication, export and report use typed provenance fields. |
| 4.5 stop rewriting the user's configuration | done. Commands use the file and invocation overrides, record the effective settings in the catalog, and use a machine-owned reference lock. `rnaa run` uses the parser's correlation defaults. |
| 4.6 crate boundaries | done. `rnaa-storage` owns the catalog, generations, shared store, leases and resource reservations. `rnaa-analysis` runs and benchmarks in memory. `rnaa-ingest` owns acquisition, read processing and reference preparation. Workspace lints apply to every crate, and safe libraries forbid unsafe code. |
| 4.7 legacy inventory | The inventory records the removed conversion paths. Earlier stores keep their original import receipts. See `docs/adr/legacy-inventory.md`. |

DE and correlation now acquire and retain the store through one producer
claim. Both use the admitted publication handle to prepare optional views,
verify a foreign source after sealing, and register local views in the catalog
transaction. View ownership is finalized after the transaction commits.
The DE copy allowance travels with the foreign source and drops before final
admission. This pass removed 13 Rust lines. All 27 focused tests passed,
including rollback, historical and shared reuse, and exact scientific output
identity. Strict Clippy passed for the CLI and storage packages.

Shared DE and correlation now validate producer metadata and HDF5 headers
under one combined reservation. The sealed file inventory sizes the header
allowance. Reopening the source rechecks that inventory before validation,
and the header checks reuse the dimensions and sample order from the
validated documents. This removes one source reopen per eligible candidate
and 49 Rust lines. All 27 focused tests passed, including invalid-source
fallback, publication rollback, and exact scientific output identity.
Formatting and strict CLI Clippy passed.

Three paired APFS debug runs on `matrix-ci` adopted the same producer.
Both builds recorded identical scientific requests and matched all five DE
and three correlation HDF5 digests. DE used 1,550 SQLite statements, down
from 1,587. Correlation used 1,457–1,458, down from 1,494. Hash counts and
bytes matched. Median command time was 636 to 674 ms for DE and 790 to
776 ms for correlation. [Paired reuse measurements](../../bench/baselines/2026-11-23-shared-analysis-inspection.json)

Export validates the registered artifact kind and requires native HDF5 for
numerical payloads. The TSV reader still serves current sample, module, and
enrichment tables. Declared external abundances still enter analysis through
their TSV contract. Frozen export rejects TSV-era numerical payloads with
`InvalidInput` before preparing an export directory.

Export selection, admission sizing and projection writing share the native
format mapping in `analysis_tables`. Survey and strict export require the
canonical `vst.h5` from DE. The export selection fixture now checks the retired
VST payload and its native replacement. This removed seven Rust lines.
Forty-four focused tests passed, including TSV, CSV, AnnData, survey, explicit
external matrix input, and exact scientific output identity. Formatting and
strict Clippy passed for the affected packages.

[ADR 0032](../../docs/adr/0032-native-export-formats.md)

Shared correlation uses typed selected-matrix registration for copying and
inspection. A sealed selection with a missing or incorrect registration
causes a fresh calculation. Both cases reproduced the numerical digests and
preserved the original shared source. Removing that compatibility code and
the redundant export branches cut 68 Rust lines. All 52 focused tests passed,
including exact scientific output identity, along with formatting and
strict Clippy.

The standalone quantification command and the full pipeline now share QC
refresh, count reconciliation, and the second reconciliation that follows
restoration from trash. Standalone quantification stages planned
dependencies directly. The pipeline restores local inputs and leaves
downloads to its scheduler, subject to `--no-download`. The commands
borrow the effective configuration from their caller through final cleanup.
Recovery and scheduler tests passed, including preservation of earlier
counts on failure and exact scientific output identity.

DE and transcript import read the named abundance artifact from the frozen
request directly. Planning keeps the transcript and identifier bounds, and
the fitting reservation covers execution, request freezing, and final input
verification. This removes the original-only abundance resolver and the
unused per-input plan records. Native matrix, abundance, DE table, and sparse
edge readers share one contiguous HDF5 dataset validator. Lease and cleanup
workers share the existing clock and receipt digest implementations.

This batch removed 405 Rust lines. The 254 focused tests passed, including
scientific concordance, exact output digests, HDF5 fixtures, reuse, lease
recovery, and retirement. Formatting, strict Clippy for the affected crates,
and the production function-length audit passed.

Native matrix, DE table and abundance readers share bounded reads of UTF-8
offsets and bytes from pinned files. Matrix export measures label widths
before decoding, and abundance reads identifiers in batches alongside the
numerical columns. Matrix and DE table writers share the offset and byte
encoder. The change removed 15 Rust lines. All 35 format tests and 23 CLI
integration tests passed, including exact scientific output identity.

DE fitting reads abundance and annotation from the frozen request witnesses.
Native and shared publication derive their manifest checksums from the same
witnesses. Request sizing and capture select the abundance and its declaration
together. A stray TSV beside native counts cannot change that selection.
Standalone DE callers supply explicit input witnesses as well.

Three paired APFS debug trials on `matrix-ci` reproduced six table and matrix
digests and every recorded input checksum. Both builds performed 53 whole-file
digests and hashed 1,057,443 HDF5 bytes. Total SHA-256 bytes rose from
8,427,299 to 8,431,562. Median runtime was 0.97 seconds before and 0.99 after.
The change removed 29 Rust lines. All 44 focused tests passed, including the
airway and GTEx R comparisons, exact output identity, shared DE reuse, and
strict export. Formatting and strict Clippy passed.

Correlation selection, adjustment, and model preparation use the matrix
artifact stored in their plans. Removing the original-only matrix adapter
also removes unused reservation builders and duplicate reader checks. Native
HDF5 reads and the storage cache compare file identity through the same
implementation. Model tests match typed input-change and capacity errors.

This batch removed another 246 Rust lines. All 137 focused tests passed,
including exact scientific outputs, shared correlation reuse, and index
digest reuse after restart. Formatting, strict Clippy for the affected crates,
and the production function-length audit passed.

RNAA 0.4 removed the six retired run-level DE and correlation labels from
the Rust state model, legacy receipt output from `status`, and the DDL for
retired development representation writers. The catalog preserves the 0.3.1
receipts and rejects old writer labels. The reserved migration IDs still
identify their positions in the project history. This batch removed 92 Rust
lines and 57 SQL lines. All 51 focused tests passed, including read-only
catalog inspection, old-writer rejection, hold recovery, cross-project reuse,
input retention, and scientific output identity. Strict CLI Clippy passed.
[ADR 0029](../../docs/adr/0029-retire-obsolete-catalog-writers.md)

Worker recovery uses the lease-deadline index to select expired attempts.
It rechecks the current attempt in a transaction after taking its writer
lock. One recovery event identifies the stage and attempt. The scan and
reset of running states from before the lease catalog are retired, along
with three fixtures that simulated interruption without an attempt. The
remaining crash tests use recorded jobs and injected lease deadlines.

Across three paired APFS debug `status --json` runs, a synthetic catalog
with 128 unexpired download attempts used 1,461 SQLite statements, down
from 1,851. The six-library `micro-ci` catalog with no pending attempts
used 181, down from 187. Median runtime for the unexpired catalog was
about 280 ms in both builds. Status fields for runs, progress, and selected
generations matched, and all 128 attempts kept their original deadlines.
This batch removed 291 Rust lines. All 35 focused tests passed, including
crash recovery, fencing, and exact scientific output identity. Formatting
and strict Clippy passed.

Text and JSON status render a shared set of project, cohort, progress, and
storage observations. Active-run eligibility comes from one catalog query,
and four project and QC counts share a scalar query. Quantification and live
progress use their current run lists for QC counts. On an Apple M5 with
preprocessing enabled, SQL statements per invocation fell from 82 to 72 for
an empty project, from 2,386 to 2,121 for 128 runs, and from 9,298 to 8,265 for
512 runs in both formats. Both debug sweeps reproduced all six output digests.
All 37 focused tests passed, including live-worker status, unresolved cohorts,
QC eligibility, and scientific output identity. Strict CLI Clippy passed.
[Status counters and output digests](../../bench/baselines/2026-11-23-status-catalog-reads.json)

Download reconciliation now selects runs with registered FASTQ or SRA
payloads in one catalog query. Each selected run still checks its state and
registrations under writer exclusion. Implicit QC maintenance skips a run
when its recorded decision matches the current policy and requires no report
evidence. Missing decisions, changed policies, and registered reports still
go through the full check. Explicit QC reevaluation uses the per-run checks
for its evaluated and busy counts. The new integration test covers newly
registered FASTQ, SRA, and QC evidence, stable decision identity, and a policy
change. All 67 focused tests passed, including scientific output identity.
Formatting and strict Clippy passed for the affected packages.

Three paired debug runs on APFS printed identical JSON for each warm
catalog. With 5,000 resolved runs and preprocessing disabled, `status`
went from 105,073 to 75 SQLite statements and 12.75 to 0.58 seconds median.
With preprocessing enabled and no registered reports, the 512-run case
went from 11,849 to 76 statements and 1.39 seconds to 83 ms. At 200 runs
with preprocessing disabled, statements fell from 4,273 to 75 and the
median went from 545 to 29 ms. These fixtures measure runs without local
read or report registrations. This batch adds 137 Rust lines including the
regression test. [Status maintenance measurements](../../bench/baselines/2026-11-23-status-maintenance.json)

Publication and historical selection now scope unsealed registration reads
to the current run or project outputs, using only paths and kinds. Matching
paths are removed in batches within the publication transaction. The
two paired debug trials saved 12 SQL statements per `matrix-ci` DE command
and 24 per `micro-ci` quantification command. All five DE payload and six
abundance digests matched across builds. A cleanup fixture also waits for
maintenance access before asserting the trash receipt. All 127 focused tests
passed, including generation recovery, retention, and scientific output
identity. Formatting and strict Clippy passed for storage and the CLI.
[Counter trials and output digests](../../bench/baselines/2026-11-23-registry-retirement.json)

Analysis and ingest share the budget for local view fallbacks, distinct
shared blobs, and per-path owners. The disk check covers both destinations
simultaneously, including when one promise covers their common ancestor.
Analysis takes one project pin and all digest locks before writing owners
or replacing outputs. Cancellation while waiting for a blob lock leaves
the batch unwritten. Equal payloads retain separate owners.

In three paired APFS debug trials on `matrix-ci`, median SQLite opens fell
from 250 to 242 for DE and from 224 to 220 for top-k correlation. Median
statement preparations fell from 1,465 to 1,457 and from 1,233 to 1,229,
respectively. Median runtime rose from 1.35 to 1.40 seconds for DE and from
3.35 to 3.37 seconds for correlation. All nine registered table and matrix
digests matched across builds. Each run finalized its shared owners and
released its reservations. All 55 focused tests passed, as did formatting
and strict Clippy for the affected crates.

The DE writer and both report paths share typed cohort diagnostics,
including sample similarity, metadata associations and sex-marker evidence.
The writer builds those records directly. Sealed project reports read the
diagnostics, engine versions and reference release through typed projections,
without retaining the rest of the manifest parameter tree.
The debug 12- and 96-sample comparisons reproduced the complete cohort
diagnostics and the Markdown report after normalising generated IDs. The
portable report, native report, public yeast and scientific output identity
tests passed, along with formatting and strict Clippy.
[Diagnostic and report digests](../../bench/baselines/2026-11-23-de-qc-schema.json)

Replacing the retired codec writer and maintenance commands initially removed
1,683 Rust lines. The 0.4 format epoch also removes the remaining startup
recovery for those unreleased writers. Project opening leaves scratch files and
journals in place. Storage accounting and scientific-input refusal still apply.
[ADR 0027](../../docs/adr/0027-retire-codec-scratch-recovery.md)

Removing startup recovery and its obsolete fixtures dropped another 540 Rust
lines. The two focused storage tests passed, including typed refusal of direct
and aliased scratch paths. The CLI pipeline reproduced its committed scientific
output digests.

Quantification reuse, analysis, and export share one reconciliation path for
the native payload, scientific request, current inputs, and retention receipts.
DE and correlation now pass one work context into native execution, shared
lookup and copying, and final publication admission. Gene selection,
adjustment, modules, and annotation use the same pool and fence as the rest
of their owning correlation job. Pre-admission helpers use the project-only
context. The context changes add 10 Rust lines overall. All 14 focused tests
passed, covering selection and adjustment waits, failures during final
publication, shared-result reuse, strict export, and scientific output identity.
The syntax-tree audit found no production functions longer than 120 lines.

The CLI uses the same resource-owner constructor for DE, correlation,
quantification, preprocessing, and export. Quantification shares its stage
context across shared-result lookup, copying, and publication admission.
Preprocessing passes its publication context after native execution. Export
uses the context for admission and binds it to the bounded catalog during
writing and current-request checks. This batch removed 13 Rust lines. All 11
focused tests passed, covering quantification admission, shared-result reuse
and rollback, preprocessing resource limits, frozen survey exports,
current-request checks, and scientific output identity.

Shared-result reads, copies, and resumption now require the caller's fence.
One verifier checks the source scientific request, sealed generation, and
recorded provenance at resumption and final publication. Quantification also
passes its fence when suspending a source to replan a growing publication
claim. Removing the seven wrappers and duplicated verification reduced the
workspace by 32 Rust lines. All 40 focused tests passed across source
verification, cancellation, shared publication, and scientific output identity.
[Rust API migration](../../docs/adr/0028-shared-result-cancellation.md)
Preprocessing uses one native entry point with optional resource admission.
Its reuse check matches the ordered current input paths and types to recorded
witnesses, then verifies the expected input and output digests through the
caller's fence. The CLI uses that fence for selected generation validation and
output registration. The cached fixture covers cancellation as well as changed
inputs and corrupt outputs. All 40 focused tests passed, including retained
inputs, recovery, QC, and scientific output identity. This batch adds 36 Rust
lines, including the cancellation assertion. [Rust API migration](../../docs/adr/0009-fastq-cancellation-fence.md)
Download transfers use the admitted generation path, and native HDF5 reads use
the pinned file descriptor. The unused standalone download and matrix
archive APIs, copied HDF5 input path, and retired maintenance adapters were
removed. Storage status and download admission share the active storage roots
and size-limit parser. This pass removed 518 physical Rust lines. Twelve
HDF5 tests and six CLI scenarios passed, including scientific output identity,
download rollback, and quantification reuse after input pruning.

CLI dispatch now opens the project and sets up tracing once. Download,
quantification, and the pipeline acquire generation pins at the worker level.
Export and survey share one argument definition and use an ordered validation
level to select the required checks. Together these changes removed 50
physical Rust lines. Before and after builds produced identical help and
diagnostics for all 32 flag combinations on an empty project. Custom and
default log destinations also matched. All 35 focused integration tests,
including the committed scientific output digests, passed. Formatting and
strict Clippy passed for the CLI crate.

Input kinds, artifact kinds, run states, and project stage states now
declare their catalog spellings in one place per enum. A before-and-after
probe enumerated all 68 values and matched the displayed labels, parsed
values, and serialized JSON, as well as the errors for four unknown labels.
This change and the CLI fixture cleanup removed 289 physical Rust lines.
All 34 focused tests passed, including exact scientific output identity.
Formatting and strict Clippy passed for the affected crates.

Publication and test fixtures now share one constructor for local artifact
records. Registry lookup, historical reuse, and producer lookup share the
committed artifact query. Publication, reuse, and retained views compare
the registered path, digest algorithm, digest, and byte count against the
sealed witness through one method. Existing ownership and output-role
checks still apply. This removed 215 physical Rust lines.
All 126 focused tests passed, covering exact scientific outputs, historical
reuse, retained views and read pruning, and publication rollback. Formatting
and strict Clippy passed for the affected crates.

After the crate split, `rnaa-stages` contained 9,377 production physical Rust
lines, compared with 23,642 at `eefa547`, a 60.3% reduction. The counts include
comments and blank lines in source modules and exclude test-only items and
modules. The reduction includes code moved into `rnaa-ingest` and
`rnaa-analysis`.

Generation cleanup reads committed seals and artifact registrations in one
catalog scan. Lineage reporting, cleanup, and FASTQ retention use the input
and dependency records already decoded from those seals, removing three
wrappers and 24 net Rust lines. Both cleanup previews returned identical JSON
on the same nine-generation `micro-ci` project. SQLite statements fell from
70 to 61 for committed generations and from 182 to 173 for unpublished
cleanup. All 58 focused tests passed, including recovery after a killed
worker, retained input proofs, and exact scientific output identity.
Formatting and strict Clippy passed for the affected crates.
[Cleanup measurements](../../bench/baselines/2026-11-21-cleanup-lineage-scan.json)

Resolver, download, reference, storage, quantification, DE, and correlation
sections now use one Rust default for both construction and deserialization.
Required project settings keep their validation. Omitting the whole QC gate
uses its configured defaults. Inside an explicit gate, omitted thresholds
remain unset. The default and partial TOML fixtures emitted by `rnaa init`
matched the previous build byte for byte. All 12 configuration tests passed,
along with formatting and strict Clippy for the affected crates. This pass
and the status consolidation removed 155 physical Rust lines.

DE and correlation share the resource admission step that acquires source
metadata and work in one bundle. Each caller retains its hold through
metadata validation, header inspection, copying, or publication. They also
share the producer receipt writer while retaining their own receipt paths
and artifact kinds. The download and preprocessing progress checks reuse
the same quantification-state predicate as eligibility.

Together with the shared crash fixture in WP5, these changes removed
200 physical Rust lines. Across the five audited source trees, normalized
lines in repeated six-line windows fell from 4,275 of 84,493 to
4,164 of 84,324. The 33 focused tests passed, including exact scientific
output identity, along with formatting and strict Clippy for the affected
crates. The workspace size target remains open.

The resource pool now uses one retry loop for single and bundled
reservations. Conditional waits still return refusals of the resource
types the caller declines to wait for. Bundled waits invoke capacity
relief after the transaction ends and preserve cancellation at the
deadline or immediately after admission.

Fresh publication and retained views use the same table of shareable
artifact kinds. Producer-specific completeness checks and retained
ownership checks still govern publication. Retained inspection checks
duplicate registrations without allocating a new list per payload.
The two changes removed 22 physical Rust lines. All 70 focused tests
passed, including cancellation, retained-view ownership, and exact
macOS pipeline output identity. Workspace formatting also passed.

Shared DE and correlation reuse now use one routine to validate the producer
manifest and request descriptor against the authenticated generation head.
Both stages release the source before waiting for metadata or header
capacity, then reopen it under the combined allowance. Each stage still
validates its own scientific settings and output headers. The common receipt
writer records producer timestamps before assigning the consumer identity.
Analysis request relocation, input verification, matching, sealing, and
descriptor writing now each take an explicit fence through one entry point.
These changes removed 22 physical Rust lines. Nineteen CLI scenarios passed
during consolidation. The final version passed 27 analysis request unit
tests and six CLI scenarios, including exact scientific output identity,
along with formatting and strict Clippy.

The follow-up keeps one DE runner entry point with explicit abundance sources
and removes two unused module workflow wrappers (4.2). It also derives the
correlation defaults for `rnaa run` from the same clap argument definitions
used by `rnaa corr` (4.5).

Import, module and selection removed seven public forwarding wrappers. TSV
and HDF5 selection now share ranking, validation and publication through one
row-source trait. Each format retains its original row witness and is verified
before the selected matrix is published. Prepared and recorded models use
`DesignContract`. The request encoder preserves the flat `columns` field
and field order used by request digests. Current-design checks compare the
scientific fields after validating the current metadata schema.
All 155 focused tests passed, including the pinned R comparisons, scientific
output digests, shared-result reuse and current-export validation. Formatting
and strict Clippy on the affected crates passed.

Residualization and export now use `preflight_model_inputs` and
`prepare_residualization`. External header readers use
`CorrelationHeaderPlan::samples` with the caller's byte allowance.

Correlation execution now uses one concrete correlator and returns typed
outputs at every call site. Correlation request reconstruction has one
fenced entry point with an optional exact byte allowance. Current export
passes the owning fence through DE and correlation reconstruction and input
verification. DE reconstruction supplies the filtered metadata byte allowance
to the same request builder used by analysis. Shared blob ownership now
represents project artifacts directly. The catalog still checks the authority
and digest columns during reservation, finalization and reconciliation.

The analysis runner owns the lease, job-check session and cancellation fence.
It handles completed or reused work during preparation and runs execution
before publication for fresh results. Normalize and DE moved first, followed
by correlation. Their reservation scopes and catalog transaction checks stay
in the original phases. The final change passed 88 focused tests, including
job ownership, resource admission, shared correlation reuse, current exports,
pinned R comparisons and scientific output identity. Formatting and strict
Clippy on the affected crates passed.

Quantification, preprocessing and reference preparation now also use the
runner. Scheduler-owned jobs retain the run lease and reference preparation
retains its subject lease and parent cancellation check. All six stages use
one sequence to seal the generation, check currency, register dependencies
and commit. The transaction still records failed QC outcomes for completed
preprocessing diagnostics. An AST span audit across `crates/rnaa/src`
found no production function longer than 120 lines. The final change passed
87 focused tests, covering scientific output identity, shared analysis
reuse, reference loss of currency, job ownership and resource admission.
Formatting and strict Clippy on the affected crates passed.

Download and extraction now use the same sealing and transaction sequence
as reference preparation, preprocessing, quantification, DE, and
correlation. The prepared artifact records supply the required output
paths, and sealing verifies their recorded digests. Preprocessing can
still publish its QC diagnostics with a narrower required output set.
The source and ownership checks retain their placement before sealing,
before commit, or inside the transaction. This removed 52 Rust lines.
All 84 focused tests passed, including scientific output identity, archive
recovery and reuse, QC diagnostics, cancellation, and rollback. Formatting
and strict Clippy passed for the affected crates.

DE and correlation now use the same verifier for reference selection, cohort
eligibility and scientific request settings. Fresh checks run immediately
before the shared sealing sequence. Quantification uses the source guard's
catalog validation once per transaction and retains the guard through
publication. Preprocessing and references validate inputs during publication
admission and check current settings at the commit boundary. The reference
build checks settings after it receives build capacity. All 75 focused tests
passed, covering shared reuse, cohort changes, resource waits and scientific
output identity. Strict Clippy and formatting passed. The CLI source-span
audit found zero production functions over 120 lines.

Correlation verifies the frozen request after shared-result discovery. The
shared path verifies under its existing copy reservation, expanded to cover
catalog and configuration verification. Fresh correlation decodes the frozen
request under a separate read reservation and releases the model and claim
before selection and adjustment. Both paths use the same execution verifier.
The producer-lock regression changes settings during the wait and confirms
both paths reject stale work before copying or admitting adjustment. All 15
focused tests passed, including scientific output identity, shared reuse
and correlation resource admission. Formatting and strict Clippy passed.

Pipeline commands preserve the exact bytes of `rnaa.toml`. Publication
compares the relevant file settings with what was read at command entry and
the catalog settings with the effective invocation. Tests cover one-off
overrides, subsequent invocations, mid-run settings edits and strict export.
The tiny end-to-end run matched the committed scientific output digests.
[ADR 0023](../../docs/adr/0023-user-owned-configuration.md)

The typed manifest writers retain schema version 1 and the existing field
names. Stage-specific structures serialize into the shared envelope used by
catalog and lineage readers. Extraction keeps its versioned envelope with
top-level request and artifact fields. Shared-result materialization updates
the local provenance fields and preserves the producer's other observations.
The download request test compares the typed request with the previous JSON
shape and checks digest equality. The final targeted runs passed 55 CLI
integration tests and 26 core and stage unit tests. The tiny pipeline matched
the committed scientific output digests.

Export and survey now write typed version 1 manifests, and survey consumes
sample identities and covariates through a typed projection of the recorded
design. Report reads typed provenance without a project catalog. The follow-up
passed 21 CLI and 17 unit tests for exports, surveys, reports, and scientific
output identity.

Model construction, contrast resolution, expansion bounds and DESeq2 fit and
result policies now run in `rnaa-analysis`. The formula and metadata tests moved
with the code. The pre-admission test that opens input files remains at the
stage boundary. The standalone kernel benchmark includes a 200-sample
in-memory design. The standalone dependency tree had no SQLite or catalog
dependency. All 24 analysis unit tests, 11 pinned R workflow comparisons,
and 18 targeted CLI tests passed, including the scientific output identity
fixture. [ADR 0024](../../docs/adr/0024-catalog-independent-model-fitting.md)

The project-backed ingest modules now build in `rnaa-ingest`, independent of
`rnaa-stages`. The CLI and benchmark setup use the new crate directly.
Validation passed 136 ingest unit tests, all 29 extraction cases across targeted
runs, 29 CLI integration tests and 27 analysis-request tests. The tiny pipeline
matched the committed scientific output digests. A smoke run of the moved
quantification example matched abundance digests across shared and independent
index loads with one and two workers.
[ADR 0025](../../docs/adr/0025-ingest-crate-boundary.md)

Gene selection, correlation p-values and degrees of freedom, module graph
construction, eigengene ranks, preranked enrichment and over-representation
now run in `rnaa-analysis`. Selection keeps caller-owned row handles, and
enrichment streams ranks to the stage writer in input order. File
authentication, external sorting and publication stay with the stage.
The scientific output digests and pinned R comparisons passed across the
34 analysis, 47 stage and 9 CLI tests selected for the change. The analysis
dependency tree has no SQLite dependency. The workspace package entries
in `Cargo.lock` changed as dependencies moved. Scientific request IDs that
incorporate its digest will change.

Catalog migrations, generation publication, shared storage, leases and
resource reservations now build in `rnaa-storage`. The CLI's read-only
catalog check uses the storage API, and its direct SQLite dependency is
limited to test fixtures. Sample planning and the correlation interface
live in `rnaa-stages`. Validation passed 231 storage tests, 15 stage tests,
22 CLI tests and 34 standalone analysis tests, including crash recovery,
read-only diagnostics and scientific output identity. The standalone
analysis benchmark and strict Clippy on the affected crates passed. Three
retained-view fixtures were corrected to test the read-only seal and the
identity of files excluded from migration.
[ADR 0026](../../docs/adr/0026-storage-crate-boundary.md)

Native quantification now enters through `QuantIndexGroup::quantify` with
typed reads, admission and cancellation. This removes one trait, an adapter
and two forwarding methods. The standalone index benchmark now hashes the
native HDF5 abundance payload. See [ADR 0004](../../docs/adr/0004-quantification-entry-point.md).

Module PCA moved unchanged from `rnaa-stages` into `rnaa-analysis`. The
existing stage re-exports it for callers. The pinned R module and PCA
reference tests and numerical output-identity test passed after the move.
The cohort QC functions have dedicated unit checks in the new crate.
Gene import now takes ordered, decoded transcript rows through the pure crate.
Reading and authenticating abundance files, matching transcript identifiers,
and pooling technical runs remain in `rnaa-stages`. Summation order, count
conversion, and offsets use the existing numerical code.

Correlation row preparation, exact and blocked tiles, and least-squares
projection now run in `rnaa-analysis` as well. Correlation takes a single
fallible constructor that checks shape and finiteness. `cargo bench -p
rnaa-analysis` exercises the in-memory kernels without opening a catalog or
project. The adjustment stage uses the pure projection after authenticating
its input and model.

The second adjustment estimator and the convenience runner are removed along
with about 215 lines of production wrappers and estimation code.
Tests use production preflight and adjustment with native and TSV inputs.
They cover pass-through values bit for bit, group-mean residuals, single-gene
input, cancellation, stale sources, duplicate genes and bounded publication.
Rust callers can migrate via [ADR 0005](../../docs/adr/0005-planned-adjustment-entry-point.md).

The quant scheduler again has a short iteration function. Cleanup and
extraction readiness are separate, and preprocessing, quantification and
archive dispatch consume the same catalog snapshot and remaining CPU budget
in the same order.

Quantification validation, copying, and final publication now use the same
reservation routine for the shared source and its consumer. The HTTP
request handles complete and partial ranges through separate validation
functions, and the body writer shares one checkpoint routine across
progress, failure, and completion. The Rust syntax-tree audit found zero
production CLI functions over 120 lines and 38 over that threshold
elsewhere under crate `src` directories. The audit includes signatures and
excludes test files and test-only items.

The 23 HTTP tests, four quantification publication unit tests, and 17 CLI
tests passed, including shared-result reuse, resource contention, interrupted
downloads, and scientific output identity. Formatting and strict Clippy
passed for the affected crates.

Shared payload publication separates producer inspection, a single
publication attempt, and final registration. A blocked attempt returns its
wait reason after dropping its temporary claims. The retry loop retains only
the control reservation while it waits. Reference preparation, download,
archive extraction, and preprocessing use this path. The public entry
point fell from 281 to 74 lines, and the longest function in the module is
111 lines. The workspace source-span count above 120 lines fell from 38
to 37. All six publication unit tests and 32 targeted CLI integration
tests passed, including the scientific output identity check. Formatting
and strict ingestion Clippy passed.

Archive extraction separates input freezing, tool probing, decoding and
output verification. The probe and decoder share the same execution
deadline. Decoder output keeps its reservation through FASTQ verification
and manifest creation. The extraction entry point fell from 267 to 98
lines, bringing the workspace count above 120 lines from 37 to 36.
All 29 extraction tests and five focused CLI tests passed, including
recovery, archive reuse, and scientific output identity. Formatting and
strict ingestion Clippy passed.

Download publication stages and authenticates files before writing the
manifest and committing the generation. Historical reuse checks the complete
file set before reattachment, and the worker joins each batch before
reporting failures. The three download entry points are now under 120 lines,
bringing the workspace count from 36 to 33. All 31 focused unit and CLI
tests passed, along with formatting and strict ingestion Clippy. The
3.2 MB APFS loopback download still measured one hash and one decode pass
with the expected payload and catalog digest.

Codec scratch cleanup checks the admitted snapshot and holds its namespace
lock while inspecting the journal. The record processor owns recovery and
the durable intent writes for trash, restore, and purge. Storage usage
separates directory traversal from per-path accounting and sums inode
totals without collecting a separate list of regular files. The two
entry points fell from 233 to 54 lines and from 186 to 41 lines. The
workspace audit now counts 31 functions over 120 lines. Eighteen storage
tests and two CLI tests passed, along with formatting and strict storage
Clippy.

Generation cleanup builds the committed graph before applying each catalog,
filesystem, and retention protection. Legacy import captures its project
evidence in a read-only transaction, indexes project sources by checksum,
and holds the project and acquired blob locks through publication. The
graph capture, project inspection, and import entry points fell from 228 to
10 lines, 261 to 47 lines, and 249 to 100 lines. The workspace audit now
counts 28 functions over 120 lines. All 30 focused storage tests and 17
CLI integration tests passed, along with formatting and strict storage Clippy.

Retained-view migration separates inspection admission, planning, and
per-file publication. Each planning pass hashes a generation's inventory
and registry once when it adds the first candidate and shares the
digests across that generation's candidates. Publication keeps the
intent, file replacement, and association commit in their durable order.
The entry point, planner, and executor fell from 132 to 109 lines, 207 to
57 lines, and 190 to 47 lines. The workspace audit counts 25 functions
over 120 lines. All 22 focused storage tests and seven CLI tests passed.
The new regression test forces an association commit failure and verifies
that retry commits the same receipt. Formatting and strict storage Clippy passed.

File cleanup plans live run groups and expired trash separately. It uses
the operation's outstanding members and deadline to decide purge eligibility
while building the report, eliminating the scan across eligible rows for
each receipt. Producer and consumer evidence have dedicated checks.
Unpublished cleanup keeps only the earlier receipt IDs across recovery
and verifies the stored tree before planning a purge. Payload inventory
keeps bounded traversal and output accounting in one pass and delegates
per-file inspection and protection. The audit now finds 21 functions over
120 lines. All 31 focused storage tests and 17 CLI tests passed, including
the scientific output identity fixture. Formatting and strict storage Clippy passed.

QC eligibility verifies the report and its producer, checks raw input
registrations against preprocessing provenance, and then evaluates the
decoded metrics against the configured thresholds. Nested failure counts
that overflow are invalid evidence. Sample-sheet publication freezes input
copies before merging and writing the three revision views. The workspace
audit now finds 18 production functions over 120 lines. Download reuse checks
that every requested file is listed among the verified, present artifacts.
This lets QC recovery fetch current reads when the selected download has a
valid seal and its reads have already been pruned. All 14 focused storage
tests and 26 CLI tests passed, including both QC recovery regressions and
the scientific output identity check. Formatting and strict storage and
ingest Clippy passed.

Shared-store copy publication separates prefix creation, installation, and
receipt cleanup. The durable transitions retain their inode, hardlink, and
catalog checks. Blob ownership uses dedicated checks for generation
registrations, retirement receipts, and the active artifact registry.
Subprocess and guardian supervision share RSS tracking and the bounded
retry for task information disappearing during exit. The guardian's
descriptor setup and private reply validation have separate functions.
The audit finds zero production storage functions over 120 lines and
14 elsewhere in crate sources. All 61 focused storage unit tests, 14 crash
and supervision tests, and 35 CLI tests passed on macOS. The CLI checks
included exact scientific output digests. Formatting and strict storage
Clippy passed.

Sample resolution compares typed run metadata for overlapping accessions
and reuses the same selection values in the event and the manifest. ENA
row parsing preserves empty positions in URL, checksum, and size lists.
The GTF builder captures attributes once per row and uses them for both the
admitted string accounting and the two annotation tables. Eleven production
functions remain over 120 lines. All 53 focused ingest unit tests and 21
CLI tests passed, including the exact scientific output check. Formatting
and strict ingest and storage Clippy passed.

FASTQ layout inspection separates source validation and mate pairing, reads
the gzip header directly, and compiles the lane markers once per group.
Native preprocessing writes the input digests captured and verified by its
FASTQ plan into the manifest. Extraction separates metadata admission from
extractor verification. Reference builds separate index execution, output
witnesses, and manifest writing while keeping staging owned until the full
build is verified. The audit finds zero ingest functions over 120 lines.
Seven production functions remain above that threshold across the crates.
All 46 focused ingest unit tests, four extraction integration tests, and
44 CLI tests passed, including the exact scientific output check. Formatting
and strict ingest Clippy passed.

Correlation separates input admission, table publication, output sizing,
and gene-set inspection. Oversized shapes now fail resource accounting
without wrapping estimates. The DE runner separates design preparation and
abundance import from fitting and publication. Sample planning groups runs
and checks their metadata without cloning the first run's metadata map.
Model-frame preparation and module connectivity ranking have separate
functions in the database-independent analysis crate. The audit finds zero
production functions over 120 lines in crate sources. All 19 focused analysis
tests, 75 stage tests, and 23 CLI tests passed, including the exact scientific
output check. Formatting and strict analysis and stage Clippy passed.

Project opening, shared ownership inspection, and hold import use the same
bounded migration-history check. The 0.4 cutoff accepts project migration
0022 and shared-store schema 2, both present in the 0.3.1 tag. Earlier
catalogs are refused before writable opening. Current catalogs open through
a read-only connection. The obsolete
run-progress upgrade lock was removed while existing receipts remain
readable. Rust line count fell by 156 in this slice. All 27 focused storage
tests and 19 CLI tests passed, including exact scientific output checks.
Formatting and strict storage Clippy passed.

On the same current, empty project, 15 alternating debug runs of `rnaa status`
each produced identical output. Median SQLite statements fell from 113 to
77 with four connections in both cases. Median wall times were 10.56 and
10.38 ms. [Catalog-open measurements](../../bench/baselines/2026-11-21-current-catalog-open.json)

The 0.4 format cutoff now retires the run metadata backfill entirely. Both
released run writers saved normalized metadata in the same transaction as the
run record. Opening a current catalog no longer scans every run for a missing
normalized row. In 15 paired debug trials on Apple M5, median `jobs list --json`
time fell from 3.15 to 3.03 ms with 200 runs and from 35.52 to 3.04 ms with
50,000 runs. Each call drops from nine to eight SQLite statements. The job list
and 200-run status output matched, and the catalog retained every metadata row.
This removes 118 Rust lines. [Run metadata catalog-open measurements](../../bench/baselines/2026-11-23-run-metadata-open.json)

Run registration serializes each structured download record once and reuses
the prepared SQL for the run update and normalized metadata writes. The three
obsolete download columns receive empty arrays required by the original schema.
Nine paired debug trials on Apple M5 reduced median registration and refresh
times from 15.72 to 9.03 ms and from 16.28 to 9.65 ms for 200 synthetic runs.
For 5,000 runs those times fell from 411.75 to 240.90 ms and from 430.24 to
268.54 ms. Duplicate fields fell from 247 to 6 bytes per run. Every decoded
run matched its input, and transfer and metadata digests matched across both
builds. [Run registration measurements](../../bench/baselines/2026-11-23-run-registration.json)

Registration now writes only the normalized run metadata values. Single-run,
active-cohort and full-history reads use the same typed row decoder and keep
metadata and run values on one SQLite snapshot. Dropping legacy JSON parsing,
the raw row adapter, and duplicate listing code removed 53 Rust lines. Tests
cover stale JSON after clearing the normalized fields and an inactive run whose
normalized fields exceed the inspection budget. All 36 focused tests passed,
including metadata refresh and exact scientific output identity. Formatting and
strict Clippy passed for the affected packages.

The paired APFS status probe held 35,424 redundant JSON bytes in the 200-run
catalog and 892,224 in the 5,000-run catalog. These fields are excluded from
inspection and are reduced to two bytes per run on refresh. Both builds printed
identical status output. After QC warmup, both issued 4,273 SQLite statements
at 200 runs and 105,073 at 5,000. The two-pair median command times were
517 to 509 ms and 13.15 to 12.74 seconds respectively.
[Measurements](../../bench/baselines/2026-11-23-normalized-run-metadata.json)
[Catalog change](../../docs/adr/0037-normalized-run-metadata.md)

Current and historical native count verification share one sealed-manifest
reader. Current recovery, quantification reuse, DE and strict export use the
checked request and manifest digests directly. DE checks its selected count
registrations by their exact paths. An unsealed count directory cannot authorize
reuse. In two debug `micro-ci` trials, warm quantification and DE each used
six fewer SQLite statements. Strict export used 11–13 fewer. The six count
request and abundance digests, five DE payload digests, and exported DE table
matched. The final trials overlapped targeted checks, so the evidence compares
read counts and digests. [Current count measurements](../../bench/baselines/2026-11-23-current-quant-proof.json)

Historical DE and correlation reuse parse the manifest and request descriptor
through the verified generation inventory. Manifest output hashes and sizes
must agree with the seal, and the manifest must list every required output.
Original external inputs and current scientific inputs still pass their
respective freshness checks. Download, reference, quantification and analysis
use the same bounded JSON reader.

In three paired `matrix-ci` debug trials on journaled HFS+, refreshing the
sealed files' timestamps before each run reduced median DE SHA-256 bytes
from 13,265,662 to 12,257,513 and correlation bytes from 24,905,591 to
20,365,654. Median elapsed time moved from 0.208 to 0.202 seconds for DE
and from 0.304 to 0.274 seconds for correlation. The same generation IDs
and every payload digest matched. The regression fixture rejects missing
required outputs and a valid seal paired with an incorrect checksum
inside its manifest. The change removes 18 Rust lines overall.
All 39 focused tests passed, including shared result reuse and exact
scientific output identity. Formatting and strict Clippy passed.
[Sealed analysis reuse measurements](../../bench/baselines/2026-11-23-sealed-analysis-reuse.json)

Residualized correlation now carries the verified generation and decoded
descriptor from model reconstruction into exact-request reuse. Candidates
retain catalog order, and the storage transaction still rechecks the seal.
DE and correlation use one shared-store indexing path for the generation
they reattached.

In three paired APFS `matrix-ci` debug trials, current residualized-correlation
reuse fell from 623 SQLite statement starts to 615–616. Historical reuse fell
from 634 to 626. Both builds retained the same selected generations and all
eight payload digests. The byte and whole-file hash counters stayed the same
on APFS. The historical fixture now verifies reattachment after fitting
`~ condition`. All 17 focused tests passed, including shared content reuse
and exact scientific output identity. Formatting and strict Clippy passed.
[Correlation model reuse measurements](../../bench/baselines/2026-11-23-correlation-model-reuse.json)

Generation history and exact-request discovery now validate each catalog
inventory directly from one streaming query. Each inventory keeps its
per-document byte limit. The retained heads and their ordering keys keep
the cumulative row and byte limits. Only heads enter the sort. Exact
requests still prefer the selected generation and then the newest commit.

In five paired debug runs per case on synthetic APFS history, `lineage
--all-requests` used 13, 106 and 1,162 SQL statement starts at 1, 32 and
384 generations, down from 14, 138 and 1,546. At 384 generations the median
elapsed time fell from 49.04 to 45.41 ms. Both builds emitted byte-identical
lineage, and explicit verification passed for every fixture payload. All
27 focused tests, formatting and strict Clippy passed. The changed-reference
fixture now checks the typed rejection and the preserved count generation.
[Generation history benchmark](../../bench/baselines/2026-11-23-generation-history-catalog.json)

Export and report admission query the stored UTF-8 byte lengths of catalog
documents. The retained-view lookup uses the project and generation index
for selected generations and their ancestors. Publication and export use the
same cancellable compact JSON fingerprint, which streams inventory encoding
with an optional byte limit. Export reports a typed input change when its
inspection plan changes during admission.

On the synthetic large catalog, five paired debug trials gave median times
of 131.5 and 7.8 ms for ten planning calls. Peak process RSS fell from 34.1
to 7.6 MiB. JSON and memory limits matched in every trial. The benchmark
measures planning alone. Formatting, strict Clippy for the affected packages
and 56 focused tests passed, including exact scientific output identity.
[Planner measurements](../../bench/baselines/2026-11-23-scalar-metadata-planning.json)

Artifact listing reads registrations and retained-view associations together.
It validates each retained descriptor against the original generation and
rejects multiple owners for the same path. Only decoded registrations enter
the sort, and catalogs that predate retained views still open for inspection.

Across three paired debug trials, text and JSON status for 512 synthetic
paired runs each fell from 9,800 to 7,753 SQLite statement starts. Median JSON
wall time fell from 1.283 to 1.267 seconds. On `micro-ci`, JSON status fell
from 451 to 230 statement starts before view migration and from 574 to 271
after it. The migrated case took 0.161 seconds, up from 0.158. Status output
matched byte for byte within every case. All 22 focused tests passed,
including exact scientific output identity, as did formatting and strict
Clippy for the affected crates.
[Artifact catalog measurements](../../bench/baselines/2026-11-23-artifact-catalog-views.json)

Correlation now verifies its execution and copy witnesses during each
bounded publication inventory scan. The same traversal enforces limits and
rejects symlinks during sealing and later verification. Missing or conflicting
producer witnesses fail before a generation or shared view is published.

Across three paired `matrix-ci` top-k trials on journaled HFS+, median SHA-256
volume fell from 101,103,762 to 87,083,494 bytes. The reduction came from
HDF5 reads. Median wall time moved from 4.870 to 4.889 seconds. APFS hashed
the same volume of HDF5 in both builds. The three numerical HDF5 files had
identical digests in all twelve trials. All 111 focused tests passed,
including exact scientific output identity, as did formatting and strict
Clippy for the affected crates.
[Publication scan measurements](../../bench/baselines/2026-11-23-correlation-publication-scan.json)

## Reuse admitted correlation output digests

The final publication inventory scan authenticates the correlation outputs
after the capacity wait. Reading the base manifest now carries those same
digests into the rewritten manifest and catalog records. The manifest reader
checks the exact bytes it consumes, shared-view preparation checks its payloads
before creating owners, and sealing checks the complete local inventory. The
publication test also rewrites module data after admission and checks that
both the shared and local paths reject it.

Three interleaved debug pairs per filesystem on Apple M5 used fresh
`matrix-ci` projects. All 12 trials produced identical SHA-256 digests for
the adjusted matrix, top-k edges, and annotated edges.

| Filesystem | Median SHA-256 bytes before → after | Median HDF5 digest bytes before → after | Median wall time before → after |
| --- | ---: | ---: | ---: |
| APFS | 13,352,749 → 13,352,749 | 7,536,488 → 7,536,488 | 2.632 → 2.609 s |
| Journaled HFS+ | 70,352,118 → 63,646,212 | 63,962,518 → 57,497,065 | 3.372 → 3.330 s |

All 41 focused tests passed, including exact replay of the 45 scientific
tables. Formatting and strict Clippy for the touched crates passed.
[Paired publication measurements](../../bench/baselines/2026-12-01-correlation-publication-digests-macos-arm64.json)

## Use one final admission path for DE and correlation

Normalization, DE and correlation use one final publication admission path.
It releases inspection before requesting work, reacquires suspended source
metadata with work in one bundle, and rechecks the payload and catalog plan
before attaching the work claim to the generation. The stage-specific
metadata estimates, reservation names and event fields remain in use.
This removed 311 Rust lines, including the test for a source-memory argument
that production callers always set to zero after suspending the source.
Local and shared-store `matrix-ci` runs matched all nine numerical HDF5
digests and shared ownership counts. Actual planned memory and local disk
bytes differed by less than 0.1% across builds. The 25 focused tests covered
capacity waits, cancellation, rollback, cross-project reuse and exact
scientific output. Formatting and strict CLI Clippy passed.

Native and reused DE and normalization now carry the producer's manifest
and numerical checksums through final admission and sealing. A same-size
rewrite of the draft manifest or numerical output is rejected as a changed
input. Shared DE and correlation decode the producer receipt as they copy
its verified bytes. Shared module metadata uses the checksums returned by
the copies of its adjusted matrix and tables.

In a single four-thread APFS `matrix-ci` comparison per stage, the original
producer and both shared consumers matched all five DE and three correlation
HDF5 digests. HDF5 hash volume was identical across consumer builds.
Additional metadata verification increased measured SHA-256 volume by
44,854 bytes for DE (0.35%) and 35,361 for correlation (0.12%).
The 33 focused tests covered exact output identity, cross-project reuse,
publication waits, same-size changes and cancelled receipt copies.

Normalization, DE and correlation now carry artifact kinds from each writer
or shared copy through catalog registration (WP4.4). The shared correlation
contract reuses the network and module table declarations from their writers.
This removes the file-name classifier from `analysis/mod.rs` and gives the
shared DE HDF5 check the declared table role. Publication fixtures exercise
the same typed contracts. The shared DE test checks catalog role parity for
native and copied matrices, size factors and contrast results. Annotation
tests check the edge and enrichment sidecar roles. Rust callers can migrate
via [ADR 0007](../../docs/adr/0007-typed-analysis-outputs.md). The per-stage
manifest parameter structs remain open.

Removed the unused standalone resolver and cleanup entry points, the old
catalog state-count query, and the unfenced shared-result digest wrapper.
Resolution and cleanup use their owned command paths. Shared-result evidence
uses the caller's fence, and status uses its active-cohort snapshot.

Removed `storage import-legacy` and the code that scanned old projects and
wrote shared ownership imports. Current publication owns its catalog handoff.
The collector reads historical receipt markers and their proof from one
catalog observation, validates existing receipt files, and keeps unresolved
holds. Fresh stores omit the historical import directory. The removal saves
1,390 Rust lines and leaves the workspace 743 lines below the plan baseline.

The 83 focused tests covered shared publication, retained views, receipt
verification, purge protection, project-open exclusion, and pipeline output
identity. Formatting and strict Clippy passed. The CLI rejects the retired
command and opens a fresh shared store without an import directory.

SRA extraction now enters through the job lease and uses one admitted
execution reservation through freezing, probing, and streaming. The old
standalone adapter and its example mode are retired. The project-backed tests
cover normalized reads, invalid headers and run names, deadlines, archive
mutation, and rollback. The qualification example still exercises the owned
producer and retained-history calibration. This change removed 289 Rust lines.
The 48 focused tests passed, including exact macOS output identity.

The 0.4 cutoff now requires native lineage for all committed generation
reads. Pre-epoch seals stay on disk and cannot authorize new consumers or
collection. Publication and export sizing omit the archived import indexes.
Shared cleanup holds a historical blob if either archived import marker is
present, including when resuming a pending trash or purge. It no longer
decodes historical ownership receipts. These changes remove 393 Rust lines.

Two debug `micro-ci` trials of strict DE export used 1,282–1,284 SQLite
statements, down from 1,394–1,395. Both published table digests and the
selected generation matched across builds. All 168 focused tests passed,
including shared storage, retained views, cleanup, and scientific output
identity. Formatting and strict Clippy passed for the affected crates.
[Strict export counters](../../bench/baselines/2026-11-23-native-lineage-export.json)

DE and normalization build requests with one constructor and share the
metadata estimate across reuse and admission. A scoped catalog check skips
the speculative request build when the stage has no retained candidates.
Current correlation reuse requires the native output paths. Frozen export
can still project registered TSV tables. On `micro-ci`, fresh DE used eight
fewer SQLite statements, and reuse used one more. All five HDF5 digests and
the scientific request digest matched across builds.

Both report modes display the cohort diagnostics already recorded by DE.
This removed duplicate PCA, similarity and metadata association calculations
from the CLI. The fitted generation still computes the same diagnostics.
On `matrix-48`, median export-report wall time fell from 277 to 83 ms, and
project-report wall time fell from 521 to 428 ms in two debug trials per
mode and build. Both modes displayed identical recorded PCA sections. The
project report also displays the recorded low-similarity threshold.
[DE preparation and report benchmarks](../../bench/baselines/2026-11-23-de-preparation-and-report.json)

Preprocessing uses the existing sealed-generation reuse path. The native
engine no longer reconciles manifests in existing directories or reads the
retired plain-FASTQ output layout through that cache. Fresh execution no
longer resolves the four ingest heads to construct historical paths. A CLI
fixture places valid standalone preprocessing files at the old path and
checks that the command publishes a verified preprocessing generation while
preserving those files. QC rejection, retained-read recovery and the frozen
scientific outputs also passed. This batch removes 233 Rust lines.

Native preprocessing now requires a generation, frozen input digests, and
resource reservations. The CLI, tests and calibration probe run the same
producer and use storage's payload protection before hashing trimmed reads.
Retention tests exercise the published generation directly. All 47 focused
tests passed, and the paired calibration fixture matched both compressed
FASTQ digests. This change removes a further 51 Rust lines.

All preprocessing paths now come from their generation. Fresh execution and
bypass use the same lease and directory checks. Bypass removes incomplete
outputs from its own unpublished attempt and refuses changes through a replaced
directory or after a seal has been written. Historical selection keeps its
existing generation pin and reads the report directly from that generation.

In two debug `micro-ci` runs per build on macOS ARM64, SQLite connections
fell from 141 to 117. Statements fell from 4,546–4,561 to 4,516. All 18
trimmed FASTQ and abundance digests and all 12 scientific request digests
matched. The change removes 39 Rust lines across production and tests.

Quantification now finishes the job once and releases the run lock before
FASTQ retention. Three paired debug `micro-ci` trials used 2,460 SQLite
statements, down from 2,466, with the same 25 periodic ownership checks.
All six abundance files and scientific requests matched across the builds.

DE fitting now borrows its design and contrast weights from the frozen
request. The runner checks the sample-sheet witness and membership, then
reconstructs the fitting engine's frame from the recorded typed columns.
The R-oracle fixtures use the same request constructor and fit entry point
as the CLI. This removes 31 Rust lines.

Across three paired debug runs on `matrix-ci`, the scientific request digest,
all five numerical files, the model descriptor, and the sample table matched.
Each trial used 53 whole-file digests. Median wall time was 1.03 seconds before
and 1.12 seconds after. The 40 focused tests included the independent airway
and GTEx fits, historical and shared reuse, and exact pipeline outputs.
[Benchmark record](../../bench/baselines/2026-11-23-frozen-de-design.json)

Quantification now uses one path to re-register verified current counts.
The scheduler repair and the owned worker share source and reference
verification, artifact registration, and shared publication. The owned
worker records the request before preparing publication and completes its
attempt in the registration transaction.
Tests now exercise the producing metadata readers and the shared publication
batch API directly. The alternate CSV header reader and eight convenience
entry points are gone. The header check asserts independent sample IDs and typed
errors for changed file length and duplicate sample IDs.
The batch removes 110 Rust lines. The exact pipeline output check on macOS,
81 other focused tests, formatting and strict Clippy passed.
[Rust caller migration](../../docs/adr/0030-fit-the-frozen-de-request.md)

Generation cleanup now verifies each input-binding receipt once per graph
capture and uses that result to protect unpublished paths. Committed cleanup
also checks for pending recovery before rebuilding the graph and skips empty
trash and purge operations. A regression fixture verifies that a rebinding
alias still protects its current retargeted path in an unpublished result.

On `micro-ci` with seven committed generations and twelve bindings, three
paired debug trials returned identical reports. A committed apply with no
pending moves or eligible trash went from 398 SQLite statement starts to 81
and a median 41 to 15 ms. Unpublished preview went from 147 statements to 86
and a median 23 to 18 ms. Thirty-one targeted tests passed, including crash
recovery, restore, retention, and exact scientific output identity.
[Cleanup measurements](../../bench/baselines/2026-11-23-cleanup-verified-graph.json)

Survey validates correlation covariates while streaming sample metadata.
Its matrix and result checks reuse TSV record buffers and share the
sample-header and gene-subset checks. The validated subsets borrow the
analysis gene IDs. Corruption cases check the typed input-change condition
for mismatched covariates, sample order, gene order and incomplete tables.
This removes 47 Rust lines.

All 19 recorded output digests matched in three paired debug surveys on
`matrix-ci` with a 1,300-gene dense network. The average of the two nested
summary timings, taken on both measurement builds, had a median of 142.5 ms
before and 140.2 ms after. Whole-command medians both rounded to 1.52 seconds.
The extra measurement probe was removed after the comparison.
[Survey measurements](../../bench/baselines/2026-11-23-survey-summary-stream.json)

Module enrichment now uses `CorrModuleConfig` from request capture through
execution. Its preflight plan records the degrees of freedom used for both
gene ranking and the manifest. The module publication fixture supplies an
explicit value and checks that the manifest records it. Configuration load,
the CLI default, and request decoding share the default neighbour count.
Correlation request capture also drops a repeated formula source check
already performed by project configuration validation. The change removes
59 Rust lines. All 150 focused tests passed, including the R module oracles,
module reuse, strict export, and exact pipeline output identity. Formatting
and strict Clippy passed for the affected packages.
[ADR 0033](../../docs/adr/0033-module-analysis-configuration.md)

Gene selection uses the parsed configuration through preflight and execution.
The plan borrows the selector that determined its resource bounds. Execution
takes the plan directly, so the extra selector parser and the selector digest
check are gone. Matrix, gene-file and annotation witnesses still verify the
consumed bytes before publication. Configuration validation and execution
share the regex size and cache limits. The change removes 95 Rust lines.
All 94 focused tests passed, including selector parity for native and TSV
inputs, strict export, exact scientific output identity, and invalid regex
and empty gene-file settings at configuration load. Formatting and strict
Clippy passed for the affected packages.
[ADR 0034](../../docs/adr/0034-bind-parsed-gene-selection.md)

Transcript import uses one entry point for individual runs and pooled
technical replicates. It takes the validated count mode, checks sample and
run membership before reading input, and uses the biological sample order
provided by the caller. DE already supplies the fitted model's order.
The pooling fixture now checks numeric results with reversed run and
sample order. The change removes 40 Rust lines. All 36 focused tests
passed, including the R tximport references, native and TSV parity,
and exact scientific output identity.
[ADR 0035](../../docs/adr/0035-typed-transcript-import.md)

Project initialization installs the current catalog schema and its project
record in one transaction. The schema comparison matched all 76 named
objects and their column, foreign key, index, and trigger definitions.
The open paths require the complete current migration history. The
retained-view readers now require the association table and propagate an
error if it is missing. Earlier catalogs need their producing version to
open or export results. This removes 242 Rust lines and retires 24
incremental SQL scripts.

Five paired APFS debug trials reduced fresh initialization from 145 to 84
SQLite statements and its median command time from 8.64 to 7.65 ms. The
current binary opened a project written by the previous initializer and
printed identical status output. Status used 67 statements, down from 68.
Its median command time was 10.83 ms after and 10.39 ms before. All 157
focused tests passed, including rollback on initialization failure,
read-only refusal of earlier catalogs, retained-view recovery, and
exact scientific output identity. Formatting and strict Clippy passed.

The file-backed correlation benchmarks now call the same native stage as
the CLI. The pure correlation and projection tests use `rnaa-analysis`
directly. The sparse output checks compare decoded native edges against
the dense reference, including short Kendall rows, several tile sizes,
cutoff boundaries and the all-pairs probabilities. The redundant
benchmark-only adapter and unused ingest re-exports are gone. Plain TSV
still serves as bounded scratch during edge-statistics calculation.
The 2,000-gene Pearson benchmark ran end to end. The 20,000-gene Bicor
threshold fixture produced exactly the expected 276 native edges at
correlation 1.0, verified by reading the HDF5 output independently.
[Catalog cutoff](../../docs/adr/0038-initialize-the-current-project-catalog.md)
[Initialization measurements](../../bench/baselines/2026-11-23-project-catalog-initialization.json)

The earlier shared-store initializer created schema 5 directly. Store operations and read-only
accounting verify the same schema version and application identity.
Current stores with ownership, discovery, copy, and archived import
records have the same layout. The schema comparison matched all nine
named objects, including columns, foreign keys, and indexes. Earlier
catalogs fail before writable opening. The change removes 35 Rust lines
and replaces four upgrade scripts with the current schema snapshot.

In nine paired APFS debug trials, `storage status` initialized an empty
store using 32 SQLite statements instead of 41. The median command time
fell from 16.42 to 15.99 ms. Reopening the same current store used 17
statements instead of 21 and took about 6.47 ms on both builds. The
status reports matched. All 66 focused tests passed, including catalog
refusal, concurrent publication, historical holds, read-only accounting,
cross-project reuse, and exact scientific output identity. Formatting and
strict Clippy passed.
[Shared catalog cutoff](../../docs/adr/0039-initialize-the-current-shared-catalog.md)
[Shared initialization measurements](../../bench/baselines/2026-11-23-shared-catalog-initialization.json)

Reference k-mer planning and exact correlation p-value adjustment now use
one bounded external merge. Reference planning deduplicates ascending words,
and correlation visits descending words with every tie retained. The tests
cover exact cardinality, adjusted p-values and scratch cleanup during
cancellation.

Correlation uses the same filtered samplesheet preparation for selected DE
results and custom matrices. DE still verifies the filtered metadata against
its producer descriptor before writing the correlation sample plan. Top-k
correlation also shares one row-heap update between a tile and its transpose,
preserving the independent dense, threshold and exact top-k checks.

This pass removed 70 production Rust lines. All 113 focused tests passed.
The exact scientific output fixture passed again with the final writer
interface. Formatting and strict Clippy passed for the affected crates.

Fresh generation publication, historical reuse, output inspection and
cleanup now validate registrations against the seal through the same
function. It checks project and run scope, unique paths, and the witnessed
checksum type, digest and byte length. The publication regression checks
that a duplicate path leaves the previous head selected and allows a
corrected retry.

Correlation TSV uses the same fenced output allowance as the other
analysis tables. Shared DE and correlation rely on atomic bundle admission
to check the combined source and copy memory before waiting. The storage
and writer changes removed 34 Rust lines including the regression test.
All 162 focused tests passed, including crash recovery, bounded output,
shared publication and exact scientific output identity. Formatting and
strict Clippy passed for the affected packages.

Generation reuse, input binding, historical selection, local manifest
verification and shared alias preparation each use one explicitly fenced
entry point. Scientific request fixtures seal through the prepared
publication API. Fresh and historical generation selection derive the
subject from the same job-scope rule, including the reference prefix and
the distinction between run and project subjects. Shared test fixtures
continue to cover cancellation, rollback and the exact request identity.
This pass removed 13 Rust lines overall. All 195 focused tests passed,
including extraction scope, shared publication, historical selection and
exact scientific output identity. Formatting and strict Clippy passed.

Quantification requires an owned generation, authenticated read witnesses, a
scientific request, and an execution pool. Index loading uses the same
admitted path throughout, including in the index-scale probe. This removes
the unadmitted loader, the unowned output branch, and optional index and
run reservations. The migration removes 63 Rust lines.

All 16 debug probe cases matched abundance digests within each transcript
fixture. With four workers, the shared group loaded once and the independent
groups loaded four times. The 36 selected CLI checks passed, covering index
sharing, read recovery, retention, public yeast and exact pipeline output
identity. Strict Clippy and formatting passed.
[Admitted index-scale measurements](../../bench/baselines/2026-11-24-owned-quant-index-scale.json)

Generation cleanup uses the lineage and registrations already validated by its
catalog graph. It reads the witness and authenticates the payload in one
inspection. The retirement receipt uses the digest of those exact witness
bytes and the inventory of verified files still present. The move checks the
receipt against the files again. A regression check replaces the witness with
another serialization after inspection. The move refuses it and can resume
when the original bytes return. Cleanup also checks the current head's group
and subject against the same catalog graph.

On APFS, the debug `matrix-ci` project had ten generations, seven eligible
for retirement. Preview opened 49 payload directories and seven seals, down
from 98 and 14. Preview and apply each used 28 fewer SQLite statements.
Across 11 paired previews, median command time fell from 61.8 to 56.7 ms.
Apply timing was about 125 ms on both builds. Each revised command hashed
another 41,427 seal bytes. The preview JSON, applied JSON, retirement
receipts, and all 56 restored payload digests matched. All 108 focused tests,
formatting, and strict Clippy passed.
[Paired cleanup measurements](../../bench/baselines/2026-11-24-generation-cleanup-observation.json)

The ingest scheduler uses one worker list for launch, completion, CPU
accounting, cancellation, and draining. Source completions remain ahead of
preprocessing and quantification. The scheduler moves attempted-run sets into
its outcome. Both DE reuse paths validate the same model values, sample
membership and replication rules. The typed DE and correlation readers
require explicit contract versions. HTTP body transfers and origin checks
share one configuration for uncompressed responses and timeout bounds.

This batch removed 56 Rust lines across production and tests. All 91 selected
CLI integration checks passed, including exact scientific output identity,
and the focused scheduler, HTTP and analysis tests passed. Formatting and
strict Clippy passed for the affected packages.

Generation path readers, workers, shared-result readers, and blob publication
now acquire the same filesystem pin. Each pin previously attempted to open
SQLite and write a row at acquisition and release. Maintenance had always
used the lock for exclusion. The status command now reports current lock
availability under schema 2. A CLI comparison verified that a stale row in
an older catalog does not report busy, a live reader does, and a fresh
catalog omits the pin table. The existing crash test observes the busy flag
before and after a child is killed.

Across three paired APFS debug trials per scenario on six `micro-ci` libraries,
median SQLite connection opens fell from 99 to 35 for quantification alone
and from 117 to 41 with preprocessing. Median statement starts fell from
2,478 to 2,414 and from 4,414 to 4,338, respectively. Elapsed time moved from
2.193 to 2.178 seconds and from 11.566 to 11.647 seconds. All six abundance
digests matched for each scenario. The change removed 81 Rust lines. All 215
focused tests, exact scientific output identity, formatting, and strict
Clippy passed.
[Generation lock measurements](../../bench/baselines/2026-11-24-generation-project-locks.json)
[ADR 0041](../../docs/adr/0041-generation-pins-use-the-project-lock.md)

Lineage resolution groups input witnesses by producer before decoding the
seal. Publication and inspection verify every indexed path, digest and byte
count for a producer in one SQLite statement. The verified seal digest must
match every edge. A regression changes the second file's indexed size and
the second edge's seal digest independently and checks that both are refused.

The `micro-ci` DE generation had seven direct producers with two inputs
each. Across three paired debug trials on APFS, fresh DE statement starts
fell from 826 to 812 and SQL prepares from 601 to 561. All five HDF5 digests
and the scientific request matched. Across five paired lineage queries
against the same sealed catalog, statement starts fell from 140 to 126 and
prepares fell from 132 to 93. Median wall time fell from 30.8 to 27.5 ms,
with identical lineage JSON. The change adds 78 Rust lines including the
regression test. All 137 focused tests, formatting and strict Clippy passed.
[Grouped lineage measurements](../../bench/baselines/2026-11-24-grouped-lineage-proof.json)

### Cleanup and output code

#### Reuse native table row buffers and retained fixture files

TSV and CSV export borrow native table IDs directly from the decoded label
window. The table reader reuses one numerical buffer while projecting
rows. The owning row visitor supplies owned values. Both paths use the
same validity-mask and required-value checks.

The retained HDF5 tests verify and open the same fixture descriptor. The
compressed matrix test exercises the native writer and checks the stored
values and filter through the underlying HDF5 reader before testing the
native reader across chunk boundaries. The batch removed 32 Rust lines
overall. The 32 format unit tests, three retained-fixture tests, and four
CLI tests passed. The CLI run includes project reporting, native export,
and exact replay of all 45 scientific tables. The format unit tests ran
in 0.30 seconds after launch. The batched CLI rebuild took 4 minutes and
8 seconds on this machine.

#### Share annotation parsing and subprocess fixture setup

Reference planning and annotation generation use one GTF row parser and
one set of counters for rows, decoded bytes, and attribute strings.
Annotation generation checks the planned bounds before inserting a
row and verifies the decoded digest before writing the tables.

Ingest and storage share the subprocess test launcher. It verifies that
the requested test ran and passed, including when the harness itself
exits successfully after finding zero tests. The preprocessing fixture
keeps its engine call alongside the setup shared with quantification tests.
The batch removed 23 Rust lines overall. Formatting and 48 focused tests
passed, including preprocessing and quantification admission, isolated
catalog and child-process checks, and exact replay of all 45 scientific tables.

#### Read selected outputs in one catalog statement

Project reporting and ingest read the selected generation and its output
registry in one catalog snapshot. Both use the same inventory validation
and registration checks as the historical reader. Ingest uses this in the
path that drops superseded extracted read registrations after a direct
FASTQ download. The storage tests also exercise oversized and mismatched
registries through the combined reader.

Four interleaved Apple M5 debug trials per build rendered the same
six-sample `micro-ci` project after quantification, DE, and correlation.
Each report used 150 SQL statement starts, down from 190, and 59 statement
preparations, down from 67. Every Markdown digest matched. The medians
after the first run per build were 46.5 ms before and 48.5 ms after.
Local-read quantification reuse used 343 starts in both builds and two
extra preparations in the new build. All selected generation IDs matched.

The batch consolidated duplicated resolver and design fixtures and removed
30 Rust lines overall. Formatting and 32 focused tests passed, including
direct FASTQ supersession, report rendering, and exact replay of all 45
scientific tables.

#### Earlier cleanup passes

Committed generation retirement, unpublished cleanup and input-file cleanup
now acquire their maintenance database and exclusive project lock together.
Survey edge and module tables use the same gene-reference check and retain
their table-specific headers and diagnostics. Module outputs share one
budgeted table writer setup, and publication and retained-view tests share
their fixture setup.

The batch removed 84 Rust lines. All 94 selected tests passed, including
crash recovery, survey, module publication and exact scientific output
identity. Formatting and strict Clippy passed for the four affected crates.

### Request fingerprints

Stage fingerprints sort borrowed input records and serialize each record
once. Canonical field order, input multiplicity, and request digests are
preserved. Local and shared analysis reuse use the same manifest header
check. Shared reuse moves the descriptor request into its decoder and
verifies both authenticated request digests independently.

In the isolated Apple M5 release probe, a shuffled request with 4,096 inputs
took 1.44 ms per digest at the median, down from 2.42 ms. Across all six
timing cases, median digest time fell by 36–42%. A shuffled 32,768-input
request lowered median peak RSS from 74.9 to 45.5 MiB. Digests matched in
every case. The 16 selected final tests passed, including the original
stage fingerprint contract, shared DE and correlation reuse, and exact
pipeline output identity. Formatting and strict Clippy passed.
[Request fingerprint measurements](../../bench/baselines/2026-11-24-request-fingerprint.json)

### Publication and request records

Generation sealing prepares the encoded scientific request and its two
digests before the catalog transaction. The commit writes that document
and still checks the catalog row against the prepared record. Policy
fingerprinting uses empty inputs without cloning the request. Catalog reads
continue to authenticate both digests and the policy used to select a
candidate.

DE and correlation share artifact registration, view preparation, and both
scientific settings checks during final publication. Correlation uses the
existing writer for a checked manifest and byte witness. Publication, reuse,
and retention share the same comparison of checksum algorithm, checksum, and
size. Each caller still decides whether path or role equality is required.
The batch removed 12 Rust lines.

Three paired APFS debug trials used the 12-sample `matrix-ci` cohort. All
eight numerical HDF5 files and both stored scientific request documents and
policy digests matched. Median DE time was 0.770 and 0.760 seconds before and
after. Correlation took 3.138 and 3.143 seconds. Focused tests covered exact
scientific output identity, shared reuse, sealing limits, and publication
recovery. Formatting and strict Clippy passed.
[Scientific request publication measurements](../../bench/baselines/2026-11-24-scientific-request-publication.json)

### Native HDF5 reads and writes

Quantification, result tables, matrices and sparse edges use one opening
path in `rnaa-formats`. It polls for cancellation, pins the open descriptor
to its verified observation, and chooses the existing metadata limit and
cache by read mode. The readers share the closing identity check where a
final cancellation poll is required. Export planning keeps its smaller
cache and metadata allowance.

The matrix and sparse edge writers share staging-file creation, growth
checks, raw chunk appends and the final disk-limit check. Both readers use
the same bounded chunk decoder. File schemas, cache sizes, and resource
limits stay the same. This change added 15 Rust lines overall.

All 53 selected tests passed, including the 35 format tests and the CLI
export, native request, and exact scientific output checks on macOS ARM64.
Formatting and strict Clippy passed for the affected crates.

### TSV admission and quantification paths

Planning and allocation-bounded reads of external matrices, metadata and
annotation tables share the fixed-buffer TSV parser in `rnaa-stages`.
The read adapter enforces the admitted row, column, record and identifier
limits before handing bytes to the allocating CSV reader. Its existing
shape test now checks the typed error and proves rejection can occur inside
an unfinished quoted identifier. Quantification and reuse get abundance,
run-info and manifest paths from one constructor in `rnaa-ingest`.

Five paired, optimized in-memory trials per case on Apple M5 found median
admission-check times 35–42% lower on three synthetic inputs. Median
planning times were 4–11% lower. All decoded shapes and delivered bytes
matched. The timings cover the parser and checked reads. End-to-end
scientific output matched exactly in the macOS ARM64 identity test.

The batch removed 59 Rust lines, including the updated test. Formatting,
strict Clippy, 294 unit tests and 40 CLI integration tests passed.
[TSV planning and admission measurements](../../bench/baselines/2026-11-24-tsv-shape-validation.json)

### Bounded output writers

JSON serializers, native HDF5 serializers and shared output budgets all
use the writer in `rnaa-runtime`. JSON and shared budgets allow partial
writes at their byte boundary and check cancellation in fixed windows.
HDF5 checks each request before writing any part of an oversized request.
Serializer failures return the original cancellation or typed resource
refusal after the encoder returns. Storage keeps its existing budget API
for table outputs that share one allowance.

The refactor removed 16 production Rust lines. The expanded budget test
checks that whole-request refusal leaves the sink empty, making the net
reduction three lines. All 196 selected tests passed, including published
HDF5 fixtures, atomic JSON replacement, CLI exports and exact scientific
output. Formatting and strict Clippy passed.

### Catalog row decoding

Run, job attempt and preprocessing QC queries share their column order.
The scoped reader charges each borrowed row before decoding it. Callers
retain their existing filters, ordering and limits. Selected and committed
generation queries use one seal decoder, and reuse reads inventories from
the SQLite row without first copying them into owned strings.

The regression test changes a selected generation's catalog subject and
checks that single and bulk reads reject it. Status JSON and all-request
lineage output were byte-for-byte identical before and after on a
32-generation correlation project. All 316 storage and selected CLI
tests passed, including exact scientific output on macOS ARM64.
Formatting and strict Clippy passed. The batch removed 38 production Rust
lines and 19 Rust lines overall.

### Reuse verified cleanup receipts after recovery

Input cleanup and restore reuse the receipts verified under the maintenance
lock. Recovery updates the in-memory state after each catalog transition
succeeds. Paired restores still commit their registrations and states in
one transaction. File-trash and unpublished-trash queries decode descriptors
from borrowed catalog fields, then check the independent witnesses outside
the SQLite query. Generation cleanup shares the selected-seal decoder, and
lineage verification compares dependency rows with the seal in order without
building a second dependency list.

On the Apple M5, a debug `micro-ci` project with 12 retained receipts ran
`storage files clean --mode none --apply` ten times per build in alternating
order. Catalog statement starts decreased from 209 to 111 and preparations
from 162 to 88. Median command time fell from 23.73 to 13.64 ms. Cleanup and
status JSON matched byte for byte on the same project.

The seven existing crash cases now check the report state as well as the
durable state of both mates. All 282 storage tests and 32 selected CLI tests
passed, including the exact macOS pipeline comparison. Formatting and strict
Clippy passed. The batch added 38 production Rust lines and six test lines.

### Model preparation and catalog handles

Four prepared-design constructors became one entry point. DE supplies its
contrast list and correlation supplies its expansion limits. Fresh DE and
metadata revalidation share the model preparation step. CLI stages and the
Criterion benchmark use the same entry point as the unit tests.
[Rust caller migration](../../docs/adr/0042-prepare-model-designs-with-one-entry-point.md)

New and existing projects, foreign snapshots, and shared-result sources
share the catalog handle initializer. Each caller supplies its access mode
and installs any snapshot or ownership context at the existing boundary.
Catalog inspection returns its first project record directly after checking
that it is the only record.

The batch removes 104 Rust lines. The workspace is 22 lines below `eefa547`.
All 438 selected tests passed, including exact macOS scientific output and
read-only snapshot verification. Formatting and strict Clippy passed.

### Ingest publication and worker startup

Download, extraction, preprocessing, and reference preparation use one
publisher to register shared views, recheck their locations inside the catalog
transaction, and finalize ownership after commit. The stages supply their own
scientific and source checks. They share the calculation for the metadata
kept during admission, and reference preparation counts those JSON bytes
through the owning fence. Downloads, extraction, and preprocessing also
share the output list builder.

The scheduler starts each worker through the same lease acquisition, attempt
tracking, and CPU accounting. The publication fixtures share preparation and
check the claims held at both capacity waits and shared-blob waits. The batch
removed 57 Rust lines. The six-library `micro-ci` replay matched all 13
scientific request digests and all 23 reference, trimmed read, and abundance
payload digests across builds.

All 114 selected tests passed, including capacity and blob waits, archive
recovery, scheduler shutdown, and exact macOS scientific output. Formatting
and strict Clippy passed.

### Command options and shared analysis fixtures

`quant` and `run` use one definition and validation path for seven shared
options. `run` and `download` apply the active-storage limit in one place.
Shared-store, committed-generation and unpublished-generation cleanup use
the same CLI flags and retention default. Before and after help output had
the same flag names and argument forms for all five affected subcommands.

DE and correlation integration tests share the competing-producer fixture,
registration rollback and retry checks, and the producer wait procedure.
Each stage still checks its published output, and correlation retains the
stale-settings cases for both a reusable result and a fresh computation.
The six-line duplication measure for CLI integration tests went from 4.5%
to 4.4%. The batch removed 201 Rust lines overall.

All 42 selected CLI integration tests passed, including cleanup, retained
views, shared publication and the exact macOS scientific output fixture.
Formatting and strict CLI Clippy passed.

### Unit test fixtures and correlation configuration capture

DE and correlation unit tests share project initialization, stage leases,
and resource pools. DE request and publication fixtures share their tiny
abundance inputs, and the two publication stages share manifest creation.
The cases still check capacity, cancellation, and rollback at their
respective stage boundaries.

The correlation capture check serializes the typed module settings
directly. This digest guards configuration between capture and preparation.
Published scientific request digests continue to use the existing request
representation.

In-process tests now observe the resource wait through the existing
thread-local test channel. This removes dependence on process-wide tracing
registration during parallel tests. The batch removes 82 Rust lines.

All 146 selected tests passed after the observer change. They covered
parallel capacity waits, storage, download shutdown, strict exports, shared
publication, and the exact macOS scientific output fixture. Formatting and
strict Clippy passed for the changed crates.

### Count recovery and export projections

Startup, deferred source reconciliation, and interrupted dependency recovery
use one count planner. It checks the selected run under exclusion, tries
retained counts outside that exclusion, and reacquires it before planning
and publishing recovery. Startup still retries brief analysis contention.

Export admission and writing use the same list of projections for each
source. The parsed export format supplies both the manifest name and the
delimiter. Ingest publication groups its reference and input event labels
by producer. Shared-store catalog, blob, and result locks use the same
path check and non-truncating open. The batch removes 62 production Rust
lines.

All 108 selected tests passed, covering interrupted recovery, history and
QC reuse, strict export and survey, exact scientific output, shared-store
locking, and ingest publication. Formatting and strict Clippy passed.

### Shared copy admission and crash fixtures

DE and correlation use one routine for JSON output limits, local disk
capacity, and the transition from source inspection to a copy reservation.
Each stage supplies its memory estimate and destination requirements.
Strict export uses the same admitted run snapshot for design reconstruction
and current-request validation, including the final catalog checks.

Storage and ingest crash tests use one subprocess guard to kill and reap
workers, including when a readiness check fails. Download, preprocessing,
and quantification crash tests share the checks for selected generations,
registered payloads, run and attempt states, and completion events. Each
stage still checks its pinned reads or counts. Job lease tests share the
setup for their common run.

The batch removed 220 Rust lines. Across CLI integration tests and the
storage and ingest source trees, the six-line duplication measure fell
from 2,045 repeated lines (3.1%) to 1,896 (2.9%).

All 246 selected tests passed, including crash recovery, request and
catalog fencing, shared publication, strict export, survey, and exact
scientific output replay. Formatting and strict Clippy passed.

### Cleanup paths and ingest fixtures

Committed generations, unpublished generations, and individual input
cleanup share directory validation. New cleanup directories sync their
parent entries before publication. Committed and unpublished directory
moves share recovery for a verified source or destination. Each still
verifies its own seal or receipt before completing the catalog transition.

Resolver tests share study initialization. Download worker tests share the
lease and cancellation fixture, and FASTQ and quantification tests share
creation of verified file records from the bytes they write.

The batch removed 68 Rust lines. Across CLI integration tests and the
storage and ingest source trees, the six-line duplication measure fell
from 1,896 repeated lines (2.9%) to 1,795 (2.8%).

All 137 selected tests passed, including cleanup crash recovery, retained
views, ingest cancellation, and exact scientific output replay. Formatting
and strict Clippy passed.

By file location, the workspace has 87,748 lines in crate source files
including inline tests, up from 79,496 at the original baseline. Separate
crate tests and examples fell from 63,674 to 53,965 lines. The benchmark
crate adds 1,291 lines. This identifies crate source as the main area for
further reduction.

### Owned extraction and read-source verification

Archive discovery, extraction publication, and source observation share the
same archive membership check. Physical extraction and evidence selection
consume and finalize their respective leases through one entry point. Source
rechecks use one verification path whether the consumer supplies its existing
allowance or verification obtains its own. Callers borrow extracted FASTQ
witnesses directly from the observation. Tool discovery and owned extraction
share the same executable snapshot, and extractor defaults come from project
configuration. The QC report parser shares its field lookups and still accepts
the same report shapes and applies the same threshold rules.

This batch removed 52 physical Rust lines across production, tests, and
the qualification example. The Rust API change is recorded in
[ADR 0043](../../docs/adr/0043-select-extracted-reads-with-one-owned-entry-point.md).
All 80 selected tests passed, covering SRA publication and reuse, retained
read recovery, cancellation, QC, and exact scientific output identity.
Formatting, strict Clippy for the three affected crates, and the whitespace
check passed. No performance comparison was run.

### Shared export checks and test fixtures

Strict export and survey use one effective, catalog, and disk configuration
observation for the cohort, design, and request checks at publication.
Design and request capture also share their initial observation. The final
transaction checks disk settings for the selected design and request as well
as the cohort. The survey checks sparse, dense, and module gene tables in
one pass over the export inventory.

Integration fixtures share their FASTQ decoder-count and published-generation
checks, count cohort setup, and artifact records. Shared-store crash tests
reuse registration while retaining the unfinalized writer for recovery.
The batch removed 117 Rust lines across the workspace.

In three interleaved debug trials per build on `micro-ci`, strict count
export used a median of 965 SQLite statements, down from 982. Strict survey
used 1,034, down from 1,051. All five export files, 20 survey files, and
four validation proofs per command matched. Median export time moved from
227 to 245 ms and survey time from 559 to 557 ms.

All 91 focused tests passed, including exact scientific output identity,
strict export, survey, and shared-store crash recovery. Formatting and strict
Clippy for the CLI and storage crates also passed.
[Export configuration measurements](../../bench/baselines/2026-11-24-export-configuration-checks.json)

### Shared resource request construction

CPU and memory claims and single-filesystem write claims share two
constructors. Callers that plan writes across several filesystems still
provide the complete disk list. Correlation cache reuse and fresh fitting
share their matrix and configuration inspection reservation, while keeping
their existing phase names. macOS and Linux share the `statfs` call and
retain their platform-specific interpretation of the returned filesystem type.

The batch removed 316 Rust lines, bringing the workspace to 143,085 Rust
lines across 600 files, 85 below `eefa547`. The 73 focused tests, workspace
strict Clippy, formatting, and the independent ext4 and tmpfs filesystem
probe passed. [Final code reduction audit](WP5.md#audit-duplicated-rust-blocks-across-the-workspace)

One before-and-after debug trial per command on `micro-ci` reproduced all
selected request and scientific payload digests. Quantification matched seven
requests and eight payloads, DE matched eight and 16, and top-k correlation
matched nine and 20. Comparison uses a common label for the project subject
because each trial creates a fresh catalog ID.
[Request and payload evidence](../../bench/baselines/2026-11-24-shared-resource-requests.json)

### Shared FASTQ roles and file witnesses

Ingestion, recovery, retention, and QC derive raw and trimmed FASTQ role
checks from the same artifact names. Download format selection counts
single and paired members in one traversal. Preprocessing and extraction
construct verified file records from the digests and sizes already carried
by their file witnesses. Benchmark setup and storage fixtures share the
local artifact constructor.

The batch removed 86 Rust lines, bringing the workspace to 143,158 across
600 files at that point. The syntax-tree audit found zero production
functions exceeding 120 lines. The
[progress ledger](SUMMARY.md#definition-of-done-section-12-where-it-stands)
records the current size and assessment.

Formatting, strict workspace Clippy, and 235 focused tests passed, including
exact scientific output identity. One before-and-after debug run on the
six-library `micro-ci` fixture reproduced all 12 preprocessing and
quantification request digests. The 12 trimmed FASTQs and six HDF5 abundance
files also matched by direct SHA-256 reads.
[Request and payload evidence](../../bench/baselines/2026-11-24-shared-fastq-roles.json)

### Shared native HDF5 reads and writes

Quantification, matrix, table, and edge readers share one descriptor
implementation for positional reads, metadata budgets, and identity checks.
Matrix and sparse-edge writers share the disk and cancellation checks for
each chunk flush. Native table and matrix writers use the same duplicate and
empty ID validation as the text matrix reader.

The batch removed 48 Rust lines, bringing the workspace to 143,153 across
600 files. The syntax-tree audit found zero production functions exceeding
120 lines. Formatting, strict workspace Clippy, and all 62 focused tests
passed, including the independently produced HDF5 fixtures, strict export,
and exact scientific output identity.

One before-and-after debug workflow on `micro-ci` matched nine scientific
request digests and 18 native HDF5 payloads across quantification, DE, dense
correlation, and top-k correlation. Each payload was hashed directly and
checked against its sealed digest.
[Request and payload evidence](../../bench/baselines/2026-11-24-hdf5-source-consolidation.json)

### Shared publication and scheduler rules

Ingest and analysis attach shared owners to the artifact record through the
same checked view replacement. Count, ingest, and analysis publication
reserve local metadata and copy space using one calculation. Analysis
view planning fingerprints the bounded manifest encoding as it streams.

The scheduler uses one per-run quantification thread count, and pipeline
completion and progress share the same ingest failure states. Download
progress uses the downloader's actual source selection. A paired run
with one available FASTQ mate and a usable archive now reports the
archive's advertised size.

The batch removed 28 Rust lines, bringing the workspace to 143,242 across
600 files. Formatting, strict workspace Clippy, and 104 focused tests
passed. The syntax-tree audit found no production function over 120 lines.

Before-and-after shared `micro-ci` projects without preprocessing matched
eight request digests and 14 payload digests. With preprocessing, they
matched all 26 trimmed read and HDF5 payload digests and all 12 ingestion
requests. Both runs installed independent read-only shared copies or
reflinks with the same payload digests. The two analysis request digests
in the preprocessing comparison differed only in QC report inputs and the
eligibility dependency. Each request records the digest and byte count of
the complete QC report, including per-run execution reservations.
[Shared workflow evidence](../../bench/baselines/2026-11-24-publication-cleanup.json)

### Stable preprocessing QC evidence

Fresh native preprocessing writes fasterp's runtime options, batch-window
observations, estimate, and reservation to `parameters.resource_execution`
in the sealed preprocessing manifest. The sealed QC report carries the QC
data. Bypass error text remains in the manifest. The eligibility and
analysis request paths still authenticate the complete QC report.

Two independent `micro-ci` projects per build shared a store. The first
project used a 6 GiB memory pool and the second used 1 GiB. In the earlier
build the six QC report digests differed across projects and the second
project refitted DE and correlation. The updated build produced the same
six sealed report digests and 14 scientific request digests across both
projects. The second project reused both analysis results. All four
trials matched 26 trimmed-read and native HDF5 payload digests and all
QC values after excluding the earlier reports' execution block.

The compact-memory regression reproduced the exact QC report with two
different native batch sizes. The long-read calibration read the relocated
reservation from the manifest and recorded two decoder opens and a claim
of 2.36 times peak RSS. Formatting, strict workspace Clippy and 77
focused tests passed.
[QC digests, shared reuse and calibration](../../bench/baselines/2026-11-24-preprocessing-qc-identity.json)

### Catalog and FASTQ staging cleanup

Job stages and output groups use the existing catalog label definitions for
display and parsing. APFS clones and ext4 anonymous links share staging
directory and read-only file checks. Download staging builds one set of
file witnesses for publication and FASTQ validation. The validation scan
still checks pairing, identifiers and the complete encoded bytes. The exact
sizing scan also records the packed sequence bounds used for admission.

The batch removed 45 Rust lines across ten files. The syntax-tree audit
found no production function longer than 120 lines. The debug `micro-ci`
counter gate recorded one decode and one hash pass per FASTQ, zero temporary
write bytes, and zero private HDF5 copies. Four loopback downloads passed
the memory check at 1.79–3.13 times peak RSS, including the 16-lane read group
and the 9 MiB shared archive.

Formatting, strict workspace Clippy and 498 focused macOS tests passed.
Strict storage and ingest Clippy and 66 focused tests passed on local
Ubuntu ARM64. Both platforms reproduced the committed scientific outputs.

### Publication and cleanup fixtures

DE and correlation share the bounded scientific manifest writer and its
verified output witnesses. Correlation parses producer manifests directly
from the witnessed reader. Prepared generation commits use the checked
entry point. The file-trash tests reuse the generation fixtures and the
cleanup suites share a bounded wait for maintenance or writer access.
[Publication API decision](../../docs/adr/0044-use-the-canonical-publication-entry-points.md)

Ubuntu exposed a lineage fixture that gave the consumer ownership of the
entire project, including the producer file under test. The fixture now
scopes ownership to the consumer payload. A cleanup fixture also used an
empty busy report as though collection had run. It waits for collection
when it needs to inspect entries and still checks for busy reports in
the tests that deliberately hold a pin or an active writer.

The batch removed 35 Rust lines, bringing the workspace to 143,909 across
600 files. The syntax-tree audit found no production function longer than
120 lines. Formatting and strict workspace Clippy passed. All 95 generation
tests and both scientific output-identity tests passed on macOS ARM64 and
local Ubuntu ARM64. The focused macOS shared-store, analysis-request, CLI
analysis and native-analysis integration tests also passed.

### Shared FASTQ reader completion

Quantification and preprocessing finish their FASTQ streams through the
same operation. It resolves the input readers' typed errors before accepting
an engine result, preserves the exact sizing retry when the current
reservation cannot grow, and verifies complete lane consumption and paired
read identities before publication. The streaming reader carries the retry
reason in the same error it records for the engine.

The ingest tests use one default FASTQ capture fixture. The CLI admission
tests also share resource configuration setup across download,
preprocessing, and quantification. The combined batch removed 111 Rust
lines, bringing the workspace to 143,829 lines. The syntax-tree audit found
no production function over 120 lines.

Formatting, strict workspace Clippy, and 212 focused tests passed on
macOS ARM64. All 203 focused tests passed on local Ubuntu ARM64. Both
platforms reproduced the committed scientific outputs.

### Retire the project blob mirror

New project catalogs omit the mirrored blob tables. A project records each
ordinary shared link on its artifact row and each retained shared view in
its validated association. The store's owner catalog governs retention and
collection. The project transaction writes artifact links and generation
completion together, and the store finalizes ownership after that commit.
[Catalog decision](../../docs/adr/0045-retire-the-project-blob-mirror.md)

The rollback fixture checks that a shared artifact link appears inside the
project transaction and disappears if completion fails. Retained-view
tests and the migration crash test share project creation and blob cleanup
options. The batch removed 153 Rust lines. The workspace now contains
143,699 Rust lines, 529 above the starting baseline.

Three alternating `micro-ci` trials per build published quantification,
DE, and top-k Pearson correlation, then reused those results from a fresh
project. The benchmark isolates each project's input files so parallel
fixture setup cannot change a source inode's observation. All runs matched
eight scientific request digests, 14 independently hashed native HDF5
payloads, and 14 committed owners per project. Reuse manifests confirmed all
eight requests came from the prior project. Median SQLite statement starts
fell from 5,558 to 5,515 for publication and from 6,022 to 5,981 for reuse.
[Shared publication and reuse measurements](../../bench/baselines/2026-11-24-project-shared-blob-mirror.json)

Formatting and strict workspace Clippy passed. Focused storage, ingestion,
and CLI tests passed, including transactional rollback and retained-view
crash recovery. macOS and local Ubuntu ARM64 reproduced the committed
scientific outputs. The syntax-tree audit found no production function over
120 lines.

### Identify the current project catalog

The new project catalog uses SQLite application ID `RNAP` and version 1.
Initialization commits the markers, schema and project row together.
The fresh schema omits the 26-entry migration ledger, four placeholder run
columns, the historical run-label archive and the unused artifact blob index.
Earlier development catalogs require their producing build for export.
[Catalog decision](../../docs/adr/0038-initialize-the-current-project-catalog.md)

Matched debug builds on macOS wrote 487,424 and 466,944 catalog bytes for a
fresh project. Initialization prepared 80 and 76 SQLite statements. Empty
status prepared 57 for both. The earlier build opened its catalog, and the
new build returned a typed format refusal. Its catalog digest stayed identical.
SQLite created an empty WAL and its companion shared-memory file while
opening the earlier WAL-mode catalog read-only.
The batch removed 59 Rust lines. The workspace is 470 lines above `eefa547`.

Catalog tests cover initialization rollback, format refusal, cached reader
revalidation, and rejection of historical run-state writes. The current
retained-input driver uses private FASTQ and SRA projects from the same
build. Its historical qualification receipts remain available.

Formatting, strict workspace Clippy, and 295 focused Rust tests passed on
macOS, including the exact scientific pipeline replay and retained-view
lease recovery. Seventeen catalog tests and both exact output tests passed
on local Ubuntu ARM64. Four download and four preprocessing publication
calibration cases passed on macOS with the revised fixture inserts.

### Write the quantification manifest once

Native quantification and shared-result reuse write the compact manifest with
its reference binding and return the digests of the three outputs. Publication
reads the input lineage through the verified artifact reader, checks the
producer's two payload digests, and seals the original manifest. The focused
tests exercise cancellation, equal-length replacement, and manifest growth.

A paired macOS `micro-ci` comparison matched all six scientific request
digests, reference digests, and independently hashed abundance files. Both runs
decoded the 12 FASTQs once, recorded 44 whole-file digests, and made zero private
HDF5 copies. Formatting, strict workspace Clippy, and 50 focused quantification,
publication, output-identity, shared-result, and recovery tests passed. The
batch removed 21 Rust lines.

### Share admission and retain sealed quantification digests

Quantification, DE, and correlation resume shared results through one
atomic admission path for the source and the next phase. Quantification
retains its idle-index pressure relief during memory waits. The concurrent
reuse test exercises this entry point and checks that the waiting job holds
no partial allowance.

Current count reconciliation uses the sealed generation's original digests
when restoring registrations. The three outputs are authenticated before
creating shared owners. The same-size replacement and manifest growth
tests cover both fresh publication and reconciliation.

Quantification sizes its first publication inspection from the project
row. The complete run publication plan is captured under that allowance and
rechecked after the final capacity wait. In three trials per debug build on
macOS ARM64, fresh `micro-ci` quantification at 144 MiB used 2,019 SQLite
statement starts per command excluding periodic ownership probes, down
from 2,211. All six libraries matched the scientific requests, reference
digests, and independently hashed abundances. Resetting the run states and
rerunning reconciled all six original heads without a FASTQ decode. Within
each trial, abundance and run statistics digests matched before and after
reconciliation.

Formatting, strict workspace Clippy, and 80 focused tests passed, including
the exact scientific replay. The low-memory refusal fixture now uses a
104 MiB pool for the initial refusal and 144 MiB for refusal at a late
10 MiB header. It checks zero and one decoder opens, respectively. The
batch removed 26 Rust lines.
[Publication and reconciliation measurements](../../bench/baselines/2026-11-24-quant-publication-admission.json)

### Consolidate cleanup and configuration observations

Committed generation collection, unpublished collection, and file cleanup
share report construction, retention-window validation, and acquisition of
the exclusive maintenance catalog. CLI tests check the version field for
each report. Reference preparation and downloads share the capture and
verification of the catalog and on-disk settings that select their sources.
Typed catalog configuration reads use one storage accessor.

The unused `KALLISTO_DIR`, `ABUNDANCE_TSV`, and `TRASH` catalog roles were
removed. Native quantification registers HDF5. External TSV imports use
their explicit declaration and per-run abundance role. Scientific reference
tests exercised that import path, and the exact output-identity test passed.

Cleanup fixtures now wait for a successful lock or migration before checking
the published state. An initial parallel run failed three storage fixtures
that had assumed immediate availability. With those fixtures using the
existing busy retry, all 100 targeted storage tests passed in parallel.
Strict workspace Clippy and 246 focused tests passed. The batch removed
26 Rust lines, and the production function audit found none over 120 lines.

### Share run creation and cleanup reporting

The resolver, benchmark project setup, and test fixtures share the constructor
for new run records. The resolver still fills its observed study and sample
identifiers, instrument information, remote files, and metadata. It passes
the parsed layout and initial state to the constructor. Catalog row decoding
loads the stored values directly.

Retained-view tests share generation publication for input, reference, and
numerical fixtures. The fixtures still exercise registered payloads, sealed
unregistered files, and project-local metadata. Shared and project collection
use one options type, and file, generation, and unpublished cleanup share
CLI report and error handling.

Formatting, strict workspace Clippy, and 180 focused tests passed, including
exact scientific replay. The resolver's archive-calibration fixture remains
opt-in. The batch removed 111 Rust lines and the production function audit
found none over 120 lines. Both debug `micro-ci` counter gates passed.
Quantification decoded the 12 FASTQs once each, and DE made zero private
HDF5 copies.

### Share producer checks and manifest writing

DE and correlation verify producer files through one SHA-256 witness map.
Duplicate witnesses must agree on the file contents. The final manifest
writer binds both stages to their scientific request and reuses the verified
files when recording outputs. Shared-result discovery sizes HDF5 inspection
and checks the declared output inventory through common routines.

Extraction and consumers of retained extraction output use one check for
the current download head, preference, run layout, and request digest.
The archive owner checks the captured request once and revalidates the
current selection during publication.

Formatting, strict workspace Clippy, and 83 focused tests passed, including
exact scientific replay, shared module publication, and SRA restart and source
ownership cases. The `matrix-ci` shared-result calibration matched producer
request and HDF5 output digests. The DE and correlation claims fit at 4.38
and 3.42 times peak RSS. The batch removed 28 Rust lines.

### Retire duplicate abundance fixtures

Synthetic matrix benchmarks and declared-import CLI fixtures now write only
the abundance TSV their consumers read. The pinned matrix manifest drops 200
redundant abundance HDF5 entries. Cleaning the four local matrix caches
removed 356 checksum-verified files totaling 693,097,932 bytes.

The R reference workflows share abundance and transcript-map fixture setup.
Download, quantification, and reference preparation share the subprocess
fixture that cancels a waiter while a competing command remains queued. It
checks the sole reservation before and after cancellation, then releases
capacity so the surviving command can publish.

The batch removed 165 Rust lines. Formatting, strict workspace Clippy, 44
focused integration tests, and both benchmark-runner tests passed. The
integration tests include exact pipeline output identity, native HDF5
quantification, and all 23 scientific reference tests. A freshly generated
`matrix-ci` matched all 14 stable checksums and ran DE and top-k correlation
using only TSV abundance inputs.

### Remove unused shared catalog fields

Schema 6 removes two archive tables, the archived import identifier, and
the owner fields for retired representations. Current owners use project
artifact and generation identity. Collection reconciles the owners of a
blob on one connection and keeps the hold for previously unindexed bytes.

In a paired macOS debug comparison, empty-store initialization used 30
SQLite statements and 56 KiB at schema 6, down from 32 statements and
72 KiB at schema 5. Both commands reported an empty store. An applied
cleanup refused a schema-5 store containing an archived receipt and blob.
The catalog and payload SHA-256 values matched before and after refusal.

Formatting and strict Clippy passed. The 96 focused tests covered shared
store copy recovery, accounting, retained views, shared analysis and
correlation, and exact pipeline replay. The batch removed 55 Rust lines.
[Shared catalog cutoff](../../docs/adr/0039-initialize-the-current-shared-catalog.md)

### Share final analysis publication and reuse provenance

Normalization, DE, and correlation use the same final publication method to
write and register the request descriptor, record completion, and publish the
settings with the generation. DE still records contrasts in the commit
transaction. Each command retains its completion event and output count.

Shared count and analysis manifests use one method to record the producer's
original timestamps and relabel the local manifest. Admission tests check
the exact blocking reservation through the same helper. The frozen-request
tests exercise rejection and cancellation through the generic reader, with
separate tests for DE's result key and the correlation model's float values.

Formatting, strict workspace Clippy, and 93 focused tests passed. The tests
covered shared reuse, publication rollback, and exact pipeline output replay.
The batch removed 34 Rust lines.

### Retire converter scratch handling

The current download size limit follows the managed project roots. Files
left by the retired development converter appear as unindexed in full
storage reports. File cleanup still excludes the retired directory. Scientific
readers use their regular format and provenance checks. Storage accounting
classifies each path from borrowed components.

Five paired macOS debug trials reported the same categories and byte counts
for 12,000 current paths. Median wall time was 0.162 seconds before and
0.156 seconds after. The retired fixture moved to the unindexed category
with its original bytes.

Formatting, strict workspace Clippy, and 78 focused tests passed, including
exact pipeline replay. The old namespace-specific input test was removed
with that policy. Storage reporting and download admission tests still check
the presence and preservation of retired bytes. The batch removed 154 Rust
lines. [Archived converter behavior](../../docs/codec-scratch-cleanup.md)

### Share command startup and progress events

The `run` command reads resolve, DE, and correlation defaults from the same
argument definitions as their standalone commands. `run` and `quant` share
count preparation, including download reconciliation and reference selection.
`run` validates the success threshold before writing project state.

DE and correlation share their stage event names with the progress command.
The estimate uses durations from completed stages, including DE runs recorded
under the current event names.

Formatting, strict workspace Clippy, and 51 focused tests passed. The tests
covered exact pipeline output replay, dependency recovery, storage admission,
configuration rejection, and progress forecasts. The batch removed 11 Rust
lines.

### Share blob owner registration and retirement checks

Standard and retained-view publication use the same transaction to reserve
the prepared owner. The transaction adds a missing blob row atomically with
the owner, while the exclusive blob lock covers path checks and recovery.
Standard publication uses the state returned by recovery and skips its
separate lookup and immediate transaction. Retained-view publication still
records ownership before moving a trashed payload back to its live path.

Correlation and reference retirement fixtures use the same sequence to
verify trash, restore, selection, purge, and the exact owners per blob.
The two shared-copy crash fixtures wait for a named durable handoff with the
same child-process helper.

Formatting, strict workspace Clippy, all 316 storage tests, and three CLI
integration tests passed, including exact pipeline replay and shared reuse.
The batch removed 21 Rust lines. The syntax-tree audit found zero production
functions over 120 lines.

### Share completed manifests and recovery fixtures

Download, resolution, reference preparation, preprocessing, quantification,
DE, correlation, enrichment, and the export benchmark build their common
manifest fields with one constructor. Each stage still supplies its own
typed parameters, artifact lists, and notes. Native preprocessing and the
explicit bypass share the final manifest writer and tool version. The
native path passes its existing metadata allowance to the writer.

The copy tests share their inode-substitution fixture across file verification,
two-name verification, and append. Each case still verifies its own operation
refuses the substituted inode. The archive fixtures share lease observation,
source policy changes, and checks that another library can finish while the
interrupted archive attempt is still pending.

Formatting, strict workspace Clippy, and 178 focused tests passed, including
exact pipeline replay, quantification retention, and archive owner recovery.
The archive lookup calibration remains opt-in. The batch removed 77 Rust
lines. The syntax-tree audit found zero production functions over 120 lines.

### Share native HDF5 layout and label handling

Matrix and sparse-edge readers check the numerical type, logical extent,
and chunk geometry through one implementation. DE tables and quantification
share the bounded label reader and the writer for UTF-8 offsets and bytes.
Short table labels are fetched in contiguous spans. Long fields still poll
for cancellation between byte windows.

Across five paired macOS debug trials, the median TSV export time for a
200,000-row DE table fell from 0.703 to 0.382 seconds. The HDF5 writer and all
TSV exports produced identical SHA-256 digests. The export estimate was
16.29 MiB against 6.23 MiB peak RSS on a separate revised run, or 2.61 times
the peak. [Export measurements](../../bench/baselines/2026-11-24-native-table-label-batches.json)

Formatting, strict workspace Clippy, 35 format tests, and 26 integration
tests passed, including exact pipeline replay and native export. The Python
HDF5 and AnnData snippets passed. The R snippet was skipped because
`Rscript` was unavailable on this host. This batch added 36 Rust lines.

### Retire single-choice settings

ENA resolution, reqwest transfers, kallistors quantification, and VST are
fixed choices. Remove the four project settings and `quant --engine`. The
download worker uses the effective source preference and concurrency in the
project configuration. Scientific requests still record the tools and
transformation used.

Strict workspace Clippy and 145 focused tests passed. The archive lookup
calibration remains opt-in. Paired before-and-after `micro-ci` runs matched
eight scientific request digests and 13 HDF5 payload digests across
quantification, DE, and dense correlation. The batch removed 255 Rust lines.

### Share reference preparation and payload paths

The CLI, benchmark and ingest tests call reference preparation directly.
Local references skip HTTP client construction. Remote reference lookups
and ENA resolution use the same client builder. Reference publication and
reuse share the ordered payload paths and artifact kinds. The CLI compares
selected paths without converting them to owned strings.

Project membership uses one registration loop for sample selectors and
predicates. FASTQ and archive restoration checks share the same catalog lock
and query path.

Strict workspace Clippy and 102 focused tests passed. The optional archive
lookup calibration was ignored. Paired `micro-ci` runs matched nine stage
requests, 18 payload SHA-256 digests and the selected reference fingerprint.
Both runs reused the selected reference. The six `rnaa add` input types
produced identical command output and catalog rows in registration order.
The batch removed 57 Rust lines. The function audit found none over 120 lines.

### Index protected paths during unpublished cleanup

Unpublished cleanup checks parent directories and the matching path range
for each candidate. Committed and unpublished cleanup share path inspection
for sealed inputs, bindings and retained receipts. The graph matches receipt
digests in one pass over committed generations. Missing producers still hold
cleanup. Ordinary registered files protect their paths and aliases.

In five paired macOS ARM64 debug trials, previewing 512 protected attempts
with 4,096 unrelated registered inputs took a median 0.165 seconds, down from
0.977. Both previews held every candidate for the same path reference. In a
separate disposable project, an applied cleanup trashed all 32 unrelated
failed attempts and preserved all 64 registered read files. New catalogs
omit the two retired lineage-import tables.

Strict workspace Clippy and 130 focused tests passed, including cleanup
recovery and exact scientific replay. The batch removed 27 Rust lines.
[Measurements](../../bench/baselines/2026-11-24-unpublished-reference-cleanup.json)

### Export plain and annotated tables in one read

Native HDF5 matrix and DE table readers share a delimited writer. When both
exports are selected, the reader emits each label and numeric value to both
writers. Each output keeps its own disk limit, row width and recorded digest.

On macOS ARM64 debug builds, exporting a 16,384-gene by 128-sample matrix
to TSV took a median 1.262 seconds, down from 1.517. CSV took 1.268 seconds,
down from 1.530. Both formats and both DE table projections matched their
before-build bytes. The new matrix reservations were 3.40–3.52 times peak
RSS. The DE table cases were 2.26 times peak RSS.

Strict workspace Clippy and 83 focused tests passed, including exact
scientific replay. This batch added 69 Rust lines, including the paired
writer and its verification. [Measurements](../../bench/baselines/2026-11-24-paired-delimited-export.json)

### Share file artifact construction

Transfer, extraction, quantification, and storage use one constructor for
an artifact with an existing SHA-256 digest and byte count. Publication
and recovery use common operations for copying a witness to a new path
or assigning a new role. Catalog reads share the conversion from a
registered artifact to a verified input and the decoding of stored enum
values for artifact kinds and project stage states.

The batch removed 83 Rust lines across production code and fixtures.
Formatting, strict workspace Clippy, and all 329 focused tests passed.
The integration checks included exact pipeline output identity,
shared-result reuse, download workers, SRA workflows, and custom-matrix
export.

### Share analysis inputs and prepare correlation metadata once

DE and correlation carry the effective settings, selected reference and
QC snapshot in one owned context. The context attaches the same input
evidence to analysis requests and supplies the checks used by local reuse
and publication. Reference validation and catalog transactions retain their
existing order.

Correlation determines the size of its effective configuration once for both
startup and admitted metadata preparation. Both custom matrices and selected
DE matrices use the common file verification at the end of preparation.
Preparation returns the resource handle when it needed to open one, and the
selected runs pass directly into publication.

The batch removed 63 Rust lines. Formatting, strict workspace Clippy, and
68 focused tests passed, including exact science replay, resource waits,
historical and shared reuse, and custom-matrix export. In four correlation
metadata calibration cases with 24–192 samples, reservations were
4.21–6.84 times peak RSS. All 16 file digests matched the recorded calibration
outputs. [Recorded outputs](../../bench/baselines/2026-11-23-correlation-metadata-calibration.json)

### Share cohort and admission checks during export

Current-admission exports use the cohort already captured in the QC
snapshot. During planning, one verified scientific request provides
the cohort, eligibility and reference identities for each selected
generation. Cohort-only exports still capture membership independently
and do not inspect current QC or reference evidence.

The shared guard verifies the chosen evidence at planning, before export
publication, and inside the publication transaction. Design and request
validation still run at their existing levels. Export fixtures use the
existing helper to update both the disk and catalog configuration.

Across three paired macOS ARM64 debug runs on `matrix-ci`, median SQLite
statement starts fell from 664 to 579 for current-admission export and
from 1,073 to 989 for full current validation. Cohort-only export had a
median of 258 starts in both builds. All 17 payloads and the validation
proofs matched in every run. Formatting, strict workspace Clippy, and
54 focused tests passed, including scientific output replay and survey
publication. The batch consolidated one Rust module and added two lines
overall.

### Share bounded TSV parsing in gene selection

The full scan and selected-row reads use the same bounded TSV parser.
The selected-row reader stops after one record and checks its column count
before releasing it. Each selected row stores the source position as a byte
offset for TSV or a row index for HDF5. Both sources still verify the
selected row digest before using its values.

The batch removed 60 Rust lines. Formatting, strict workspace Clippy,
and all 72 focused tests passed. They covered cancellation, quoted fields,
BOM-prefixed IDs, unterminated records and exact scientific output replay.

### Share output contracts for DE and correlation reuse

DE fitting and reuse use the same output kinds and filenames for matrices,
size factors, and contrasts. Correlation uses its typed output list for
source validation, disk sizing, copying, and publication. The two stages sum
registered file sizes with the same checked calculation.

The batch added six Rust lines, including the DE publication estimate change.
Formatting, strict workspace Clippy, and
52 focused tests passed, including exact scientific output replay, historical
reuse, and shared publication and rollback.

### Use the frozen correlation model throughout adjustment

Adjustment tests now use the production frozen-request path. After writing
the adjusted matrix, the CLI uses that same admitted model to calculate the
degrees of freedom for correlation and module statistics. Both the adjusted
matrix and model file are protected before network computation.

Selection and adjustment reuse their planned resource details when recording
admission. The DE, annotation, and module integration fixtures share the
checks for a capacity wait, cancellation, and input changes before admission.
They still verify that failures preserve their prior published generations.

The batch removed 66 Rust lines. Formatting, strict workspace Clippy, and
97 focused tests passed, including exact scientific output replay.

### Share scheduler admission and request verification

The quantification scheduler keeps one entry per run for attempted stages.
Preprocessing and quantification reuse the same readiness and worker-limit
checks. The worker join order and run state transitions still use the existing
stage and lease rules.

The scientific request catalog decodes the typed request directly and
computes the request and policy digests from one canonical JSON value.
Both encodings check the owning fence at bounded byte intervals. The policy
digest uses an empty input list, and the catalog envelope validates its
fields during deserialization.

Paired macOS ARM64 debug runs on `micro-ci` matched all six abundance files
and seven catalog request rows for quantification alone. With preprocessing
enabled, both builds matched the six abundance files and 13 request rows.
The comparisons covered complete stored request JSON, both digests, job
outcomes, and decoder counts. Formatting, strict workspace Clippy, and 155
focused tests passed, including exact scientific output replay. The batch
removed 13 Rust lines.

### Share analysis invalidation and bounded catalog reads

One catalog operation resets analysis stages after changes to counts,
downloads, the active cohort, the reference, or QC evidence. It retains the
caller's scope. Fresh or reattached counts can create pending stages.
Input invalidation resets existing stages, and a reference status check
resets completed stages only. The state and reason are written together
within the originating transaction.

Inspection, shared copy intents, and retained-view receipts check borrowed
SQLite text against the admitted byte limit before decoding. Read-only
catalog opening and source revalidation use the same project identity
query. Copy and retained-view readers decode identities from the checked
cells without copying intermediate JSON strings.

Three paired macOS ARM64 debug `micro-ci` runs with one quantification
worker and one mapping thread saved 24–26 SQLite statement starts and
10–13 preparations per command. Each pair matched all six independently
hashed abundance files, seven request and policy digests, and all stage
states and reasons. The four-CPU default-worker trial matched the same
outputs and used 32 more statement starts. The batch removed six Rust lines.
Formatting, strict workspace Clippy, and 147 focused catalog, download, and
CLI tests passed, including exact scientific output replay.

### Share input restore checks and run publication fixtures

An input restore checks the run, its current source selection, and its
active registrations once. It checks selected generation ownership once
for each distinct producer. Every original path still has to match the
cleanup receipt, and the complete operation still restores together.
Cleanup requires the local registration and receipt to agree on SHA-256.
Publisher MD5 remains part of download and reference verification.

Three paired macOS ARM64 debug trials cleaned and restored two original
and two trimmed FASTQs for one `micro-ci` library. Restore used 11 fewer
SQLite statement starts and two fewer preparations in each pair. The four
restored files and the abundance HDF5 independently matched their
registered sizes and digests across builds.

Download, preprocessing, and quantification share their crash fixture
preparation and recovery checks. Each still exercises the files, sealed,
transaction, and committed boundaries. The batch removed 57 Rust lines.
Formatting, strict workspace Clippy, and 126 focused tests passed, including
exact scientific output replay.

### Share the blob publication path and fence

Single-file registration now uses the batch publisher's path, digest, and
ordered lock checks. Its source path must fit the UTF-8 artifact record.
Copy recovery and view installation pass one fence through descriptor
verification and bounded copying. Download and extraction publishers join
their protected directory check to that fence. Long reads use its polling
interval, and filesystem and catalog publication boundaries force a check.

The authenticated reader polls between bounded reads, so the retained-view
crash fixture can still stop after a partial write. The isolated rerun and
the final grouped crash checks passed after an initial readiness timeout.

Paired macOS ARM64 debug runs covered four loopback download cases and
reproduced all 36 payload digests, including 33 independent shared views.
Whole-file digest counts matched in each case. The 16-lane shared case
made 920 catalog ownership checks, up from 856, and took 5.07 seconds,
up from 4.94 seconds in this pair. Formatting, strict workspace Clippy,
and 112 focused tests passed across the validation runs. The batch removed
170 Rust lines.

### Reuse recorded copy state during publication

Stable blob rows take the read-only inspection path. Pending restore,
trash, and deletion operations use the publishing job's fence during
verification and check it before filesystem and catalog changes. The
restore test confirms cancellation leaves the retained file and its pending
intent available for retry.

Fresh copies carry forward the staging identities recorded under the blob
lock. Recovery still reads and validates the durable intent. Completion
checks the fence before removing a staging directory and again after
authenticating the final file, before changing its permissions.

Three paired macOS ARM64 debug trials matched all 36 payload digests and
verified 33 independent shared views and their committed owners. In the
16-lane shared case, median SQLite statement starts fell from 5,364 to
4,975, preparations from 3,386 to 2,999, connections from 391 to 327, and
ownership queries from 921 to 855. Whole-file digest counts matched. The
median elapsed time was 5.10 seconds before and 4.02 seconds after, with one
of three pairs slower. The shared 9 MiB archive used 12 fewer statements
and two fewer ownership queries in every pair. Both local-only cases had
identical statement and ownership query counts. All runs met the existing
memory admission bounds.

Formatting, strict workspace Clippy, and 81 focused tests passed, including
crash recovery and exact scientific output replay. The batch added 38 Rust
lines, including the cancellation test.

### Share ingest generation selection and QC writes

Quantification resolves the selected download, extraction, and count heads
for a run in one catalog query. All three use the existing seal checks and
generation pin. Reference and download paths share their manifest layout
construction. Run input recovery uses the same FASTQ and SRA selector as
cleanup.

Fresh preprocessing and historical reuse read the registered QC report
through one entry point. Those paths and QC reevaluation record a changed
eligibility decision and its QC row in the same catalog write. The rollback
test verifies that the row, eligibility head, and event persist together.

Three paired macOS ARM64 debug runs on `micro-ci` matched all six abundance
files and request digests in each mode. Preprocessing also matched the six
preprocessing requests, twelve trimmed files, six QC report digests, and
normalized QC rows. Run states and FASTQ decoder counts matched. Median
SQLite statement starts fell from 2,072 to 1,976 for quantification alone
and from 4,074 to 3,972 with preprocessing. Both modes opened 18 fewer
connections. All runs passed the memory admission bounds. Median wall time
was 2.60 to 2.58 seconds for quantification and 13.81 to 13.91 seconds with
preprocessing.

Formatting, strict workspace Clippy, and 164 focused tests passed across
the batch. The final report-construction change passed the QC, retention,
and exact output checks again. The batch removed 67 Rust lines.

### Share generation selection and batch artifact registration

Fresh and historical publication use one catalog operation for superseded
registrations, the selected head, and its input binding. Publication,
quantification recovery, and input restore register artifact groups under
one ownership check. Each insert checks its canonical path against retired
generations. The rollback fixture confirms that a retired alias as the
second member leaves the entire registry intact. Fresh generation inventories
reuse prepared statements for files and dependency edges. Historical
selection compares bounded catalog fields before committing reuse.

Three paired macOS ARM64 debug trials produced the following medians.

| Case | SQLite statement starts | Preparations | Wall seconds |
| --- | ---: | ---: | ---: |
| 16-lane shared download | 4,976 → 4,912 | 2,999 → 2,902 | 5.084 → 4.887 |
| Fresh normalization | 790 → 777 | 448 → 423 | 1.452 → 1.496 |
| Historical normalization | 485 → 469 | 304 → 289 | 0.216 → 0.213 |

All 36 download digests matched, including 33 independent shared views with
committed owners. Fresh and historical normalization matched the scientific
request and four HDF5 digests. The history trial switched to DE and then
selected the original normalization generation. Its active registrations
matched that generation's catalog inventory. Whole-file digest counts
matched in all cases.

Formatting, strict workspace Clippy, and 224 focused tests passed, including
crash recovery and exact scientific output replay. The batch added 15 Rust
lines, including the rollback assertion.

### Share native matrix planning and pass verified sources to analysis

Selection and adjustment share native expression-matrix sizing, the input
and writer memory estimate, and canonical output path checks. Adjustment
returns the published matrix path. The network reads its authenticated
matrix, and module validation and execution read the inputs from the admitted
plan. The sample and gene IDs are checked in the written matrix.

Quantification estimates packed memory directly from the streaming bounds.
Its tests exercise the same estimator used in mapping. The import and
correlation property tests share their seeded fixture generator.

The macOS ARM64 debug replay matched the resource estimates exactly for
selection, adjustment, module enrichment and all six quantification runs.
The seven scientific requests and 21 payload digests matched. Both builds
reported zero private HDF5 copy bytes and zero decoded scratch bytes.
[Replay and estimates](../../bench/baselines/2026-11-24-matrix-quant-planning-consolidation.json)

Formatting, strict workspace Clippy and 240 tests passed, including the
scientific reference tests and exact tiny-pipeline output checks. The
batch removed 131 Rust lines.

### Share native quantification result validation

Current, historical, and cross-project quantification reuse share the
producer manifest and output identity checks. Native generation and shared
copies use the same output paths. Current reuse passes the verified artifact
witnesses directly to publication.

Three paired macOS ARM64 debug trials matched all six request digests,
abundance HDF5 digests, and run statistics apart from fresh-run timestamps.
Current reuse kept all six generation IDs. The second project reused all six
results with byte-identical payloads. SQLite statement starts and digest bytes
matched. Median wall times were 3.115 to 3.127 seconds for fresh runs, 0.110
seconds for current reuse in both builds, and 1.118 to 1.177 seconds for
cross-project reuse.
[Paired trials](../../bench/baselines/2026-11-24-quant-result-contract.json)

Formatting, strict workspace Clippy, and 84 focused tests passed, including
the exact tiny-pipeline replay. The batch removed 46 Rust lines.

### Share the abundance table reader and saved request checks

External abundance declarations and count import use the same TSV header
validation and reuse one CSV record buffer. Declarations still check the
exact transcript set and integer lengths against the reference. Analysis
can read single-library tables without a length column. Native and external
count manifests and shared analysis manifests use the same saved-request
decoder and digest check.

Three paired macOS ARM64 debug trials at 12 samples and one at 48 samples
matched all 60 declaration requests and abundance digests, both normalization
requests, and all eight output matrix digests. Peak normalization RSS fit
within the same reservations in both builds at 3.98–4.16× measured peak.

| Cohort | Declaration seconds | Normalization seconds |
| --- | ---: | ---: |
| 12 × 8,000 transcripts | 0.369 → 0.377 | 0.711 → 0.748 |
| 48 × 50,000 transcripts | 9.268 → 9.527 | 9.457 → 9.808 |

Declaration time is the sum of the per-manifest measurements, including
reference index loading. The 48-sample timings are from one paired trial.
[Paired trials](../../bench/baselines/2026-11-24-abundance-input-contract.json)

Formatting, strict workspace Clippy, and 86 focused tests passed, including
the exact tiny-pipeline replay and shared analysis reuse. The batch added 19
Rust lines, including the reordered-column and invalid-table cases.

### Decode abundance rows using borrowed transcript IDs

The TSV reader resolves column positions from the header once. The text
reader borrows IDs from the current record, and the HDF5 reader borrows them
from the current byte window. Transcript matching borrows the normalized
ID when it can use a slice of the original. It allocates a string when it
has to reattach `_PAR_Y` after removing a version. External declarations
parse physical lengths as decimal integers and reject hexadecimal lengths.

The replay matched all 60 declaration requests and payloads, both
normalization requests, and the eight normalization matrices against the
recorded digests. Times include reference index loading in the declaration
column. The 12-sample figures are medians of three paired debug trials on
macOS ARM64. The 48-sample figures come from one pair.

| Cohort | Declaration seconds | Normalization seconds | Normalization peak RSS |
| --- | ---: | ---: | ---: |
| 12 × 8,000 transcripts | 0.397 → 0.354 | 0.785 → 0.716 | 57.8 → 58.0 MiB |
| 48 × 50,000 transcripts | 9.791 → 8.836 | 9.583 → 9.314 | 119.7 → 103.8 MiB |

Reservations remained within the calibration bounds in every trial. The
48-sample reservation changed by 384 bytes.
[Paired trials](../../bench/baselines/2026-11-24-borrowed-abundance-input.json)

Formatting, strict workspace Clippy, and 94 focused tests passed, including
the scientific import reference cases and exact pipeline replay. The batch
added 41 Rust lines.

### Reuse verified unpublished cleanup receipts during recovery

Unpublished cleanup carries its verified receipts through recovery under the
maintenance lock. It updates a receipt in memory after its catalog transition
commits and reloads the catalog after marking new trash. The purge plan is
formed before that marking step, so a zero-day window still protects new trash
for its first invocation. Restore checks that exactly one pending receipt was
removed before reporting success.

One crash test worker now handles download, preprocessing, quantification,
DE, reference publication, and input retention. The tests still exercise all
23 failure points. Storage tests share temporary project setup.

Three paired macOS ARM64 debug trials at each of 12 and 48 generations
matched cleanup decisions, final catalog states, and all retained payload
digests. The 48-generation medians were as follows.

| Operation | SQLite statement starts | Wall seconds |
| --- | ---: | ---: |
| Move diagnostics to trash | 964 → 864 | 0.873 → 0.874 |
| Check settled trash | 514 → 122 | 0.052 → 0.035 |
| Restore one generation | 512 → 122 | 0.044 → 0.029 |
| Purge expired trash | 1,296 → 1,006 | 0.333 → 0.328 |

At 12 generations, moving diagnostics took 0.231 → 0.238 seconds and purging
took 0.097 → 0.104 seconds. The trials left unindexed diagnostics untouched.
[Paired trials](../../bench/baselines/2026-11-24-unpublished-cleanup-receipts.json)

Formatting, strict workspace Clippy, and 330 storage and CLI tests passed,
including the exact pipeline replay. The batch removed 51 Rust lines.

### Batch generation lineage catalog lookups

Lineage discovery looks up indexed file owners in batches of up to 256
inputs. It still checks canonical paths, exact file identities, ambiguous
ownership, and each producer's seal. Publication and cleanup verify the
expected producer seals and file rows in batches of up to 256 dependencies.
SQLite uses the file identity index for discovery and the generation and
path indexes for verification. Cleanup shares the QC decision reader with
analysis and rejects missing or unrelated decisions.

Three paired macOS ARM64 debug trials at 12 samples and one at 48 samples
matched both normalization requests, all eight matrix digests, both
dependency sets, and all cleanup decisions. Abundance dependency digests
also matched. The replay compared publication manifest roles and filenames
because manifest bytes include project paths and timestamps.

| Operation | SQLite statements at 12 samples | SQLite statements at 48 samples |
| --- | ---: | ---: |
| Fresh normalization | 1,038 → 999 | 2,844 → 2,698 |
| Normalization reuse | 758 → 722 | 2,417 → 2,274 |
| Cleanup preview | 74 → 62 | 218 → 170 |

The 48-sample reuse run took 0.971 to 0.917 seconds. At 12 samples median
cleanup preview time rose from 0.0175 to 0.0186 seconds. Fresh normalization
time moved by less than 1% in both cohorts.
[Paired trials](../../bench/baselines/2026-11-24-batched-lineage.json)

Formatting, strict workspace Clippy, and 345 storage and CLI tests passed.
The boundary test combines managed and external inputs across batches and
rejects a mismatching indexed size in a later batch. The batch added 51 Rust
lines, including that test.

### Share numerical TSV matrix decoding

Selection, adjustment, and the matrix fixtures share sample-axis and
numerical-row validation. Selection reuses its record and values buffers
through the full scan and selected-row rereads. A malformed or interrupted
row leaves the caller's existing values intact. The bounded input readers
still verify the input stream and the digest of each selected row.

Three paired macOS ARM64 debug trials at each of the first two sizes and one
pair at the widest size produced identical selection matrices, adjusted
matrices, model designs, and resource plans. Both builds stayed within the
memory and output calibration limits.

| Genes × samples | Selection seconds | Adjustment seconds | Selection peak RSS |
| --- | ---: | ---: | ---: |
| 4,096 × 32 | 0.239 → 0.237 | 0.109 → 0.132 | 16.1 → 16.0 MiB |
| 32,768 × 128 | 3.919 → 3.923 | 3.591 → 3.572 | 18.2 → 17.2 MiB |
| 256 × 2,048 | 0.443 → 0.435 | 5.149 → 5.182 | 16.3 → 16.1 MiB |

[Paired trials](../../bench/baselines/2026-11-24-shared-tsv-matrix-rows.json)

Formatting, strict workspace Clippy, and 167 focused tests passed,
including the exact pipeline replay. The batch added 21 Rust lines,
including a test for cancellation and malformed values mid-row.

### Share selected export generations and per-file limits

An export plan stores each selected generation once. Each file points to
its generation and carries its output format, projection and byte limit.
Selection moves verified file records into the plan. The admission
fingerprint covers the file ownership and limits through the write wait.
Survey and design validation use the same selection as the writer.

Four paired macOS ARM64 debug trials per case matched every exported file,
provenance document and manifest entry. The combined CSV checked current
designs. The transcript export covered 48 distinct quantification
generations, with a table and a provenance document for each.

| Export | Matching files | Median seconds | Reserved memory |
| --- | ---: | ---: | ---: |
| Combined CSV with design validation | 19 | 0.253 → 0.250 | 202.0 MiB |
| Transcripts from 48 libraries | 96 | 0.680 → 0.673 | 116.6 MiB |

Peak RSS differed by less than 1 MiB in both cases. Formatting, strict
workspace Clippy, and 47 focused tests passed, including current-request
validation, survey, and the exact pipeline replay. The batch added 16
Rust lines.
[Paired trials](../../bench/baselines/2026-11-24-compact-export-selection.json)

### Share DE inference options with configuration checks

DE requests and the configuration check share one definition of independent
filtering, the Wald threshold, shrinkage, and the reduced formula. The
serialized fields keep their original names and remain at the same level
in both documents. Verification compares the same options to the effective
configuration.

Paired macOS ARM64 debug trials covered default Wald, Wald with a custom
filter and threshold, likelihood-ratio testing, and ashr with Cook's
refitting. All four request digests and configuration records matched.
The 20 numerical files matched their independently computed SHA-256
digests in both builds. Formatting, strict workspace Clippy, and 64 focused
tests passed, including scientific references and exact output replay.
The Rust change added three lines.
[Paired trials](../../bench/baselines/2026-11-25-de-inference-options.json)

### Load project report mapping records together

Project reports read selected quantification seals and their registered
mapping diagnostics in one catalog query. The reader validates inventory and
registration records before saving a mapping witness, and the report still
verifies the file against that witness.

Paired debug trials on Apple M5 rendered the same projects eight times per
binary after warm-up. Markdown bytes, hash volume, and resource reservations
matched in all three cases.

| Report | SQLite statements | Median milliseconds |
| --- | ---: | ---: |
| 6 runs with DE and correlation | 270 → 210 | 107.9 → 106.9 |
| 48 runs with DE and correlation | 690 → 210 | 478.1 → 476.9 |
| 48 runs with quantification only | 565 → 85 | 409.2 → 400.0 |

Peak RSS rose by 0.9 MiB in the last case. Removing one registered mapping
record produced the same empty mapping cell in both builds. Altering that
record's checksum gave the same failure and preserved the previous report.
Formatting, strict workspace Clippy, and nine focused tests passed,
including the public yeast reads and exact output replay. The batch added
49 Rust lines.
[Paired trials](../../bench/baselines/2026-11-25-report-mapping-catalog.json)

### Buffer witnessed JSON decoding

Reports, shared results, and producer checks use one buffered JSON decoder.
The decoder preserves typed I/O errors. Witnessed reads authenticate the
consumed bytes, and optional reuse documents still treat malformed JSON as
a cache miss. Quantification still checks the consumed witness before
accepting the decode result.

Eight paired Apple M5 debug trials per cohort rendered the same selected
quantification, DE, and correlation outputs. Markdown matched byte for
byte, and hash bytes, resource reservations, and median statement counts
matched.

| Cohort | Median wall time | Peak RSS change |
| --- | ---: | ---: |
| 6 runs | 110.8 → 50.7 ms | +0.17 MiB |
| 48 runs | 479.8 → 82.3 ms | +0.22 MiB |

The batch removed six production Rust lines and added two lines to the
reader test to check the malformed-document cache miss. Formatting,
strict workspace Clippy, and 54 focused tests passed, including shared
result reuse, scientific references, and exact output replay.
[Paired trials](../../bench/baselines/2026-11-25-buffered-report-json.json)

### Remove analysis and HDF5 wrappers used only by fixtures

Correlation fixtures build requests through the production input capture
and preparation calls. Export and the catalog tests use one analysis
metadata planner with an explicit cohort option. HDF5 unit tests use the
exporter's bounded cell reader, and independent schema fixtures verify
their IEEE values through the public row reader.

Manifest tests use individual file witnesses to check declared inputs and
outputs. The corruption case keeps the original byte count and checks that
the witness rejects the rewrite. The bounded matrix test now checks the
limit enforced by the reader itself.

Formatting, strict workspace Clippy, and 113 focused tests passed,
including independent HDF5 fixtures, scientific references, and exact
output replay. The batch removed 47 Rust lines across production code
and tests.

### Batch QC catalog checks for analysis

Analysis publication and reuse read the selected QC fingerprints in a
single catalog query. The reader authenticates each decision against its
project and run and checks the descriptor digest before retaining its
fingerprint. The external evidence check compares each observed decision
and count file directly with the frozen cohort.

The 48-sample confirmation used three paired macOS ARM64 debug trials.

| Command | Median SQLite statements | Median wall time |
| --- | ---: | ---: |
| Fresh DE | 1,704 → 1,517 | 736 → 781 ms |
| Fresh correlation | 1,782 → 1,594 | 462 → 455 ms |
| DE reuse | 1,233 → 1,092 | 526 → 529 ms |
| Correlation reuse | 1,334 → 1,193 | 186 → 179 ms |

With QC enabled on six libraries, confirmed median fresh DE time went
from 686 to 665 ms and fresh correlation from 528 to 505 ms. The trial
sets show consistent statement savings and mixed wall times. Every case
matched the DE and correlation requests and all nine HDF5 payloads.
Healthy reuse retained the same generation IDs, and resource claims
matched. Formatting, strict workspace Clippy, and 43 focused tests
passed, including scientific references and exact output replay. The
batch added 18 Rust lines, including fingerprint checks in the existing
eligibility tests.
[Paired trials](../../bench/baselines/2026-11-25-batched-qc-catalog-check.json)

### Skip correlation cache scans on the first run

The correlation lease and generation pin keep local result history stable
through request preparation. When the catalog has no committed candidate,
the command goes directly to fitting. Cache checks for existing generations
use the captured matrix size and authenticate the bytes as before.

Three paired macOS ARM64 debug trials used 12 samples and 2,000
transcripts. The large fixture added 20 KiB group labels to the samplesheet.
The first run on that fixture skipped both cache reservation phases, with
identical reservations in the other phases.

| Case | Median SQLite statements | Median wall time |
| --- | ---: | ---: |
| First run, regular metadata | 851 → 849 | 384 → 380 ms |
| First run, large group labels | 970 → 910 | 670 → 628 ms |
| Reuse, regular metadata | 478 → 479 | 97 → 100 ms |
| Reuse, large group labels | 607 → 608 | 193 → 194 ms |

The first run with large group labels hashed 246,534 fewer bytes. Both
fixtures reproduced the request digest and all four HDF5 payloads.
Repeated runs retained their selected generation IDs and avoided another
model fit. Formatting, strict workspace Clippy, and 52 focused tests
passed, including cancellation, historical reuse, scientific references,
and exact output replay. Production Rust line count stayed flat. The
integration test added six lines checking the first run and subsequent
cache hit.
[Paired trials](../../bench/baselines/2026-11-25-correlation-empty-cache.json)

### Share publication ownership checks and extraction witnesses

Generation admission and ingest publication use the same check for the
owning attempt, project and stage. Retained views use the storage digest
helper. Generation lineage uses one test for missing path components.
The SRA ownership and input cleanup tests share assertions for their
repeated recovery cases.

The extraction stage also carries the admitted request and executable
witness through its private copy and manifest. Removing repeated work
and test setup cut 52 Rust lines in this batch. The six paired trials
reproduced both FASTQ digests and the extraction requests.
Formatting, strict workspace Clippy, and 199 focused tests passed,
including ownership, recovery, and exact output replay.
[Extraction measurements](WP1.md#reuse-the-admitted-extractor-witness-during-the-private-copy)

### Share raw FASTQ roles and cancellation dispatch

Source recovery and payload publication now derive single-end and paired-end
layout from one set of raw FASTQ roles. SRA extraction uses the same ordered
roles when checking its registered output. This keeps the existing lane
count and complete-extraction checks while removing repeated scans and
the temporary role list.

Periodic and forced fence probes share the same dispatch over managed,
deadline, delegated, and joined fences. The force setting is fixed at each
entry point. The dispatch retains the existing probe order, cadence and
error propagation.

### Share project-root and export inspection checks

Generation collection, retained input cleanup, and extraction resolve the
project root through the catalog's canonical path. Extraction passes the
root it checked against the owning catalog into resource accounting.
Reference preparation and quantification build their kallistors request
identity from the same version and lock digest.

Export reruns the same inspection after releasing the inspection
reservation and obtaining its write reservation. It still compares the
new work request and fingerprint before allowing publication.

The macOS ARM64 `micro-ci` counter gate passed with two CPU threads, two
mapper threads, and 224 MiB. All six abundance files matched the prior
SHA-256 digests. The run opened 12 decoders, hashed 8,479,566 FASTQ bytes,
and reported zero index digest bytes and zero decoded scratch writes.
[Comparison baseline](../../bench/baselines/2026-11-25-quant-stalled-decoder-scratch.json)

[Fixture and workspace measurements](WP5.md#share-remote-recovery-and-correlation-fixtures)

### Share the ownership values for a resumed shared copy

Installing a shared copy and completing it bind the same digest, byte
count, staging directory identity, and file identity. They use a common
parameter builder for those values. The catalog still checks the
expected state at each transition, and both transitions retain their
existing file checks and fence polls.

[Fixture consolidation and verification](WP5.md#share-temporary-project-and-input-fixtures)

### Seal scientific requests with borrowed input identities

Request sealing sorts borrowed input identities once and uses the
same ordering for the request digest and catalog record. It converts
the typed parameters to their canonical JSON form without first
round-tripping the complete request through an owned JSON model.
The byte limit, schema check, policy digest and repeated input
identities retain their existing semantics.

Seven paired macOS ARM64 debug measurements per shape covered 12,
512 and 4,096 input identities. In-memory encoding took 12.1–12.4%
less time. The 4,096-input median fell from 45.82 to 40.14 ms.
The exact byte limit passed and a byte less was refused.

Three paired fresh `micro-ci` pipelines reproduced nine scientific
request digests, nine policy digests, all nine stored JSON records,
and 15 registered HDF5 payloads. End-to-end command timings were
mixed. Formatting, strict Clippy and 147 focused tests passed,
including exact scientific output replay and historical selection.
The batch added 28 Rust lines.
[Paired trials](../../bench/baselines/2026-11-25-borrowed-scientific-request-seal.json)

### Keep registered and extracted read proofs separate

File capture and publication now carry only the proof for the chosen
source. The registered path reads the current catalog directly, and
the extracted path retains its admitted extraction guard. Binding
checks after a capacity wait and full publication checks still run
at their existing points.

On macOS ARM64 the in-memory registered source value fell from
1,096 to 200 bytes. The extracted variant holds its 896-byte
extraction proof separately. The publication guard fell from 32
to 24 bytes. The change removed seven Rust lines across the
source and callers.

Formatting, strict Clippy and 87 focused tests passed, covering
raw reads, SRA extraction, retention and restart recovery. Three
paired `micro-ci` runs reproduced the nine scientific request
records and 15 HDF5 payload digests in the previous benchmark.
[Reference digests](../../bench/baselines/2026-11-25-borrowed-scientific-request-seal.json)

### Share job finalization for export, retention and reuse

Export, FASTQ retention, and historical preprocessing and count selection
close attempts through the same job lease method. A stage failure retains
its original error and condition if closing the attempt also fails.
The closing failure appears in the error context. The commands keep their
existing transaction and lease boundaries.

The production and fixture changes removed 172 Rust lines. The workspace
has 142,707 Rust lines across 600 files, 463 fewer than `eefa547`.

One paired macOS ARM64 debug run used the six-library `micro-ci` cohort.
It quantified with preprocessing and FASTQ retention set to `none`, reran
quantification, then ran DE, correlation, and export. Both builds recorded
the same outcomes for 22 attempts and released all resource claims. The
15 stored request records, 15 HDF5 files, and 13 exported data files
matched byte for byte. The five exported provenance copies each matched
their sealed source within the project. Those sources carry per-project
paths and attempt identities.

Formatting, strict workspace Clippy, 130 focused CLI integration tests,
and the storage test for simultaneous stage and job-closing failures passed.
[Paired pipeline evidence](../../bench/baselines/2026-11-25-shared-job-finalization.json)

### Reserve each retained-view owner once

Retained-view migration records the incoming owner and resolves any pending
collection under the same blob lock. Materialization uses the generation
identity already validated by the durable intent. Preview and apply derive
their report entries from the same candidate. Both paths retain the existing
checks for ownership, retired generations, fallback disk capacity and
authenticated bytes.

Three paired macOS ARM64 debug runs used `micro-ci` after quantification
and normalization. Both builds migrated the same 15 payloads, recorded the
same committed owners and preserved each project's original seals and
catalog generation records. All eight scientific request digests and all
15 local and shared payload digests matched across builds.

| Operation | SQLite statements | Connections opened | Median wall time |
| --- | ---: | ---: | ---: |
| First migration | 1,536 → 1,311 | 169 → 139 | 1.366 → 1.313 s |
| Repeat migration | 1,073 → 863 | 110 → 80 | 0.393 → 0.349 s |

The measured cohort had 15 distinct payload digests. The recovery fixtures
also exercise aliases with distinct owners. The batch removed 50 Rust lines
including test fixtures.

Formatting, strict workspace Clippy and 88 focused tests passed on
macOS ARM64. On local Ubuntu ARM64 with ext4, formatting, strict storage
Clippy and 101 focused tests passed. The Ubuntu checks also covered the
recent preprocessing and quantification admission changes.
[Paired migration and platform checks](../../bench/baselines/2026-11-25-retained-view-owner-handoff.json)

### Reuse captured generation metadata during retained-view planning

Each planning scan reads the committed seal and output registry in one
bounded query. Retained-view receipts match the decoded file, its registered
role, and the digests of those documents. Execution still revalidates the
authority under its maintenance guard before recording or installing a view.
Ordinary generation verification and the migration planner use the same
seal-reading code.

Three paired macOS ARM64 debug trials covered the six-library `micro-ci`
cohort and a synthetic correlation generation with 96 distinct edge tables.
Every migration reproduced its payload digests, committed owner records and
selected heads. Both builds preserved each project's original seals and
catalog generation records. All eight `micro-ci` scientific requests
matched.

| Cohort and operation | SQLite statements | Median wall time |
| --- | ---: | ---: |
| `micro-ci`, first | 1,311 → 1,295 | 1.273 → 1.277 s |
| `micro-ci`, repeat | 863 → 802 | 0.367 → 0.351 s |
| 96 files, first | 7,311 → 7,309 | 6.982 → 7.258 s |
| 96 files, repeat | 4,505 → 4,215 | 2.112 → 1.802 s |

The production and fixture changes removed 29 Rust lines. Formatting,
strict workspace Clippy and 184 focused tests passed, including corruption
refusal, process-death recovery and exact scientific output replay. The two
retired-generation fixtures passed again with the final skip-path check.
[Paired planning measurements](../../bench/baselines/2026-11-25-retained-view-metadata-reuse.json)

### Derive native matrix plans from actual labels

DE, dense correlation and expression writers compute dimensions and label
bytes from the same axes. Admission sizes a file from estimated dimensions
when the axes are unavailable. The matrix writer checks the finished
dimensions and enforces its admitted limit.

The paired macOS ARM64 debug workflow quantified six libraries with
preprocessing enabled and FASTQ retention set to `none`, then repeated
quantification, ran DESeq2, and exported top-k Pearson and dense Spearman
correlation. The 16 scientific request records, 14 catalogued HDF5 payloads,
and 15 exported data files matched byte for byte. Each project also verified
five export provenance files against its own source digests.

Formatting, strict workspace Clippy, 745 tests across the affected crates,
and 36 CLI tests passed. One ingest test was ignored by the suite. The CLI
coverage included exact scientific output replay against the committed
digests. The combined batch removed 148 Rust lines.
[Crash fixture changes](WP5.md#share-subprocess-readiness-in-crash-tests)

### Verify selected input bindings with their generation

One catalog query reads the selected binding receipt and the committed
generation it names. Verification checks the receipt digest, output scope,
scientific request and producer dependencies. Retention reuses that verified
generation record to identify the count manifest. Cleanup and reuse commits
validate bindings against the consumer record they already verified.

Count history and recovery use the same verified preprocessing outputs and
report checks. Count history compares the source identities against the
verified preprocessing inputs or their selected binding. Source comparisons
sort identities directly from borrowed file witnesses.

In three paired `micro-ci` trials on macOS ARM64, each debug build quantified
six libraries, switched strand settings, then returned to the initial request
with FASTQ retention set to `none`. It then repeated the original request on
the pruned project. Both builds reselected every original generation and
preserved its seal. The 19 scientific requests, 12 abundance HDF5 digests and
six input binding inventories matched across builds. Reuse and the repeat
opened zero FASTQ decoders in every trial.

| Operation | Median SQLite statements |
| --- | ---: |
| Reattach original counts and remove FASTQ files | 2,309 → 2,189 |
| Repeat quantification after pruning | 953 → 875 |

Formatting, strict workspace Clippy and 582 focused tests passed. The suite
ignored one archive calibration test. A receipt selected under the wrong
output group and a corrupt receipt digest both failed verification. This
batch removed 18 production Rust lines and added 15 lines to the fixture.

### Finish generation cleanup from the verified plan

Committed-generation cleanup uses one verified history snapshot to plan and
complete newly marked retirement, restore and purge work under the maintenance
lock. Moves and purges verify the seal and payload at the filesystem boundary.
Interrupted commands load their durable receipts and enter the same completion
code. Fresh restore and purge use one transaction to mark a group. Status reads
only the receipt fields it displays. Individual-file and unpublished-generation
purge share the verified removal and parent directory sync.

Two paired macOS ARM64 debug trials ran from cloned snapshots of a `matrix-ci`
project at the same path. Each trial had 32 correlation requests and moved
31 generations to trash. It restored one, then retired it again while
purging the 30 previously trashed generations. The final purge removed the
last retired generation. Both builds produced the same cleanup states and
actions and preserved the selected generation. The 32 request records and
128 HDF5 digests matched. Each move and restore reproduced the original seal
and payload file digests.

| Operation | SQLite statements |
| --- | ---: |
| Preview | 122 → 122 |
| Trash 31 generations | 400 → 284 |
| Restore one generation | 255 → 132 |
| Trash one and purge 30 | 491 → 256 |
| Purge the final generation | 249 → 129 |

Formatting, strict workspace Clippy and 348 selected tests passed. The crash
fixture checks that the initial retirement completed before launching the
worker that is killed. The batch added 74 Rust lines.

### Scope download progress to the active cohort

Status and the run scheduler share an indexed lookup for download
registrations of the current runs. Both reuse the normal catalog decoder and
retained-view checks for selected artifacts. The progress calculation uses
the same recent event window and still excludes events from unrelated runs.
Storage migration uses its installed signal guard directly as a typed
cancellation probe.

On macOS ARM64, ten paired debug runs of `status --json` used the same
catalog with 12 current FASTQ registrations and 100,000 unrelated FASTQ and
abundance registrations. The CLI returned identical JSON in all 20 runs,
including 12 completed downloads and 12,354 bytes. The SQLite query plan
searched the run-accession index for the scoped lookup.

| Measurement (median) | Full registration scan | Scoped lookup |
| --- | ---: | ---: |
| Wall time (ms) | 200.2 | 25.3 |
| Peak RSS (MiB) | 71.2 | 34.0 |

Formatting, strict workspace Clippy and 34 focused tests passed. The checks
covered catalog-backed progress, narrower cohorts, retained raw and trimmed
views, migration, and exact scientific output identity. The batch added 26
Rust lines.

### Reuse file witnesses at analysis and publication boundaries

Correlation preflight accepts an existing matrix witness and a fence. The
output-budget fixture captures its witness once for dense, top-k and
threshold output. Shared quantification carries its verified abundance
witness into the same preparation path used by batch publishers. Copy and
crash fixtures use the typed entry point with their original exclusion and
cancellation checks.

The paired shared-store `micro-ci` workflow reproduced 15 scientific
requests, 15 HDF5 payloads, 13 exported data files and 26 shared blob records.
It independently verified five exported provenance files per run and found
no outstanding reservations, prepared owners, or reader pins. Both builds
used 17 SQLite statements for shared storage status and 833 for repeat
quantification.

Formatting, strict workspace Clippy, and focused storage, ingest,
correlation and CLI suites passed. The batch removed 26 Rust lines. The
cleanup also removed 122 local files totalling 23 MiB from two scratch
shared stores and six catalog backups for the retired converter.

### Capture cohort metadata from one catalog snapshot

Cohort capture reads the current selector, resolved head, and selected run
metadata inside a read-only transaction. Capture reuses an open publication
transaction when present, including its uncommitted cohort. The catalog
reader and foreign-result reader share the same snapshot lifetime. Cohort
verification at publication still checks selector, membership, and run
metadata changes. Identity sizing and scientific request hashing use the
same borrowed member sequence.

Five paired macOS debug trials of metadata refresh started from identical
catalogs. Each pair published the same samplesheet bytes. The wide
fixtures store 8 KiB of annotation text per run.

| Fixture | Active / catalog runs | SQLite statements, before → after | Wall time, before → after |
| --- | ---: | ---: | ---: |
| Small implicit cohort | 12 / 12 | 73 → 64 | 62.4 → 63.0 ms |
| Wide implicit cohort | 512 / 512 | 73 → 64 | 390.9 → 389.2 ms |
| Wide resolved cohort | 512 / 1,536 | 65 → 64 | 399.9 → 382.1 ms |

The coherent read opened one extra connection. Median peak RSS stayed
within 0.2 MiB in each fixture. In one paired `micro-ci` workflow, DE used
1,220 SQLite statements instead of 1,242 and correlation used 1,347 instead
of 1,374. Export used 141 in both. All 15 scientific requests, 15 HDF5 and
13 exported data digests matched. Each run independently authenticated
five exported provenance documents and released its reservations.

Formatting, strict workspace Clippy and 48 focused tests passed. Tests cover
uncommitted cohort selection, isolation from concurrent catalog changes,
read-only snapshots, metadata refresh, shared result sources, and exact
scientific output replay. The batch added 46 Rust lines.

### Verify selected generation seals once

Export and quantification retention load the selected seal once and verify
it under the generation store pin. Export checks that the seal still
matches the expected head, its durable witness and the published payload.
Historical verification can still validate a committed generation that
isn't selected. During a payload check, missing FASTQs that require
quantification receipts share one decoded producer registry. Each file
still requires its own receipt or binding evidence.

The paired macOS debug `micro-ci` workflow with preprocessing and
`--fastq-retention none` reproduced 15 scientific requests, 15 HDF5
payload digests and 13 exported data digests. Each run independently
authenticated five exported provenance files, retained zero registered
FASTQs, and released its reservations. An uncached lineage check verified
all six selected preprocessing generations after pruning. It hashed
34,782 bytes with either build.

| Command | SQLite statements, before → after |
| --- | ---: |
| Repeat quantification | 833 → 821 |
| DE | 1,220 → 1,197 |
| Correlation | 1,347 → 1,325 |
| Export | 141 → 140 |
| Preprocessing lineage verification | 121 → 115 |

Formatting, strict workspace Clippy, and 146 focused tests passed. The
tests cover historical selection, pruned producer verification, recovery,
export, and exact scientific output replay. The batch added 49 Rust lines.

### Reuse the published path and FASTQ layout rules

Project paths retain one payload root per selected run or reference.
Download retries pass their private cache directory directly. Path resolution
shares the selected-head query and connection with the retirement check.
Individually supplied heads undergo a retirement check under the generation
store pin.

Download selection and local FASTQ lane pairing share the same rule for
nonempty single-end or complete paired-end groups. The local planner still
validates file identity and lane names. Paired loopback downloads published
the same 128 multi-lane FASTQ payloads and 32 requests with both builds and
cleared their private caches. Five comparisons per case read each same
project with both macOS debug builds and produced identical lineage JSON.

| Selected downloads | Lineage check | SQLite statements, before → after |
| ---: | --- | ---: |
| 1 | Metadata | 15 → 14 |
| 1 | Verified payload | 19 → 18 |
| 32 | Metadata | 170 → 138 |
| 32 | Verified payload | 298 → 266 |

Each comparison saved one connection. Wall time varied across these short
commands. The paired `micro-ci` workflow matched 15 scientific requests,
15 HDF5 digests, and 13 exported data digests. Each run authenticated five
provenance files, left no FASTQs registered after retention, and released its
reservations.

Formatting, strict workspace Clippy, and 108 focused tests passed after
the retirement lookup change. The preceding grouped checks also covered
FASTQ parsing, the download worker, crash recovery, SRA, and retention.
The batch removed two Rust lines overall, including the added check that a
retired generation can't supply selected paths.

### Read correlation metadata in matrix sample order

Model planning and preparation share a reader that copies column names once
and keeps decoded cell values only for samples present in the matrix. It
validates every source row, including the sample IDs of unused rows. It uses
the model's sorted column order, matrix sample order, bounded TSV parsing,
and verification of the bytes consumed. The preparation estimate
charges retained cells against the selected sample count and reserves space
to track every source ID. The native header allowance is shared by the model
and header-only readers.

Five paired macOS debug runs per fixture prepared a 192-sample design from
reverse-ordered metadata with 24 note fields. Each fixture reproduced its
design JSON byte for byte.

| Metadata rows | Median peak RSS, before → after | Median wall time, before → after |
| ---: | ---: | ---: |
| 192 | 13.8 → 12.7 MiB | 24 → 27 ms |
| 2,048 | 24.8 → 12.8 MiB | 136 → 140 ms |
| 12,288 | 85.3 → 13.6 MiB | 765 → 512 ms |

Four paired CLI calibration fixtures reproduced the design, adjusted matrix,
edge table, and sample metadata digests. The updated commands reserved
4.27–7.53 times peak RSS. The case with the largest reservation of 449.8 MiB
reduced observed peak RSS from 66.1 to 59.8 MiB.
[Memory measurements and digests](../../bench/baselines/2026-11-25-correlation-metadata-reader.json)

Formatting, strict workspace Clippy, and 140 focused tests passed. These
include exact output identity, duplicate IDs among unused rows, reordered
sample metadata, cancellation, formula interactions and intercept removal.
The batch removed 70 Rust lines and one module.

### Share ETA calculations between status and live progress

The status and live progress displays share the ETA formatting rules. The
progress snapshot summarizes preprocessing, quantification, DE, and
correlation events in one pass over the recent event window. Download speed
uses the newest start and verification per active run. Older download
timestamps are read only when the per-run rate is unavailable. The active
stage and its description are selected together.

Both macOS debug builds returned identical text and JSON status for all five
`micro-ci` fixtures. These cover an empty event history, an active download
retry, a malformed timestamp that triggers the download fallback, mixed
analysis events up to the 10,000-event window, and 5,000 repeated downloads
across six runs. The fixtures also include historical runs and unattributed
ingest events. The latest retry gave 120 bytes/s, and the malformed retry
gave 900 bytes over 35 seconds. In 12 alternating trials per build and
fixture, the two largest cases took about 33 and 34 ms in both builds.

Formatting, strict workspace Clippy, and 18 focused tests passed. The
change removed 32 Rust lines.

### Share publication reservation arithmetic

Analysis, quantification, and ingest publication now build their resource
requests from the same metadata plan and optional shared-view budget. Each
caller supplies its own working memory and preserves its existing file,
catalog, and ownership checks. Analysis view preparation and reference
selection use the same comparison of a registered path and content digest.

Paired macOS debug runs of `micro-ci` checked the locally published and
shared-store workflows. Each used one quantification worker with two threads
and a separate reference publication fixture. The builds matched all 30
final publication reservations, including CPU, memory, disk destinations and
byte limits. All 32 scientific requests and 66 reference, native HDF5, and
export digests matched. Each pipeline also verified five provenance files
and released all claims. A preliminary two-worker comparison admitted
repeated quantification claims in one run. The one-worker comparison
isolated the sizing arithmetic from that variation.

Formatting, strict workspace Clippy, and 94 focused tests passed, including
the exact pipeline replay. The batch removed 43 Rust lines.

### Check extraction and preprocessing reuse against one registry

Extraction checks the original registered roles before generation verification
filters out pruned entries. Evidence-only selection can use the authenticated
history of pruned reads. A physical worker needs every registered output.
Preprocessing uses that same presence rule before reattaching a generation
for a worker. Archive discovery verifies the seal and reads its registered
outputs under one pin. Shared DE publishes the already verified request digest
in its reuse event, as correlation does.

On the paired macOS debug fixtures, fresh single-end and paired-end runs
used two fewer SQLite statements each. The archive rename cases saved four
each, from 899 to 895 and from 900 to 896. Warm runs used 342 statements
in both builds. Rechecks after the rename retained all three generation
heads and used zero FASTQ decodes. Both builds matched six scientific
requests and eight independently hashed payloads. The first draft moved
the stale-source check after full extraction verification, adding 26 SQL
statements to each rename case. The final version keeps the early check.

The batch removed three Rust lines. The 81 focused tests covered storage
reuse, extraction and archive aliases, retention, shared DE, and exact
scientific output identity. Formatting and strict workspace Clippy passed.
[Paired catalog and digest measurements](../../bench/baselines/2026-11-25-ingest-reuse-registrations.json)

### Share reference and cleanup registry validation

Reference selection decodes the typed seal and checks the committed
registrations through the common generation validator. Input cleanup uses
that validator for producer evidence and reuses the checked trash path
during move, restore, and purge. Metadata recovery reads the selected
revision and its installation marker with one statement. Metadata refresh
and resolution use one preparation entry point and hold one copy of their
source witnesses. The batch removed 15 Rust lines.

Three paired `micro-ci` debug trials on macOS ARM64 with two CPU slots and
1,024 MiB matched 13 scientific requests, five reference and six abundance
digests, and the merged samplesheet after normalizing the project identity
and root. Each trial moved 24 FASTQs to trash. Metadata refresh started 63
SQLite statements instead of 64 and prepared 54 instead of 57. Warm
reference preparation started 34 statements per build and prepared 30
instead of 32. Median reference preparation time was 18.75 ms before and
19.56 ms after. Two revised fresh-project cleanup commands were slower
while checks ran in parallel. A separate control alternated the binaries
over four copies per build of the same prepared project. Each command
started 797 statements, with median wall times of 1.043 and 1.041 seconds.

Formatting, strict workspace Clippy, and 323 storage, resolver, and CLI
tests passed. Both scientific output identity tests passed. The operations
guide's 43 unique local links and their headings resolved.

### Use prepared references in CLI fixtures

Normalization, quantification retention, and restart fixtures now generate
only the synthetic FASTA and GTF sources. Their CLI workflows build the
sealed reference, so the fixture no longer writes a placeholder index or
duplicate mapping and annotation files.

The DE, correlation, and quantification publication tests share the same
catalog edit for exercising stale admission. The two analysis tests also
check that cancellation reports the cancelled condition and releases all
reservations. The batch removed 22 Rust lines. All 58 focused tests, including
exact scientific output identity, passed along with formatting and strict
Clippy for the CLI and integration test targets.

### Share reuse provenance and the quantification request digest

Reissued quantification, DE, correlation, and module manifests record their
execution mode when they attach the producer's provenance. DE and correlation
use the same capped manifest writer and verify the producer before recording
their local reuse event. Quantification computes the consumer request digest
once for its job, shared lookup, manifest and event. Producer validation still
checks the saved request and complete output files.

The batch removed 11 Rust lines. Formatting, strict Clippy on the affected
crates, and 34 focused tests passed. The tests covered shared-result
publication, stale producers, retention, and exact scientific output identity.

### Share bounded file copy and publication

Download staging and shared views now use one size-bounded copy with
cancellation checks. Linux keeps kernel-assisted copies bounded between
checks. The fallback copies only the admitted bytes. Shared view publication
authenticates the candidate through the descriptor it uses to apply read-only
permissions, then checks both paths before replacing the view. Download,
private publication and blob protection share the same file-opening and
permission helpers where they use those policies.

The batch removed 10 Rust lines. Formatting and strict Clippy on the affected
targets passed. All 93 focused tests passed on macOS ARM64 and all 89 passed
on local Ubuntu ARM64 with ext4. Both runs covered copies that were interrupted
or changed, rollback of invalid downloads, surviving generations, and exact
scientific output identity.

### Share HDF5 inspection bounds and count fixtures

Analysis, shared-result discovery and export use one memory bound for
native HDF5 inspection. The fixed allowance plus one sixty-fourth of the
physical file length fits for every supported file length. Callers,
including the adjustment and selection examples, use the resulting
request directly.

Shared quantification tests create their paired projects once per fixture
and use the common checks for independent read-only files and released
reservations. Strict and native workflow tests share the count-table reader
and seeded sequence generator. The batch removed 74 Rust lines.
The CLI test duplication scan found 477 repeated lines across 16,235
normalized lines at a six-line window, or 2.9%.

All 49 focused tests passed, including native analysis, shared-result
publication and recovery, strict exports, and exact scientific output
identity. Formatting and strict Clippy passed on the affected crates and
their all-feature targets.

### Bind payload publication to its prepared records

Download, extraction, preprocessing, and reference publication seal and
register the records held by the admitted payload. The caller supplies the
scientific request, inputs, outcome, and currency checks. Declared output
roles and paths are validated once. Capacity retries still check the live
inventory and destination before preparing shared views.

Reference and recovery tests share the synthetic FASTA and GTF setup.
The batch removed five Rust lines. The six-line duplication scan found
463 repeated lines across 16,226 normalized CLI test lines, or 2.9%.
Formatting, strict workspace Clippy, and 127 focused tests passed on
macOS ARM64. They covered publication and rollback, capacity and blob waits,
archive extraction, reference preparation, shared reuse, and both exact
scientific output checks.

### Carry preprocessing outputs and requests into publication

Preprocessing moves the verified FASTQs, QC report, and manifest directly
into publication. Job tracking and publication use the request prepared
from the registered inputs. The completion event uses the counts and path
from the admitted QC report, and the benchmark prints that same report path.
Module enrichment reuses the same module count and pathway row width
throughout its memory and output estimates.

The batch removed 15 Rust lines. The syntax-tree audit found no production
function over 120 lines under `crates/` or `bench/`. Formatting, strict
workspace Clippy, and all 68 focused tests passed on macOS ARM64. The tests
covered native preprocessing and bypass, QC recovery, retention, module
resource estimates and R agreement, and exact scientific output identity.

### Use one registration read and one binding read for count admission

DE and correlation check active count registrations under the run lock
and pass those same rows to quantification reconciliation for FASTQ lookup.
Quantification reconciliation reads the selected binding once and derives
retention evidence from that binding. The original count registration,
sealed output, current input, and pruning receipt checks still apply.

Three paired debug runs of `deseq2` on the six-sample `micro-ci` dataset
used 645 SQLite statements after excluding periodic ownership queries,
down from 657 in each prior run. Each pair matched its request digest and
all five HDF5 file digests. Initial pairs overlapped the test batch.
[Count admission measurements](../../bench/baselines/2026-11-25-count-admission-registrations.json)

Formatting, strict workspace Clippy, and all 72 focused tests passed on
macOS ARM64. Tests covered strict exports, normalization, count reuse,
retained and missing FASTQs, binding rollback, and exact scientific output
identity. The batch added 26 Rust lines. The syntax-tree audit found no
production function over 120 lines under `crates/` or `bench/`.

### Compile whole-matrix fixtures only for tests

The whole-matrix fixture reader and writers build with the test targets.
CLI fixtures that project native matrices to TSV now use the streaming
matrix exporter. Stage-state assertions use the catalog's listing API,
and lineage checks assert the producer edges returned by the lineage CLI's
reader. The separate stage lookup and reverse lineage query were removed.

The batch removed 77 Rust lines. The production dependency graph excludes
the fixture feature. The CLI duplication scan found 463 repeated lines
across 16,206 normalized test lines, or 2.9%. The default CLI build check,
formatting, and strict workspace Clippy passed. All 178 focused tests
passed on macOS ARM64, including the 23 scientific-reference tests, exact
scientific output identity, strict exports, and publication rollback and
recovery.

### Use one typed HTTP receipt for download reuse

HTTP transfers carry their typed checkpoints into the completed private
cache, download manifest, and reference manifest. Cache reuse and history
selection compare the receipt with the source URL, publisher checksum,
expected length, and sealed SHA-256. RNAA skips candidates with incomplete
receipts and checks another candidate or acquires the source again.
Tests cover offline selection with verified publisher receipts and
strong-validator checks for unchecksummed history.
[Download history contract](../../docs/operations.md)

Formatting and strict workspace Clippy passed. All 77 focused CLI tests and
62 ingest tests passed on macOS ARM64, including offline checksum reuse,
same-size archive mutation refusal, incomplete receipt refusal, and exact
scientific output identity. The batch added 27 Rust lines including the
receipt fixtures and regression assertions.

### Record selected FASTQ pruning receipts together

Retention validates the selected count result and its input binding once for
the requested files. Every generation-backed group shares its producer seal
and registration check. A single transaction rechecks the count head and
binding and records the removal receipts before any unlink. The CLI checks
each present file against its witnessed bytes immediately before removal.

Three paired debug trials per case used two synthetic libraries, each with
1,500 paired fragments. Quantification with retention set to `both` finished
before the measured command changed retention to `none`. All 12 runs reused
the two count results and matched their request, abundance and retention
evidence. The measured commands opened zero FASTQ decoders, and both builds
hashed the same bytes in each case.

| Retained inputs | SQLite statements before → after | Median wall time |
| --- | ---: | ---: |
| Four directly registered FASTQs | 299 → 309 | 35.0 → 37.0 ms |
| Four direct and four preprocessed FASTQs | 497 → 439 | 52.5 → 46.0 ms |

The direct-only case pays for the transaction that rechecks selection and
commits the receipts as a group. The preprocessed case saves repeated seal
verification and registration reads. The rollback fixture injects a failure
on the second paired receipt and checks that both files stay present with
no retained-input receipt committed.

Formatting, strict workspace Clippy, and all 155 focused tests passed,
including killed retention workers and both exact scientific output checks.
The batch added 18 Rust lines.
[Paired retention trials](../../bench/baselines/2026-11-25-fastq-retention-authority.json)

### Run the five analysis probes through rnaa-bench

Correlation, modules, annotation, selection, and residual adjustment run as
isolated `rnaa-bench analysis` subcommands. Calibration and the correlation
timing script now use the same executable. The shared synthetic matrix
generator and typed command options preserve the probe shapes and reports.

Ten macOS ARM64 debug comparisons produced identical reservation estimates
and output digests. Each new probe met the calibration range at 2.51–3.68×
peak RSS. The larger executable raised sampled debug RSS by 22–45% across
these fixtures. The correlation and module timing script and the selection
calibration command passed through their normal command lines. Formatting
and strict workspace Clippy passed. The consolidated probes were measured
in the debug profile.

The five old Cargo example targets are gone. Including `rnaa-bench`, the
fresh debug executables total 90.7 MiB instead of 262.2 MiB. The old example
executables, objects, and incremental directories accounted for 1.17 GiB of
allocated blocks before removal. The source change added 33 Rust lines
across five fewer files.
[Probe comparison and artifact counts](../../bench/baselines/2026-11-25-analysis-probe-consolidation.json)

### Reuse catalog connections for grouped writes

Write transactions now borrow an existing catalog connection and return it
after commit or rollback. A cloned transaction handle closes with the
transaction. Verified read-only snapshots still use their own connections.
FASTQ retention checks job ownership once while inserting the entire
group's receipts, and the receipt inserts reuse prepared statements.

Three alternating macOS ARM64 debug pairs per case used one worker and a
512 MiB memory allowance. The retention runs reused completed two-library
counts. Fresh quantification used the six-library `micro-ci` fixture.

| Case | SQLite connections | SQL statements | Median wall time |
| --- | ---: | ---: | ---: |
| Direct FASTQ retention | 7 → 3 | 309 → 291 | 36.6 → 35.0 ms |
| Direct and preprocessed FASTQ retention | 7 → 3 | 439 → 413 | 45.7 → 44.1 ms |
| Fresh quantification | 17 → 11 | 1,894 → 1,870 | 2,577.8 → 2,571.2 ms |

Direct retention now uses eight fewer statements than the 299 measured
before grouping its receipts. All 18 runs reproduced the abundance
digests, FASTQ hash byte counts, and applicable retention receipts.
Retention opened zero decoders. Fresh quantification opened each FASTQ
once, and all measured commands wrote zero decoded scratch bytes. A
separate request comparison matched every field except the lockfile
fingerprint. The lockfile delta consists of three direct dependencies
added to the benchmark package, all previously resolved in the workspace.

Formatting, strict workspace Clippy, and all 174 focused tests passed,
including exact scientific output, rollback, recovery, and read-only
snapshots. The batch added 34 Rust lines, including the connection reuse
regression test.
[Paired catalog trials](../../bench/baselines/2026-11-25-atomic-catalog-reuse.json)

### Share the request and source checks across download paths

Each download attempt captures its request and digest before checking
history. Fresh publication and historical selection use the same source
checks before publication and inside the catalog transaction. Reuse keeps
the total verified bytes and the source-validation evidence used by
completion. The request determines the file count and whether a completed
archive is ready for extraction.

Three alternating macOS ARM64 debug pairs used synthetic paired FASTQs
and an opaque submitted-archive fixture served over loopback. Both builds
published matching request descriptors, file digests, run states, and
completion events. When the original source was selected again, both
reattached its exact generation without HTTP requests. The paired fresh
case opened two FASTQ decoders. The other cases opened zero.

| Case | SQLite statements per command | Median wall time before → after |
| --- | ---: | ---: |
| Paired FASTQ fresh | 424 | 314 → 335 ms |
| Paired FASTQ history | 169 | 89 → 93 ms |
| Submitted archive fresh | 355 | 236 → 229 ms |
| Submitted archive history | 166 | 110 → 110 ms |

SQLite statement, preparation, and connection counts matched. The paired
fresh case took longer in this small debug comparison. Formatting, strict
workspace Clippy, and all 97 focused tests passed, including source changes,
cancellation, offline reuse, and exact scientific output replay. The batch
removed 25 Rust lines.
[Download comparisons](../../bench/baselines/2026-11-25-download-request-lifecycle.json)

### Write metadata history and the active samplesheet together

Metadata refresh writes the combined history and the active samplesheet
from each merged row. The tables share immutable row values when retaining
inactive history. The generated and merged TSV writers borrow cells from
their source rows.

Three alternating macOS ARM64 debug pairs per fixture began with a full
metadata revision. Each fixture added quoted, multiline local edits, then
narrowed the active set by half and added a provider column. Across all
18 commands, the generated TSV, generated history, merged history, and
installed view produced matching SHA-256 digests after normalizing the
random project ID. Before normalization each file matched its own receipt.
The active view excluded inactive runs and their local edits remained in
history. The quoted-field regression also covers restoring a cohort that
was narrowed to zero runs.

| Historical / active runs | Provider columns × bytes per cell | Median wall time | Median peak RSS |
| ---: | ---: | ---: | ---: |
| 64 / 32 | 8 × 64 | 94.3 → 93.3 ms | 32.5 → 32.3 MiB |
| 256 / 128 | 24 × 256 | 293.8 → 274.4 ms | 54.6 → 51.2 MiB |
| 512 / 256 | 48 × 512 | 1,536.8 → 1,511.4 ms | 185.4 → 161.0 MiB |

Every command used 59 SQLite statements. Each fixture hashed the same
number of bytes in both builds. Formatting, strict workspace Clippy, and
83 focused tests passed, including cohort changes, publication recovery,
and exact scientific output replay. The batch added 20 Rust lines.
[Paired metadata refresh trials](../../bench/baselines/2026-11-25-metadata-merge-projection.json)

### Run archive, index, and matrix probes through one executable

`rnaa-bench` provides the archive-extraction checks, index-sharing benchmark,
and Python and R reader fixtures. The reader command produces both native
HDF5 matrices and both AnnData files in one invocation. The index-sharing
and archive qualification scripts use the new commands.

The before-and-after debug builds produced identical digests for all four
matrix files, both reference files, and the abundance matrix in all four
index probes. With two workers, shared mode loaded one index and independent
mode loaded two. The mock archive checks reproduced single-end and paired-end
read digests, observer results, and generation reuse with zero and two
seeded historical generations. Each archive manifest matched its own digest.
The manifests agreed after comparison removed absolute paths and execution
metrics. Both documented readers passed.

The five comparable debug executables occupied 233.3 MiB before consolidation.
The unified executable occupies 145.8 MiB. Removing stale Cargo build files
for nine retired example targets released 969.2 MiB of allocated file blocks
with no remaining hard links. The batch removed one Rust file and added
54 lines. Formatting, strict workspace Clippy, 47 focused Rust tests, and
21 script tests passed.
[Executable and output comparisons](../../bench/baselines/2026-11-25-benchmark-entry-consolidation.json)

### Share the fenced catalog write

Standalone writes acquire an immediate transaction and grouped writes use
the existing transaction. Both now pass through the same job ownership
check before mutating the catalog. Job finalization uses one mapping from
outcomes to catalog labels. The sealing test with an injected cancellation
probe calls the internal operation directly, removing a test-only public
wrapper.

Counts publication setup is shared by the storage accounting, collection,
and generation fixtures for one- and two-file payloads. The batch removed
29 Rust lines.
Formatting, strict workspace Clippy, 129 focused storage tests and the
exact tiny-pipeline output test passed on macOS ARM64. The locked workspace
also checked successfully with all targets and features on Rust 1.97.1.

### Publish ingest outputs from the producer's digests

Download, extraction, preprocessing, and reference publication now pass
one collection of output roles, paths, and digests. Planning uses those
digests to size the inventory and prepare shared views. Registration and
sealing use the same file identities. This removes the separate output
path list and the fallback that authenticated files with no producer
digest. Publication requires role checks, source validation, and sealing.

Eight paired macOS ARM64 debug cases matched their exact scientific request
digests and published payloads. The cases covered local paired download,
shared download of 16 paired lanes, an opaque shared archive download,
local and shared reference builds for 20,000 transcripts, preprocessing
and quantification of 4,000 pairs, and single-end and paired-end extraction
with a mock decoder. The shared downloads and reference builds verified
the bytes, read-only permissions, and committed owner of every view. Each
project's stage manifest matched its own registered digest.

The largest observed publication allowance reduction was 0.108 MiB for
the shared 16-lane download. The 9 MiB shared archive logged about seven
archive sizes of SHA-256 work in the full download command on both
builds. Formatting, strict workspace Clippy, and all 94 selected tests
passed, including both exact-output identity tests. This batch removed
101 Rust lines.
[Paired output and resource evidence](../../bench/baselines/2026-11-25-ingest-publication-witnesses.json)

### Share path resolution for publication, lineage, and disk reservations

The filesystem helper finds the nearest canonical prefix for all three
callers. Publication keeps the existing directory and the full destination
separately so it can check both after a wait. Disk admission uses the
existing prefix to select the filesystem. Lineage follows aliases whose
targets have been pruned and retains the missing suffix for comparisons.

All 138 paired comparisons matched on macOS ARM64. Cases included
relative and absolute paths, missing suffixes, symlinks and dangling
chains, alias loops, and paths that descend through a regular file.
The batch removed 27 Rust lines. Formatting, strict workspace Clippy,
and 121 focused tests passed, including exact scientific output checks.

### Reuse file publication for reference pins and witnessed JSON

The reference release lock uses the common temporary-file writer and
directory sync. Pretty JSON with a checksum uses the same bounded entry
point as compact JSON. Metadata override registration compares the
staged file with the already recorded source checksum. The batch
removed 14 Rust lines. Formatting, strict workspace Clippy, and 36
focused tests passed, including exact scientific output checks.
[Metadata copy and checksums](WP1.md#verify-staged-metadata-against-its-source-checksum)

### Share the device and inode record

Copy receipts, retained views, resource locks, job checks, catalog
connections, storage accounting, download staging, and export recovery
use the same device and inode type. File-type, link-count, and permission
checks remain with the caller that owns the operation. The JSON keys and
export catalog columns still store the same values. Digest verification
continues to use the observation that also includes size and timestamps.

The batch removed four Rust lines from the workspace. Formatting, strict
workspace Clippy, and 146 focused tests passed on macOS ARM64, including
the exact scientific output replay and both cross-process recovery tests
for shared copies and retained views.

### Share catalog reads for storage inspection

Single-query readers share row collection, preserving their inspection
budgets and SQLite statement caches. Storage usage reads generation and
trash registrations from one SQLite statement snapshot. Storage accounting,
shared-copy recovery, and retained views use the same blob paths.
The project report opener uses its first validated read-only catalog
handle to establish the project identity. Subsequent reads validate the
catalog and identity as before.

Six alternating debug pairs reproduced detailed storage reports after
excluding their start and finish timestamps. An empty project used
12 SQLite statements instead of 15. A project with active and trashed
shared downloads used 17 instead of 20. Both cases also saved three
statement preparations. Three project-report pairs reproduced the
Markdown byte for byte and used 81 statements instead of 85.
The batch removed four Rust lines. Formatting, strict workspace Clippy,
all 316 storage tests, and 24 focused CLI tests passed. The CLI checks
included exact scientific output replay.
[Catalog read measurements](../../bench/baselines/2026-11-25-storage-catalog-reads.json)

### Share native table opening and export format dispatch

Export sizing uses the existing table format as part of its estimate key.
One function checks the cache and computes missing estimates. Project
reports, export, and shared DE validation open native tables through one
fenced reader and each checks its required table kind.

The unused all-runs preprocessing QC accessor and its SQL macro are gone.
The export capacity fixture covers cancellation at inspection and a
same-size matrix change during the write wait using the shared readiness
and typed-error checks. Both cases verify the reservation is released and
no export is installed.

The batch removed 81 Rust lines. Before-and-after TSV and AnnData exports
from the same sealed 4,096 by 24 matrix matched five file digests and
dimensions, the selected generation and request, both resource estimates,
and both HDF5 read counters. Formatting, strict workspace Clippy, 51
focused CLI tests, and all 23 scientific reference tests passed. The CLI
tests included the exact tiny-pipeline replay.

### Stream CLI JSON through one writer

Job history, status, diagnostics, metadata, lineage and storage commands
serialize pretty JSON into one buffered stdout writer. The writer retains
the trailing newline and returns any write or flush error. The batch
removed 20 Rust lines.

Three job-history cases used 100 failed attempts with 1, 64 and 256 KiB
error details. JSON digests and SQLite statement counts matched across all
12 trials. The 25.0 MiB output case lowered median peak RSS from 105.5 to
80.9 MiB. The 6.3 MiB case fell from 44.7 to 37.5 MiB. The smallest case
used 22.0–22.1 MiB. Thirteen command controls matched byte for byte, including
verified lineage and a storage migration preview. Detailed storage usage
matched after replacing the two wall-clock timestamps. Formatting, strict
CLI Clippy, and 33 focused tests passed, including the exact scientific
output replay.
[CLI JSON output measurements](../../bench/baselines/2026-11-26-cli-json-output.json)

### Share cleanup inventory checks

Committed retirement and unpublished cleanup share the check that every
remaining entry matches its recorded inventory. For multiple entries it
indexes the recorded witnesses once. Exact restore comparisons still use
the entire inventory. Unpublished cleanup also uses the existing payload
walker. Its postorder traversal flushes each directory after its contents
without retaining a separate list of directories. The batch removed two
Rust lines.

On macOS ARM64, the median preview of a purged generation with a 16,384-file
receipt went from 2.241 to 0.529 seconds. For a 4,096-file generation in trash,
preview went from 275 to 145 ms. The 1,024-file case went from 64 to 89 ms.
Applying the 4,096-file purge took 1.593 seconds before and 1.365 seconds
after. Reports, hash counters, and SQLite statement counts matched after
normalizing the independently generated project and generation IDs. Both
purges removed the retired directory and left the current generation
verified. Formatting, strict storage and CLI Clippy, and 47 focused tests
passed, including interrupted purge and restore recovery and exact scientific
output replay.
[Cleanup inventory measurements](../../bench/baselines/2026-11-26-cleanup-inventory.json)

### Share the upper-triangle edge traversal

Network top-k and positive module-neighbour selection use one traversal to
offer an upper-triangle coefficient to both endpoints. Each caller keeps
its own acceptance rule. The approximate dot-product path still refines
candidates before retaining them. The shared loop checks cancellation
between rows.

Kendall and Hellcor now use the same upper-triangle top-k traversal as the
dot-based methods. Hellcor evaluates disjoint row blocks in ascending row
order and uses the engine's symmetric square operation for overlapping
indices. Its estimate includes the assembled output tile. Hellcor requests
use algorithm version 12. The change removed 10 production Rust lines and
added 76 test lines.

In three paired macOS ARM64 debug trials, the 32-gene Hellcor probe went
from 1,024 to 640 evaluated tile entries and from 7.327 to 3.665 seconds
median. The 128-gene Kendall probe went from 16,384 to 8,704 tile entries
and from 0.350 to 0.197 seconds. Kendall and the Spearman control kept
their exact output digests. The revised Hellcor output had a stable new
digest across all three trials for each size.
[Synthetic top-k measurements](../../bench/baselines/2026-11-26-symmetric-correlation-tiles.json)

Formatting, strict Clippy for the affected packages, and 92 focused tests
passed. These include the pinned Hellcor reference, exact transposition
across tile shapes, top-k and threshold agreement with dense output, and
the exact tiny-pipeline replay.

### Share verified file and catalog readers

Shape inspection and parsed input capture use one bounded SHA-256 reader
for both warm and cold files. A new digest receives a confirmation pass
when the file's timestamp can still hide a same-size rewrite. The parser
consumes one stream. An existing qualifying digest or matching expected
digest continues to authorize the bytes without an independent reread.
A simulated same-tick rewrite checks that capture rejects changed bytes.

Run reads, input bindings, historical generation reuse, sample-sheet
publication, and shared copy receipts use the same cached optional-row
query. Decoding still occurs while the row is open. Run metadata queries
therefore share the run row's snapshot.

The batch added 12 Rust lines, including the regression test.

The two macOS ARM64 `micro-ci` scenarios matched all six abundance digests
per scenario from the [previous ingest comparison](../../bench/baselines/2026-11-26-preprocess-paired-writer-memory.json).
Quantification opened 12 FASTQ decoders and hashed 8,479,566 FASTQ bytes.
Preprocessing followed by quantification opened 24 and hashed 16,860,754
bytes. Both counters matched the earlier runs and both scenarios wrote zero
temporary FASTQ bytes. Formatting, strict Clippy, and the grouped storage,
ingest, stage, and CLI tests passed. The CLI checks included the exact tiny
pipeline and public yeast fixture.

### Share storage lock waits and durable file operations

Project maintenance, resource coordination, shared catalog initialization,
shared blob publication, and shared result claims use the same kernel lock
polling loop. The callers keep their own timeout, wait hooks, and ownership
checks. Blob publication still opens the named lock on each attempt.
Nonblocking job, blob, and resource locking share the same distinction
between contention and an I/O error.

Generation cleanup and shared storage share the durable rename and
directory-sync steps. Resource lock opening reads the descriptor's metadata
once. The macOS download clone and view paths use the same check for a
protected download with an independent inode. Download, preprocessing,
quantification, and reference crash fixtures share the checks for the
recovered head, registered bytes, attempt outcome, and completion event.

This batch removed 29 Rust lines. Formatting, strict Clippy, and all 281
focused storage, ingest, and CLI tests passed. They covered lock contention,
cancelled waits, killed producers, and exact scientific output replay.

### Share verified source copies

Metadata override registration and refresh, frozen analysis inputs, retained
metadata observations, and shared result receipts now copy from the same
bounded reader. It verifies the bytes actually consumed before the copy can
be published or registered. Shared receipts still decode JSON from the same
stream written to disk. Digest confirmation uses the caller's fence during
both the original pass and its confirmation.

In nine paired debug trials on macOS ARM64, metadata override registration
went from two SHA-256 passes to one for 8, 64 and 256 MiB TSV files. Every
registered copy had an independent inode and matched the source digest.
The 256 MiB median fell from 4.085 to 3.682 seconds. The batch removed
18 Rust lines. Formatting, strict Clippy for the affected crates, and all
107 focused tests passed, including exact pipeline replay and all 23
scientific reference tests.
[Paired registration measurements](../../bench/baselines/2026-11-26-metadata-override-copy.json)

### Share analysis request and fallback checks

Strict exports use one check to bind eligibility and reference identity,
verify current settings and inputs, and compare the reconstructed scientific
request with the selected generation. Shared DE and correlation validate
matrix column dimensions, label byte counts, and ordered sample IDs through
one reader path.

The DE and correlation corruption tests share their history fixture. It
confirms that an intact older generation wins over a damaged newer one,
that fresh computation reproduces the science after all candidates are
damaged, and that the damaged files remain available for inspection.
The batch removed 40 Rust lines. Formatting, strict CLI Clippy, and all
54 focused tests passed, including export recovery, survey and shared
result validation, and exact scientific output replay.

### Share correlation matrix inspection

Gene selection, adjustment, and network preparation use one operation to
add retained memory, reserve inspection space, and authenticate the matrix
at the observed length. The callers still release their inspection claim
before waiting for execution. Selection uses the standard compute-only
request when the plan produces no new matrix.

The selection, residualization, and module fixtures share repeated setup
and checks for rejected work. The change adds eight production Rust lines
and removes 32 test lines, for a net reduction of 24.

Formatting and nine focused CLI unit and integration tests passed on macOS
ARM64. The exact replay matched all 45 scientific tables. The command took
294 seconds, including 223 seconds in the build and nine seconds in test
execution. A sample captured the compiler waiting while loading a dynamic
library, and system logs recorded repeated execution-policy scans.

### Share scientific result verification

Shared-result discovery, active validation, and resumption use the same
scientific request and sealed generation checks. A role resolved from a
registered artifact goes directly to its sealed witness. Shared blob
maintenance calls the same fenced recovery and verification functions as
publication. Quantification fixtures build indices through one helper while
keeping each FASTA and k-mer size.

The batch removed 67 Rust lines. Formatting and 113 focused tests passed
on macOS ARM64, including 45 quantification tests and 68 storage tests.
They cover verified reuse, source changes, cancellation, lock exclusion,
trash and restore, and independent index metadata. The combined run took
68 seconds including compilation and executable startup.

### Share export and survey validation

Export design and request checks use the same correlation metadata
preparation for selected DE transforms and external matrices. Strict
export and survey use the same check for one recorded matrix with the
expected digest and size. Strict export also verifies the recorded name.
The survey summary takes its provenance from the exact sample metadata
entry it reads, and the conversion tests share their cancellation setup.

The batch removed 57 Rust lines. Formatting and all 41 focused CLI unit
and integration tests passed on macOS ARM64, including changed external
inputs, export cancellation and recovery, survey output with modules,
and all 45 exact scientific table comparisons. The combined run took
66 seconds including compilation and executable startup.

### Share checks for unique inputs and outputs

Scientific requests, export and survey lookups, and storage verification
share the check for a single matching record. It stops at the second
match and preserves each caller's handling of missing or ambiguous
evidence. Input-binding comparisons borrow their sorted inputs and check
that all trimmed-read dependencies name one producer. This preserves
order and multiplicity without cloning filtered lists or building a set
of producer IDs.

The batch removed 17 Rust lines. Formatting and 143 focused tests passed
on macOS ARM64, including native bindings, shared results, retained views,
archive aliases, export and survey, and the 45-table exact replay. The
five archive tests ran directly on the already-built integration binary
after correcting the module filter.

### Simplify deterministic benchmark fixtures

The benchmark CLI uses the same option structs as matrix generation and
project setup. The generator and setup share sample-sheet serialization,
and setup uses the standard raw FASTQ roles. Matrix generation reuses its
effective lengths, count and TPM buffers across samples. The export probe
uses the standard matrix plan constructor and preprocessing uses the
shared job finalizer.

The batch removed 71 Rust lines. All 48 fixture files matched their
manifests. The regenerated `micro-ci` manifest matched the committed file.
The 12-sample, 8,000-transcript matrix matched the cached baseline, and the
spiked matrix matched the earlier executable. Both benchmark unit tests,
the reads and matrix setup checks, native export and preprocessing smoke
checks, and the 45-table exact scientific replay passed on macOS ARM64.

### Share the project and export report renderer

The project and portable export reports use the same DE and QC section
writer and decimal formatting. The project reader keeps each selected
generation with its artifact list through inspection and rendering.
Portable correlation summaries count edge rows in one pass and retain only
the distinct gene IDs. Module size lookups borrow their labels.

The batch removed 24 Rust lines. The Markdown reports for the same sealed
project and its TSV and CSV exports were byte-for-byte identical before
and after the change. All five focused tests passed, covering report
rendering, sealed input checks, normalization and the 45-table exact
scientific replay. The combined macOS ARM64 test run took 16 seconds.

### Share file identity checks before publication

Analysis inputs, correlation outputs, strict export, and storage
publication use `ManifestArtifact::require_current` when a digest mismatch
means `InputChanged`. The check uses the existing digest cache and fence.
Each caller supplies its original diagnostic. The paired-read restart
fixture uses the standard run constructor for its catalog record.

The batch removed 39 Rust lines. All 175 selected tests passed on macOS
ARM64, including same-size rewrites, cancellation, shared reuse, retained
views, and all 45 exact scientific table comparisons. The grouped run
took 141 seconds, including 8.82 seconds of compilation.

### Share resource ownership and ingest failure recording

CLI, ingest, storage, and benchmark callers construct resource owners
from the same four fields. Callers resolve their project roots as before.
Download, preprocessing, and quantification now use one transaction to
update the failed run and record its typed error. The download and
preprocessing transactions complete the attempt directly. Quantification's
existing runner completes the attempt after releasing its generation.

The batch removed 81 Rust lines. All 32 focused tests passed on macOS
ARM64, including cancellation, capacity waits, changed source policy,
failed paired reads, reference reuse, and the 45-table exact replay.
Strict Clippy passed for the benchmark executable.

### Share bounded configuration verification

Quantification, preprocessing, extraction, reference selection, and
analysis use the same check for admitted configuration files. The helper
passes the pre-override baseline to each stage's existing comparison.
The bounded TOML reader verifies the file it uses to load the settings.
It retains the existing change detection and digest confirmation rules.

The batch added seven Rust lines. All 18 focused tests passed on macOS
ARM64. They cover file growth, cancellation, invocation overrides,
changed extraction policies, and exact replay of all 45 scientific tables.
Cargo spent 71 seconds compiling. The 227-second run also started three
integration binaries with no tests matching the filters.

### Remove test-only preprocessing QC catalog APIs

The reevaluation and project report fixtures create decisions through the
same assessment and transaction as production. The CLI integration tests
read their six asserted QC fields from the catalog, and the storage
transaction test uses the existing report projection. Removing the
write-only and full-row test APIs cut 44 Rust lines.
[Catalog API decision](../../docs/adr/0047-publish-preprocessing-qc-through-eligibility.md)

All 28 focused tests passed on macOS ARM64, including QC publication,
recovery and reevaluation, retention, the project report, and exact
replay of all 45 scientific tables. The successful run took 74 seconds.
With the dependency build cached, compilation took nine seconds. Only
the two test binaries containing selected tests were launched.

### Borrow samplesheet fields and narrow catalog entry points

The samplesheet renderer borrows run fields and metadata values and keeps
only the first registered path per mate. Its only caller receives the TSV
bytes directly. Cohort fixtures use the same transaction entry point as
resolution. Metadata, eligibility history, and invalid retention receipt
fixtures keep their setup close to their assertions. Module fitting,
the R-reference tests, and benchmarks use one fenced PCA entry point.
[Library changes](../../docs/adr/0048-use-canonical-catalog-and-module-entry-points.md)

The batch removed 36 Rust lines overall. On macOS ARM64, six TSVs from a
48-run refresh matched the earlier debug executable byte for byte. The
fixture covered missing, single-end and paired-end read paths, competing
mate paths, mapped and explicit metadata, and TSV quoting. All 67 focused
tests passed, including R-reference module scores and exact replay of all
45 scientific tables. Both kernel benchmarks compiled. The successful
cached run took 76 seconds across four test binaries.

### Stream metadata refresh through staged files

Metadata rows share a column lookup and retain their decoded CSV records.
The merge reads existing TSVs through the parser and writes history and the
active view directly to staged files. Recovery writes the replacement
before its final check of the editable samplesheet. The resolved-run JSON
snapshot streams through a buffered writer. Conflicts and cancelled
publication still leave the installed samplesheet and catalog head intact.

On macOS ARM64, three interleaved debug trials per build compared fresh
refresh and refresh with a local edit. With 512 runs and 64 additional
columns, median peak RSS fell from 78.67 to 65.09 MiB for fresh refresh
and from 96.12 to 76.14 MiB with the edit. Median wall times were 514 to
497 ms and 740 to 722 ms. On the 48-run fixture, both builds stayed within
1 MiB and 2 ms of one another. The seven fresh and fourteen retained
payload digests matched for each fixture. Receipt files carry publication
IDs and were excluded from the byte comparison. SQLite statement starts
and measured file digest volume matched. An intermediate write-time hash
experiment was reverted after it slowed both wide cases.

The batch added 34 Rust lines. All 46 focused tests passed, including
cohort resolution, recovery, conflicts, stale owners, and exact replay of
all 45 scientific tables. The final grouped run took 62 seconds.

### Share extractor supervision and FASTQ admission callbacks

Extractor version checks, archive descriptions, and decoding share the same
guarded launch, file ownership handles, memory allowance, and deadline.
Freezing the executable and archive uses the existing authenticated copy.
Quantification and its growth and scratch-release fixtures use the same
decoder admission callbacks. Archive fixtures share the decoder gate, the
selected head lookup, and checks that a failed retry leaves one committed
result. The benchmark probes retain their distinct input fixtures.

The batch removed 63 Rust lines. All 66 focused tests passed on macOS ARM64.
They cover native growth, scratch release, cancellation, deadlines, source
changes, archive reuse, and exact replay of all 45 scientific tables. The
grouped run took 105 seconds, including 15 seconds of compilation.

### Retire unguarded subprocess supervision

The production observer reads the guardian's dedicated output descriptor.
The extractor's isolated tests also launch through the guardian. The
public test-only supervisor and its alternate stdout handling are gone.
The stopped-child and late-writer cases exercise the observer directly.
Guarded CLI tests cover normal exit with inherited output and cancellation
during a stderr flood. Existing guarded cases cover memory refusals,
deadline expiry, and ownership after supervisor failure.
[Supervisor API decision](../../docs/adr/0049-retire-unguarded-subprocess-supervision.md)

This batch removed 74 Rust lines. The grouped macOS ARM64 run passed 71
focused subprocess, storage crash, extraction, and CLI tests, including
all 45 exact scientific table comparisons. It took 118 seconds, including
20 seconds of compilation. After scoping the retained-view helpers to
their integration binary, a clean compile and six retained-view tests
passed in 31 seconds.

### Reuse the report table scanner

Portable edge summaries, portable analysis tables, and sealed text tables
share a row scanner. Sealed text finishes digest verification before the
report can be written. In-memory tables store each row's fields together
in a CSV record buffer.

On macOS ARM64, the Markdown for a sealed 12-sample project and its TSV and
CSV exports matched byte for byte before and after the change. The project
included native size factors, DE contrasts, correlation edges, and module
enrichment. All five focused tests passed, including replay of all 45 exact
scientific tables. The workspace has 143,913 Rust lines.

### Use one entry point for transfers and metadata recovery

Read and reference downloads use the same typed transfer target. A reference
cache hit keeps its verification claim through digest comparison, and a
cache miss releases it before transfer admission. Samplesheet view recovery
and generation input binding verification take an explicit fence at each
call site. Job history uses the common cached query reader, and a lookup by
one attempt ID uses the same query as a batch lookup.

The batch removed 62 Rust lines. The multi-archive rejection fixture now
uses the existing isolated extraction runner after a parallel run reported
a busy owner immediately after releasing the preceding lease. The final
extraction group passed all 22 cases. In total, 135 focused tests passed on
macOS ARM64, including exact replay of all 45 scientific tables.

### Share native table and publication checks

Reports, exports, and shared DE reuse open native tables through one
kind check. Reports and exports supply the registered role, and shared DE
supplies the expected kind from its verified output contract. Shared DE
metadata and producer descriptors use the same design consistency predicate.
Count, analysis, and download publication calculate their decoded inventory
allowance with one method.

Text status uses one formatter for stage counts and one for rates. The
empty project and the fitted 12-sample project produced byte-identical
status output before and after the change. The batch removed 20 Rust lines.
Across the focused runs, 68 tests passed on macOS ARM64. The first run
caught a shared DE reuse regression when the reader used the generic sealed
file role. With the expected kind supplied by the producer contract, all six
shared DE tests passed on rerun. The final replay matched all 45 exact
scientific tables.

### Share native chunk buffering and numeric export formatting

Matrix and sparse-edge writers use the same extendible dataset setup and
bounded chunk buffer. Native matrix, DE table, and abundance readers each
have one entry point for the descriptor and its optional prior observation.
Their delimited projections keep a reusable buffer for floating-point text.

On macOS ARM64, the 12-sample fixture reproduced all nine native HDF5 file
digests. Both TSV projections for the same 24,000-gene, 32-sample matrix
matched byte for byte in all trials. After one warmup per debug build, three
interleaved exports took 598.0, 589.8, and 583.5 ms before the change and
569.5, 574.2, and 570.8 ms after it. The median fell from 589.8 to 570.8 ms.
The batch removed four Rust lines. All 49 focused tests passed, including
the independent HDF5 fixtures and exact replay of all 45 scientific tables.

### Derive the generation stage from its owner

Generation creation records the stage of its owned attempt and checks which
output group that stage can publish. The archive selection fixture still
checks that its attempt cannot create an extraction generation. Native
preprocessing tests and quantification probes share their owned-attempt
fixture and use the registered run in producer calls.

The batch removed 26 Rust lines. All 137 focused tests passed on macOS ARM64,
covering publication, recovery, retained views, extraction source ownership,
preprocessing, and quantification admission. The benchmark probe compiled,
and the scientific replay matched all 45 tables exactly.

### Stream sample and module summaries in Markdown reports

Both report modes scan the same optional table columns. Sample summaries
keep parsed size factors and retain metadata rows only for the samples shown
in the detailed table. Module summaries keep one size per module. Pathway
summaries keep a bounded candidate list and preserve input order for ties in
adjusted p-value. The project report prices the largest possible text record
using the complete sealed table size.

The same portable export fixture had 100,000 membership rows and 400,000
enrichment rows, with 22,892,144 input bytes. After one warmup per debug
build, three interleaved macOS ARM64 trials with `--top 25` reduced median
peak RSS from 162.6 to 16.1 MiB and median wall time from 0.42 to 0.30 s.
The Markdown matched byte for byte in each trial. The sealed project,
the TSV and CSV exports from that project, and a 4,096-sample metadata
fixture also produced byte-identical reports. Formatting and all 46 focused
tests passed, including the exact replay of 45 scientific tables. The batch
added 74 Rust lines.

### Measure the correlation configuration once per attempt

Metadata inspection, cache validation, and model preparation share one
serialized-size measurement of the effective configuration. The bounded
startup path and the pool-admitted path use the same cache validator. The
admitted path retains its claim through validation and reconciliation.

On macOS ARM64, an eight-sample fixture with 1,800 transcripts used the
condition-adjusted model and top-k edges. The five correlation payload
digests matched across builds, and each repeat reused its first generation.
Both builds started 713 SQLite statements for the first fit and 377 for the
repeat, read 422,492 HDF5 digest bytes in each case, and recorded zero private
copy bytes. All 33 targeted CLI tests passed, including the 45-table exact
replay, cache reuse under contention, and metadata-change refusals. The
batch removed 14 Rust lines.

### Share exclusive moves and narrow input cleanup catalog reads

Export publication, generation retirement and restore, and shared-store
moves use the same atomic no-replacement rename on macOS and Linux. A
regression fixture creates an empty destination after source inspection and
checks that the source bytes and destination both survive the refused move.

During input cleanup, the marking transaction reads each target registration
by its project, run and path. It compares the typed record and checks the
selected count generation and binding once for each distinct proof in the
transaction. Cleanup and lineage use the same compact seal digest.

A paired macOS ARM64 fixture with two samples and 2,000 fragments per sample
used independently owned original reads and their trimmed outputs. Applying
cleanup started 259 SQLite statements, down from 265. The eight FASTQ
digests matched across builds in trash and after restoring both operations.
All 105 focused tests passed, including publication and recovery, retained
views, and the exact 45-table scientific replay. The batch added 49 Rust lines.

### Read only the run fields needed by analysis checks

DE and correlation use one quantified-run selector with the existing
biological-identity projection. Count validation rechecks the current
run under its lock using the ingest row, then passes eligible accessions
to QC admission. Custom-matrix and export design checks also use the
identity projection. The scientific snapshot still verifies complete
cohort metadata.

Two interleaved debug trials per build used fresh `micro-ci` projects
with six samples, four CPUs and 4 GiB on macOS ARM64. DE started 636
SQLite statements per trial, down from 642. Correlation started 775, down
from 780 and 781. Median command wall time was 603.5 to 588.0 ms for DE
and 490.8 ms on both builds for correlation. All nine native HDF5 payloads
matched by SHA-256 across the four projects.

All 55 selected tests passed, including bounded identity reads, QC and
cohort invalidation, export, survey, and the 45-table exact pipeline. The
batch removed five Rust lines.

### Plan explicit retained views from selected generations

Retained-view migration validates the requested generation IDs once and
plans them without loading the full committed ID list. Each generation's
decoded registrations are sorted once so both eligibility and existing
shared ownership can use one lookup per file. Preview, apply and lock
contention use one report instance. Bounded catalog readers share one
statement-caching entry point.

Six interleaved debug trials per build previewed one or all of 64 committed
correlation generations on macOS ARM64. With one selected generation,
statement starts fell from 82 to 80 and median wall time from 28.4 to 27.9 ms.
With all 64, starts stayed at 712, prepared statements fell from 428 to 427,
and median wall time was 65.7 to 64.8 ms. For each selection, the JSON was
byte-identical and the recorded payload SHA-256 digests matched the files.

All 191 focused CLI and storage tests passed, including exact generation
filters, interrupted migration recovery and input-file purge proofs. The
batch removed 19 Rust lines.

### Stream native matrix labels during text export

Matrix text export reads row and column labels in bounded offset and byte
windows and reuses one numeric cell buffer. The resource estimate covers
those windows and long labels. Dense correlation checks axis order in
contiguous windows over offsets and bytes. AnnData keeps its existing
projection estimate.

Three interleaved debug trials per build exported the same sealed
40,000-gene, 48-sample normalization matrix on macOS ARM64. Median
command wall time fell from 1,205.7 to 1,145.2 ms. The write reservation
grew by 127,828 bytes for this 48-column fixture. Both TSVs and the source
provenance JSON matched by SHA-256 in all six trials.

All 53 focused tests passed, including format readers, retained HDF5
fixtures, export admission, and the exact 45-table scientific replay.
The batch added 12 Rust lines.

### Share matrix writer validation and HDF5 test fixtures

Count and floating-point writers share cell counting, chunk iteration, and
failure handling. Expression matrices reject nonfinite cells and dense
correlation keeps their IEEE values. Sparse-edge readers derive the chunk
index from the read position. Table tests share fixture encoding and export.

Four interleaved debug trials per build on macOS ARM64 created fresh
40,000-gene by 128-sample normalization fixtures after one warmup per build.
Median fixture publication took 896.9 ms before and 895.6 ms after the
change. All ten HDF5 payloads had SHA-256
`4c4e18a2044327d5b47f57704927aedf1b73e80d415ba6d6be335901dec8c97b`.

All 44 focused tests passed, including interrupted and nonfinite writes,
retained HDF5 inputs, export, and the exact 45-table replay. The batch
removed 43 Rust lines.

### Share bounded matrix reads between selection and adjustment

Gene selection uses the same authenticated TSV and HDF5 row reader as
adjustment and correlation. It preserves the original seek positions and
row digests, and reuses one numerical buffer for scanning and another for
rereading selected native rows. Model preparation takes ownership of the
verified sample axis directly.

On macOS ARM64, three interleaved debug trials per build selected 8,192 of
24,000 genes across 96 samples. Median command wall time was 754.5 to
757.8 ms for native input and 2,505.2 to 2,517.2 ms for TSV input. The
native candidate's first trial took 1,985.3 ms and the other two took
756.8 and 757.8 ms. Resource estimates matched across builds for each
encoding, and all twelve output matrices had SHA-256
`b79bc0fa2faeca3f225267ec0adf8a1e136a0268c1e376d1087b61bd36b6aaec`.

All 74 focused tests passed, including all selectors, input mutation,
cancellation, model preparation, and the exact 45-table replay. The
batch removed 40 production Rust lines and one module.

### Complete selected cleanup transitions without rescanning trash history

Fresh input trash, restore and purge call the same completion paths as
interrupted operations. They recheck the selected receipts and files under
the maintenance lock. Project and shared-store recovery use the same
filesystem move and removal helpers. Shared-store collection retains the
state returned by recovery and checks that every state transition changes
exactly one catalog row.

Two interleaved debug trials per build on macOS ARM64 used two paired
libraries of 2,000 fragments each. Both builds matched all eight original
and trimmed FASTQ digests in trash and after restoring both groups. A
collection pass with no expired files started 57 SQLite statements, down
from 109. Restoring either run used 115, down from 140. Applying a second
trash operation with history used 306, down from 355. Purging those eight
files used 203, down from 352, and took a median 71.43 ms versus 89.28 ms.

All 107 focused tests passed, including the interrupted move, purge and
restore fixtures, shared-store ownership checks, retained views and the
exact 45-table replay. The batch added 29 production Rust lines.

### Share catalog transaction scope and retain the latest build cache

Read-only snapshots and write transactions share one session lifetime.
Commit closes the writable session while holding its mutex, and the scope
rolls back unfinished transactions. Nested writes keep the transaction's
existing maintenance exclusion and still check job ownership per write.
Four catalog list readers use the existing cached, bounded row collector.

All 182 focused tests passed, including escaped session handles, rollback,
resource admission, shared storage, and exact 45-table output identity.
Three interleaved debug trials per build on macOS ARM64 used eight paired
libraries of 2,000 fragments each. With a four-CPU pool, median
quantification time was 806.2 to 839.9 ms and normalization was 311.3 to
311.8 ms. All twelve HDF5 payloads matched. With one CPU, quantification
was 1,188.6 to 1,169.9 ms and all eight abundance payloads matched.

The batch removed 19 Rust lines. Removing 178 compiler cache sessions
older than 12 hours with a complete newer session for the same crate key
freed 5.02 GiB. Cargo located the existing test executables in 0.53 seconds
after cleanup, without recompiling.

### Execute correlation from one inspected plan

The resource estimate and network execution use the same inspected matrix
shape, fingerprint, limits, and settings. The reader authenticates the
matrix against the retained fingerprint during consumption. Publication
checks the input again before replacing the output. Changed dimensions and
same-size rewrites still fail before output replacement. The Rust API
migration is recorded in [ADR 0050](../../docs/adr/0050-execute-the-captured-correlation-plan.md).

Network and annotation tables share the budgeted TSV writer and native
edge finalization. The annotation writer uses the same column expansion
for headers and data rows. Module outputs use the same TSV configuration.

Three interleaved debug runs per build used fresh `matrix-ci` projects on
Apple M5 with four CPUs, 4 GiB, 12 samples, and 8,000 transcripts. Pearson
top-20 on the 2,000 highest-variance genes produced identical adjusted
matrix, edge, and annotated-edge HDF5 digests in all six runs.

| Command measurement | Before | After |
| --- | ---: | ---: |
| Median wall time (ms) | 2,697.8 | 2,683.0 |
| Wall time range (ms) | 2,694.8–2,712.6 | 2,680.2–2,702.1 |
| Native HDF5 metadata bytes read | 27,266 | 25,262 |
| HDF5 bytes digested | 4,397,450 | 4,397,450 |
| Whole-file digest passes | 40 | 40 |

The removed inspection accounts for 2,004 fewer native metadata bytes.
The timing ranges overlap. Formatting and all 125 focused tests passed,
including the 23 scientific reference cases and exact replay of 45 tables.
The kernel benchmark harness compiled in the cached workspace build.
The batch removed 59 Rust lines.

### Reuse prepared sample metadata during strict export

The design check passes the prepared correlation sample sheet and source
witness to request reconstruction in the same validation pass. The
prepublication pass prepares fresh metadata and reruns the design and
request checks. Strict validation of an unadjusted network still prepares
its sheet when reconstructing the request.

On Apple M5, three interleaved debug exports per build used one sealed
synthetic project with 12 samples, 4,000 transcripts, and a 200-gene
Pearson network. All six runs matched all 17 payload SHA-256 digests and
all current-validation proofs.

| Strict export measurement | Before | After |
| --- | ---: | ---: |
| Whole-file digest passes | 52 | 50 |
| SHA-256 bytes | 6,141,422 | 6,139,970 |
| Catalog statements started | 749 | 746 |
| Median wall time (ms) | 309.9 | 288.1 |
| Wall time range (ms) | 304.5–316.0 | 287.9–324.7 |

The timing ranges overlap. The batch added five Rust lines. Formatting
and all 22 focused tests passed, including custom TSV and HDF5 matrices,
changed external inputs, cancellation and preservation of published exports,
survey validation, and exact replay of the 45 scientific tables.

### Share quantification view budgets and record publication

Quantification plans final capacity from the producer's output digests
and sizes, and authenticates those witnesses after admission. It uses
the shared view estimator and the same record checks as the other
ingest and analysis stages. Reconciled counts link their existing file
to the authenticated owner. [Rust call-site change](../../docs/adr/0044-use-the-canonical-publication-entry-points.md)

Three interleaved debug runs per build used fresh Apple M5 projects
with four CPUs, 4 GiB, two paired libraries and 4,000 fragments per
library. All six runs matched both abundance HDF5 digests. Median
quantification took 464.2 ms before and 465.1 ms after. Both builds
reported 19 whole-file digest passes, 49,328 HDF5 digest bytes and
four FASTQ decode passes. Total SHA-256 bytes fell from 778,055 to
777,985. Both builds used a median of 952 catalog statements.

The batch removed 22 production Rust lines and added 12 fixture lines.
Formatting and 102 focused tests passed, including same-size mutations
and cancellation during publication admission, shared ownership,
archive recovery, and exact replay of 45 scientific tables. The cached
build took 24.60 seconds and the selected CLI harness ran in 116.56 seconds.

### Batch discovery of active quantification dependencies

Quantification startup loads the selected count heads for active downloads
and extractions together, then looks up running archive owners at the latest
resource fence. The capture adds at most two catalog statements after
cohort discovery, where the previous path used one per candidate run and
one more for each candidate with selected counts. The owner query is skipped
when no candidate has selected counts. Selected heads use the same inventory
and retirement checks as the scheduler's other cohort reads.

The batch added six Rust lines. All six focused CLI tests passed in 9.43
seconds, covering recovery beside a live peer, competing recovery, a
cancelled producer, retry exhaustion, and exact replay of 45 scientific
tables. All 23 scientific-reference tests passed in 10.21 seconds.

### Type the job stages read from the catalog

Job claim, catalog observation, writer-scope checks, and recovery use
`JobStage`. Running and recovery states share a single mapping. The
catalog write, CLI display, and JSON boundaries use the established stage
labels. The stage-name test checks the JSON label for every known stage.

Archive source selection uses the shared stage enum. Export and survey
derive their job stages and manifest filenames from their execution mode.

The batch removed three Rust lines. The cached test build took 26.35
seconds. All 45 selected tests passed, including lease recovery,
archive-owner cancellation, export and survey publication, and exact
replay of the 45 scientific tables.

### Use the observed export record through recovery

Export staging reads the stage from the owning lease. Registration and
finalization each avoid two catalog statements by using the write
transaction's ownership check and the typed stage or observed recovery
record. The final update matches the observed stage, filename, device and
inode. A stale observation leaves the catalog row pending. The crash
fixture checks this using a different inode.

Atomic file replacement and bounded inspection-document reads each use
one explicit-fence entry point. The source count increased by 63 lines,
including the expanded export SQL and the stale-record assertion.
The cached test build took 25.55 seconds. All 77 focused tests passed,
including reference replacement, cleanup recovery, export and survey
publication, and exact replay of 45 scientific tables.

### Read selected generation inputs and bindings together

Ingest reads the generation seal and any selected binding in one catalog
query. Extraction compares the archive to that selection and rechecks the
pair at publication. Completed counts are checked against the selected
preprocessing inputs and that seal's output registry. Recovery
that needs only trimmed output witnesses skips cloning the original inputs.
The lookup still rejects orphaned and corrupt bindings.

Three interleaved debug runs per build used the same project with four
synthetic paired libraries, 4,000 fragments per library, and fasterp
preprocessing. Every warm quantification invocation found its existing
counts and reproduced all four abundance HDF5 digests.

| Warm quantification measurement | Before | After |
| --- | ---: | ---: |
| Catalog statements started | 447 | 423 |
| Catalog statements prepared | 303 | 279 |
| Whole-file digests | 38 | 38 |
| SHA-256 bytes | 1,880,018 | 1,880,018 |
| FASTQ decodes | 0 | 0 |

The batch added 43 Rust lines. The cached test build took 24.65 seconds.
All 66 focused tests passed, including binding corruption, retained input
recovery, archive aliases, and exact replay of 45 scientific tables.

### Share analysis manifest publication and DE identity

Native DE writes the same typed parameters that shared DE validates. The
flattened identity keeps the existing DE manifest field names and values.
DE and correlation reuse share the final manifest write, input witnesses,
reservation receipt, source check, and reuse event. They also use the same
failure recorder for computation results. Fitting consumes the existing
prepared DE state directly.

The batch removed 33 production Rust lines. The cached build took 12.93
seconds and rebuilt the CLI in 3.97 seconds after import cleanup. Removing
42 superseded integration-test executables cleared 2.60 GiB of apparent
file size. All 52 focused tests passed, including 23 independent scientific
references and exact replay of 45 pipeline tables.

### Share resource catalog transactions

Reservation admission, resizing, snapshots, and recovery use one catalog
transaction for live-owner checks and reclamation. The catalog lock stays
held through cleanup, and new reservations become releasable guards after
the transaction commits. Decoding reads directly from SQLite's row values.
Bundle admission normalizes its existing requests in place. Waits cap their
sleep at the remaining timeout after pressure relief.

The batch removed nine Rust lines. The cached test build took 25.77 seconds.
All 64 focused tests for resource admission, result publication, model
design, and pipeline replay passed. The pipeline matched all 45 scientific
tables.

### Use one count selection during FASTQ cleanup

Permanent retention verifies the selected count seal and its input binding
from one catalog read. It uses that same selection to check absence
evidence and reads the pair together again in the transaction that records
removal authorization. Reversible cleanup uses the paired read for
descriptor preparation, complete-group checks, and publication. A group
whose count selection changed during planning is held. Seal lookups use
cached statements.

The batch added 17 Rust lines. The cached test build took 24.86 seconds.
All 91 focused tests passed, including interruption recovery, damaged
paired-input refusal, historical binding cleanup, and exact replay of
45 scientific tables.

### Reuse verified input trash receipts

Retention recovery uses the reversible trash receipts it already verified
for the run. Those receipts check the consumer seal or binding, producer
ownership, and the durable receipt witness. Permanent removal records
still require matching count or binding evidence. Reuse validation loads
the resulting evidence once when several unbound inputs are missing.

Generation registry reads decode from borrowed SQLite text under cached
statements. Reversible cleanup checks the source against the validated
producer registry, which already verifies it against the sealed inventory.

The batch removed six production Rust lines. The cached test build took
24.73 seconds. All 140 focused tests passed, including corruption refusal,
interruption recovery, historical input binding, and exact replay of 45
scientific tables.

### Read historical candidates and request records together

Reference reuse validates each committed seal and scientific request from
one catalog cursor. Exact request, policy, and unfiltered history lookups
share bounded decoding and ordering. Preparation and selection use the
same candidate query, including the observed selected head. Preparation
uses the files authenticated by seal verification when deciding which
registrations to restore.

A debug microbenchmark on macOS ARM64 used 32 synthetic reference
generations with distinct requests under the same policy. With connection
reuse enabled, 21 interleaved observations per path returned identical
ordered heads. The median fell from 2.38 ms for the previous ID lookup and
two reads per candidate to 1.82 ms for the joined lookup. This measures
catalog discovery and request validation.

The batch added 23 production Rust lines. The cached test build took 23.83
seconds. All 49 focused tests passed, including stale-selection refusal,
reference recovery, and exact replay of 45 scientific tables.

### Share count validation and compare export settings directly

DE admission and current-request export share the path that selects
external declarations or reconciles native counts. The callers retain
their own validation requirements and failure handling. Export compares
the effective settings with the catalog and disk settings by field.
Configuration comparisons preserve correlation specification spelling and
the recorded spelling of matrix and pathway paths.

An isolated macOS ARM64 debug benchmark compared matching configurations
with an external matrix, over 21 interleaved batches of 500 checks per
path. Median time per comparison fell from 54.4 microseconds to 0.20
microseconds. This times the settings comparison after configuration load.

The batch added 46 Rust lines. The cached test build took 26.35 seconds.
All 44 focused tests passed, including changed configuration at export
publication, current-request validation, native count reuse, and exact
replay of 45 scientific tables.

### Use one admitted HTTP transfer path

Run and reference downloads require a resource pool for prefix scanning
and body transfer. The HTTP fixtures also use that path. A completed
request and a verified HTTP 416 response share reservation finalization
and private-file handoff. Cache and history lookup check the same completed
receipt fields, including source size and SHA-256 format.

The batch removed 22 production Rust lines and added 11 fixture lines.
The cached build took 19.36 seconds, followed by a 4.39-second fixture
rebuild. All 53 focused tests passed, including cancellation without
retry, crash recovery, capacity readmission, and exact replay of 45
scientific tables.

### Reuse the selected producer during QC and extraction checks

QC uses one observed preprocessing selection for the report's producer
and the consumed input set. Extraction verifies its observed output seal
before reading its artifact registrations. Direct-download validation
checks the selected head and payload together. Local and bound input
checks load retained evidence when it is needed and reuse it within the
same pass.

A macOS ARM64 debug fixture with one registered FASTQ and one preprocessing
generation compared the previous producer/input inspection sequence with
the revised sequence. Both accepted the same fixture. With connection
reuse enabled, all 21 paired observations used eight SQLite statements
before and four after. Median inspection time was 527 and 313 microseconds
respectively. The fixture times producer and input checks only.

The batch added 30 Rust lines. All 107 focused tests passed, including
the exact 45-table pipeline. Five extractor fixtures exceeded their
deadlines in the concurrent run and passed on a two-worker retry without
changing the deadline or code. The cached build took 24.71 seconds.

### Reuse download selections during reconciliation and history screening

Download reconciliation inspects the payload of the seal it already read
while holding the idle run lock. The payload check observes worker shutdown.
History screening gets the selection state from the same catalog read that
provided the candidate's inventory and registrations. Historical results
still require current origin evidence when publisher checksums are absent.
The selection transaction still checks the expected head. An HTTP batch
keeps its failure count and first error under the same lock.

On macOS ARM64, the cached rebuild completed in 11.08 seconds. All 49
focused tests passed, including downloader shutdown, historical origin
checks, repaired same-size download corruption, extractor source selection,
and exact replay of 45 scientific tables. The batch added 22 Rust lines.
Nine superseded debug executables totaling 588.5 MiB were removed. The
current test binaries and compiled dependency cache were retained.

### Read related catalog size estimates in one statement

Cohort, ingest, shared-result, and retained-view planning group their
table estimates in single SQLite statements. Each table keeps its
original scope and byte allowance. Rust adds the subtotals with checked
unsigned arithmetic. The query reads stored lengths without decoding the
catalog documents. The changes reduce SQL statement starts in these
planning steps from seven to one for cohort sizing, two to one for ingest,
seven to two for shared-result sizing with pruned inputs, and eleven to
three for retained views. Single-row optional reads share the existing
cached statement path.

The isolated counter fixture checks the exact byte allowance and one
statement preparation and start across two tables. Formatting and all 68
focused tests passed on macOS ARM64, including scoped inspections, metadata
refresh, retained-view migration, shared analysis, and exact replay of 45
scientific tables. The cached build took 21.58 seconds. The batch removed
nine Rust lines overall.

### Construct stage requests with one schema envelope

All 33 stage request construction sites use the same schema-1 defaults.
Callers supply their stage, algorithm version, and typed parameters and
attach engines, input identities, and dependencies as applicable. Existing
serializers keep the field layout and canonical input ordering. Seven
manifest fixtures use the production envelope and specify the fields each
fixture exercises.

The batch removed 177 Rust lines overall. There are 107 fewer lines in
test files and 70 fewer in other Rust files, which also include inline tests.

The pinned request digest matched, and all 176 focused tests passed on
macOS ARM64. The 35 CLI tests included reference selection, source and
dependency recovery, SRA quantification, and exact replay of 45 scientific
tables. The cached rebuild took 23.69 seconds. Formatting passed.

### Share resource and disk request construction

Compute-only, single-destination, and multi-destination claims use the
resource request constructors across ingest, analysis, export, and storage.
Shared-view validation and publication tests use the same local and shared
disk requirements. Tests still reduce each allowance independently to
check that incomplete claims fail before publication. The request values
continue to come from each phase's existing estimator.

The batch removed 145 Rust lines, including 35 from test files. The cached
build took 26.05 seconds. Formatting and all 116 focused tests passed on
macOS ARM64. The CLI checks included resource contention, cancelled
reference planning, bounded HDF5 export, retained-view migration, and
exact replay of 45 scientific tables.

### Read the selected archive and its inventory together

Archive recovery, extraction scheduling, and the calibration probe share
the selected-archive lookup. Both this lookup and the owned worker's
admitted lookup read the selected download head, seal, and registered
outputs in one SQLite statement each, down from three. They continue to
check the download request and require a single SRA payload. The owned
worker also verifies the payload and rechecks the source at publication.

The quantification benchmark uses the shared ingest attempt fixture. The
preprocessing-specific method now lives with its ingest unit tests, so
the benchmark can compile the shared fixture.

The batch removed three Rust lines. Formatting and the benchmark executable
check passed. On macOS ARM64, 23 extraction tests, 23 preprocessing unit
tests, and three CLI tests passed. They covered mixed archive rejection,
concurrent source changes, paired and single archive reuse, and exact
replay of all 45 scientific tables.

### Verify the selected preprocessing seal directly

Fresh quantification, count recovery and historical count reuse verify the
preprocessing outputs with the seal already loaded by the catalog selection.
Payload verification still takes the generation pin and validates the output
registry. Fresh counts carry the original producer inputs into their manifest.
Historical selection continues to compare the currently bound inputs.
The batch removed 13 Rust lines and one inventory lookup per verification.

Formatting and 19 focused CLI tests passed on macOS ARM64. They covered
retained trimmed reads, historical rebinding, competing recovery commands,
constrained worker scheduling, and exact replay of all 45 scientific tables.

### Verify counts and their binding from one selection

Analysis admission, strict export and recovery validate the count payload
and retained-input receipts against one observed quantification seal and
binding. The verifier reuses the selected seal and avoids reloading its
head and input binding in separate statements. Retained-input evidence
stays attached to the count generation that owns it.

Scientific matching builds the projected request from borrowed witnesses.
The identity comparison reuses the request's input vector. Ancestry checks,
input order in published requests and paired sampling settings are retained.
The batch added two Rust lines overall.

Formatting, six storage binding tests and 22 focused CLI tests passed on
macOS ARM64. The CLI checks covered competing recovery, strict export,
retained trimmed-only requests and exact replay of all 45 scientific tables.

### Share run-keyed sample sheet parsing

Metadata refresh, normalization, DE, correlation and strict export use the
same run-keyed TSV parser. Refresh continues to require trimmed, nonempty
column names. Analysis keeps the active cohort order, validates biological
identity against the catalog and checks the source digest before publishing
the filtered sheet. The parser keeps each row in one CSV record and reuses
the column index to detect duplicate names.

The batch removed 22 production Rust lines. Formatting and 29 focused
checks passed on macOS ARM64. After consolidating error handling, the
targeted rerun passed the admitted-size test, all three metadata-refresh
tests and the exact replay of all 45 scientific tables.

### Share required request inputs and generation fixtures

DE, correlation, and shared-result preparation resolve required single-valued
roles through the same lookup. Missing and duplicate roles produce the same
validation error. The request-copy test covers both cases. Storage tests use
one fixture for catalog inventory edits and one for paired seal edits. They
still check rejection of duplicate inventories, unsupported lineage,
unexpected generation states and corrupt pruning evidence.

The batch removed 22 production lines and 34 test lines. Formatting and
45 focused tests passed on macOS ARM64, including shared DE and correlation
reuse, all 23 scientific-reference tests, and exact replay of all 45 pipeline
tables.

### Carry the correlation input size with its path

Correlation request capture, model preflight and export inspection take one
matrix input. A raw path can carry an exact admitted size. A verified input
already carries its size and digest. The readers still reject changed files
and matrices that exceed the admission size.

The batch removed 35 Rust lines. On macOS ARM64, 68 focused tests passed,
including all 23 scientific-reference tests, rejection of same-size edits
and growth while awaiting admission, and exact replay of all 45 pipeline
tables. The correlation benchmark target compiled in the same build.

### Read historical and selected output witnesses through one decoder

Historical output lookup now reads the committed seal and output registry in
one SQLite statement. Selected and historical reads use the same bounded
decoder and validate registry entries against the immutable inventory. The
historical lookup still requires the full caller-supplied head to match the
seal. When both the head and registry are invalid, the registry error can
surface first.

The change added eight production lines and removed five test lines. The
inspection fixture now checks inconsistent registry entries and oversized
catalog data for historical, selected, and payload-verified reads. Formatting
and 52 focused tests passed on macOS ARM64, including storage recovery and
reuse, export publication, all 23 scientific-reference tests, and exact
replay of all 45 pipeline tables. No timing comparison was performed.

### Share cleanup inventory checks and file-move recovery

Committed and unpublished cleanup use the same inventory comparison. A
move or restore requires the full inventory. A resumed purge can have
already removed a subset. Input-file cleanup uses one destination check
and source unlink sequence for first attempts and recovery, preserving the
extra checks around publishing a new destination. Crash tests share the
lease-expiry recovery assertions, and CLI tests share remote project setup.

The batch removed one Rust line overall. Formatting and 75 focused tests
passed on macOS ARM64, including interrupted moves, restores and purges,
23 scientific-reference tests, and exact replay of all 45 pipeline tables.

### Keep download staging and fallback together

The download attempt now prepares the copy plan and stages the group in
one function. It still obtains the copy allowance before beginning the
generation and retries with the full allowance if protected installation
is unavailable. The existing archive and paired FASTQ fixtures check
short and grown sources. The paired fixture also exercises a same-size
digest mismatch. All cases refuse installation of the group.

The batch removed seven production lines and 44 test lines. On macOS ARM64,
43 focused tests passed on APFS, including 23 scientific-reference tests
and exact replay of all 45 pipeline tables. Three staging tests also passed
on journaled HFS+. This batch made no timing comparison.

### Carry the encoded inventory from sealing to commit

The prepared generation retains the bounded compact inventory string it
wrote to SQLite. Commit uses those same bytes in its catalog guard and
releases them after success. The disk seal encoding and payload checks
are unchanged. The additional retained buffer is one admitted catalog
document, which commit previously encoded again.

The publication fixture rejects a semantically equivalent substituted
catalog document, preserves the previous head, and retries successfully
when the exact sealed bytes are restored. The batch added 11 production
and 18 test lines. Formatting and 112 focused tests passed on macOS ARM64,
including crash recovery, 23 scientific references, and exact replay of
all 45 pipeline tables. No timing comparison was performed.

### Share model and sample-sheet preparation

DE creation and reuse call the same model preparation. The request keeps
the fitted design through likelihood-ratio validation. Reuse compares the
design contract after releasing the fitted frame. DE sizing and capture use
one ordered list of abundance and provenance paths.

Correlation and strict export use one sample-sheet writer. The in-memory
table and TSV writer take their metadata column order from the same header,
and the header builder borrows names while finding unique columns.

The batch removed 18 production Rust lines and added seven test lines to
adapt the existing fixtures. Formatting and 100 focused tests passed on
macOS ARM64, including shared reuse, strict export, 23 scientific references,
and exact replay of all 45 pipeline tables. No timing comparison was made.

### Share the analysis completion transaction

Fresh publication and historical reattachment use one completion callback
for DE, normalization, and correlation. It verifies the current catalog
settings, records applicable contrasts, and updates the stage state and
completion event within the existing generation transaction. Each path
keeps its event message and details. Publication sizing takes the output
group directly from the generation it is sizing.

The Rust line count was unchanged. Formatting and 39 focused tests passed
on macOS ARM64, including publication rollback, historical and shared
reuse, 23 scientific-reference tests, and exact replay of all 45 pipeline
tables.

### Carry admitted output paths into analysis publication

DE and correlation move their selected view paths into publication
admission. Correlation producer verification and shared view preparation
use that same list after admission. The historical lookup takes its stage
from the scientific request, which also supplies the completion stage.

The batch removed 11 production Rust lines and one test line. Formatting
and 40 focused tests passed on macOS ARM64, including publication waits and
rollback, historical and shared reuse, 23 scientific references, and exact
replay of all 45 pipeline tables.

### Carry one reference preparation through reuse and publication

The reference preparation carries the effective configuration alongside its
source observations and selection token. The owned builder takes the
reference lease and derives the job catalog and attempt ID from it.
Manifest transfer metadata and publication input witnesses come from the
same ordered cDNA and GTF pair. The gzip fixture encodes the same
FASTA bytes with one and two members and compares the resulting indexes.

The batch removed 23 production and 34 test Rust lines. Formatting and 56
focused tests passed on macOS ARM64, including cancellation, competing
reference preparation, historical and shared reuse, all 23 scientific
references, and exact replay of all 45 pipeline tables.

### Check retired payload membership during verification

The inventory walk checks each file against the retirement receipt as it
visits it. Trash and restore require every recorded file, and a resumed
purge can verify a subset. The recovery fixture verifies refusal when an
expected file is missing or an unrecorded file is present. Both cases
preserve the pending retirement for a retry.

Dependency-recovery and cleanup tests share their original and replacement
quantification arguments. The batch removed 26 Rust lines overall.
Formatting and 66 focused tests passed on macOS ARM64, including all 23
scientific references and exact replay of all 45 pipeline tables. The 22
storage tests also passed after tightening missing-file checks.

### Share analysis request and output declarations

The descriptor writer, DE producer reader, correlation cache, and local
and shared history readers use the same typed JSON document. The shared
reader still requires the input witness list and compares its original JSON
values. The local reader rejects duplicate descriptor fields during decode.
Historical and shared DE reuse take their required data and metadata paths
from the same output list used for publication. Correlation reuse passes its
payload list directly and counts the manifest and descriptor separately.

The batch removed 30 Rust lines. Formatting, strict Clippy for the CLI and
stages packages, and 71 focused tests passed on macOS ARM64. The tests covered
local history, cross-project adoption and rollback, all 23 scientific
references, and exact replay of all 45 pipeline tables.

### Build storage and ingest without the analysis kernels

The storage crate enables only the analysis code it needs for shared types
and configuration validation. Correlation method names are available in
that build, and the numerical implementation and its tests moved together
behind the default `kernels` feature. The stages crate consumes enrichment
types through the analysis crate. Cargo's macOS ARM64 normal and build graph
shrinks from 208 to 102 packages for standalone storage and from 351 to
253 for standalone ingest. The full CLI resolves 362 packages.

The feature boundary adds 16 Rust lines. Formatting and 51 focused tests
passed with the kernels disabled. With default features and SHA-2 0.11.3,
39 tests passed, including all 23 scientific references and exact replay
of all 45 pipeline tables. The vendored fasterp remote library compiled
with S3 SDK 1.163.0. The stable audit found zero mismatches across 68 direct
requirements and the mincorr Git pin.
[Dependency details](../../validation/dependencies/README.md)

### Share QC eligibility checks and pin cohort count paths together

QC capture and verification resolve the quantified cohort's generation paths
under one pin per pass. The final catalog check still compares the recorded
generation IDs and eligibility fingerprints. Read-only capture and
publication verification share the check against the current QC decision,
including its exact fingerprint. Capture checks report witnesses through the
owning fence.

Single-run and batch eligibility reads share the same catalog projection.
The batch removed 22 production Rust lines and added 11 lines to the
existing QC fixture for distinct fingerprints on signed-zero thresholds.
Formatting and 48 focused tests passed on macOS ARM64, including all 23
scientific references and exact replay of all 45 pipeline tables. The QC
fixture and exact replay passed again with the final fingerprint check.
[Cohort path measurements](WP1.md#pin-the-quantified-cohort-in-one-pass)

### Share matrix row windows and avoid repeated table inspection

Matrix row reads and delimited export use the same bounded cell windows.
The table reader keeps the first validated numerical dataset as the first
column. Table projection validates endpoints during the offset scan that
measures maximum label width. The corruption fixture covers the first,
interior and final offsets.

The producer metadata regression tests stale capture through the frozen
producer verifier. Design-only export uses the current engine to fit the
recorded design for comparison, and the fixture compares both validators
on the same formulas and metadata edits.

The batch removed three production Rust lines and added eleven test lines.
Formatting and 93 selected tests passed on macOS ARM64, including 23
scientific references, retained HDF5 fixtures and the exact 45-table replay.
No wall-time benchmark was run for these changes.

### Reuse transcript lookup and compare borrowed matrix columns

External abundance declarations share one transcript hash map across the
batch. Validation marks each transcript for the current run and requires
every entry to be seen exactly once. The declaration fixture covers both
duplicate and missing rows. HDF5 column comparison reads borrowed labels
in sample order and finishes checking the descriptor.

Three paired debug trials on Apple M5 used one prepared index, 48 libraries
and 50,000 transcripts per library. Both implementations ran in the same
probe executable. Median validation time for the 47 runs after reference
loading fell from 2.377 s to 2.128 s, or 10.5%. All declaration request
and abundance digests matched, as did SHA-256 byte counts for all 48 runs.
An earlier ordered-map candidate took 2.537 s versus 2.380 s in a separate
paired setup comparison and was discarded.

The batch added 32 Rust lines. Formatting and 75 focused tests passed
during development. Nine checks on the final implementation covered
declarations, column order, typed design, and exact replay of all 45
pipeline tables.
[Paired measurements](../../bench/baselines/2026-12-01-external-abundance-map.json)

### Share lexical formula scans

Metadata discovery and correlation model sizing share the byte scans for
quoted strings and identifier boundaries. The bounded correlation parser
also uses one group-closing scan for transform sizing, argument parsing,
and enclosing parentheses. The metadata fixture covers an escaped quote,
embedded tilde and parentheses, and a UTF-8 character within a literal.

The batch removed 17 production Rust lines. Formatting and 76 focused
checks passed, including generated formula combinations, all 23 scientific
references, typed-design integration and exact replay of all 45 pipeline
tables. No wall-time comparison was run for the scanner.

### Type shared result provenance and design validation

The storage crate serializes shared provenance for analysis receipts and
shared quantification. Analysis copies and decodes the producer receipt in
one authenticated pass. Quantification records the source manifest digest,
original timestamps and original execution fields. DE and correlation
compare typed model contracts after authenticating the recorded request.

The existing integration fixtures compare the DE receipt bytes with the
producer manifest and verify the receipt's SHA-256. The quantification
fixture checks the original producer timestamps and index execution fields.
Formatting and 88 focused tests passed on macOS ARM64, including shared
DE, correlation, quantification, cancellation and rollback, all 23 scientific
references, and exact replay of all 45 pipeline tables. The batch added
93 Rust lines. No wall-time comparison was run.

### Share checksum and annotation entry points

Storage exposes one generic `file_checksum` function for SHA-256 and MD5.
It uses the existing stable-file checks and digest cache. Correlation
sidecars and biotype selection reuse one CSV record buffer and preserve the
first row for each normalized gene ID. Sidecars keep the first matching
header, while selection continues to reject ambiguous headers. DE request
preparation and correlation annotation use their single fenced entry points.

Formatting, strict Clippy for the five affected packages, and 63 focused
tests passed, including HTTP publisher checksum validation, cleanup recovery,
annotation admission and exact replay of all 45 pipeline tables. The batch
removed one Rust file and added 58 Rust lines overall, including call-site
expansion for the explicit checksum algorithm. No wall-time comparison was
run.

### Share DE matrix labels and quantification proof checks

The DE output writer builds one borrowed gene annotation table for the raw
counts, normalized counts and VST writers. Each file retains its own type,
dimensions, byte limit and write order. Permanent pruning, input bindings
and reversible file cleanup use the same check for the run, quantification
group and manifest digest in the consuming seal. They still verify their own
receipt and input evidence.

Formatting, strict Clippy for the five affected packages, and 46 focused
tests passed, including all 23 scientific reference tests, exact replay of
all 45 pipeline tables, and restoration and binding checks. The batch removed
four Rust lines overall, including the shared resource-wait fixtures. Wall
time and peak RSS were unmeasured.

### Share copy verification and build report records directly

Verified artifact consumption now finishes through one routine for copies,
staged copy-and-parse operations, and JSON reads. A parser uses the same
final descriptor and pathname comparison as file hashing. Publication and
shared recovery use one retained-view owner check. Project reporting builds
its mapping diagnostics directly from selected quantification rows and
still validates the catalog seal for every selected quantification head.

Formatting, strict Clippy for the five affected packages, and 81 focused
tests passed, including copy recovery, retained-view migration and project
report rendering. All 45 pipeline tables reproduced exactly. The change
removed two Rust lines overall. Wall time and peak RSS were unmeasured.

### Share the final frozen request read and borrow blob inputs

DE and correlation use one final-read operation for frozen requests. It
authenticates the decoded request and checks the file again before removal.
Shared ingest publication passes references to its existing witnesses into
the batch publisher. Archive dispatch uses its scoped extraction lookup to
identify runs with counts and no earlier source-refresh attempt. Strict
design export retains its full recomputation of the fitted DE model.

Formatting, strict Clippy for the five affected packages, and 82 focused
tests passed, including all 45 exact pipeline tables, 23 scientific reference
tests, shared publication, and archive source selection and recovery. The
batch added one Rust line overall. Wall time and peak RSS were unmeasured.

### Share commit and retirement payload verification

Commit, trash, restore, and interrupted purge verify recorded file digests
through one bounded walk. Commit and trash/restore require the full file
set. A resumed purge verifies each file still present. Commit checks the
anchored directory and read-only permissions. Cleanup accounts for the
encoded lengths of relocated paths. The verifier borrows the receipt
entries through these checks and avoids building and sorting another
inventory during cleanup.

Formatting, strict storage Clippy, and 121 focused tests passed on macOS
ARM64. They covered recovery after partial purge, mutated receipts and
payloads, tree and JSON limits, retained counts, and all 45 exact pipeline
tables. The combined verifier adds 29 Rust lines. Wall time and peak RSS
were unmeasured.

### Persist ingest digests at generation commit

Download, extraction, preprocessing, and reference producers now save
their qualified digests through the generation commit. The cache uses the
authenticated seal inventory after the catalog transaction succeeds.
Restoring and persisting a digest share one check for the sealed path,
regular-file type, byte count, and read-only permissions. Reference
publication carries the parent cancellation fence through the commit.

The batch removed eight Rust lines. Formatting, strict Clippy for
storage, ingest and the CLI, and 32 focused tests passed on macOS ARM64.
The checks covered failed publication rollback, cancellation, cached
reference verification, and same-size edits to downloaded, extracted,
and trimmed FASTQs. The exact pipeline reproduced all 45 tables.

Counting across the crate split, the former core and stages trees had
56,834 Rust lines outside the test-file count at `eefa547`. Storage,
ingest, runtime, analysis and stages now account for 66,388 lines. The
CLI's comparable count fell from 21,052 to 20,517. Storage and ingest
account for 49,162 of the current non-test-path lines. The workspace
reduction target still needs production changes in those larger trees.

### Reuse trimmed-read witnesses and JSON staging descriptors

Preprocessing builds the trimmed FASTQ registrations and manifest entries
in the same walk, retaining each mate's kind and exact path. JSON
publication writes through the open staging file and uses the existing
sync and replacement sequence. Native analysis, shared-result and QC
recovery tests use the common generation verification assertion.

The batch removed 45 Rust lines, including 10 outside the test paths.
Formatting, strict Clippy for storage, ingest and the CLI, and 72 focused
tests passed on macOS ARM64. The tests cover bounded JSON encoding,
cancellation, retained reads, QC recovery, shared results and exact replay
of all 45 pipeline tables.

### Share the staged file and extraction digest writer

The atomic publication helper passes its open staging file to encoders.
JSON, quantification, metadata tables, reference pins, unpublished cleanup
receipts, and reports write through that descriptor. Encoders that take a
path use the same staged filename. The helper still syncs the completed file
and checks ownership before installing it. Archive extraction uses the
same hashing writer as other producers and retains its write reservation
through FASTQ sync and manifest publication.

Three interleaved debug pairs on macOS ARM64 used the pinned
`SRR10664993` archive and a synthetic execution reference. Each fresh quant
command decoded the archive, preprocessed the reads, and published counts.
All 430 pairs matched the normalized ENA reads in every trial. Both
FASTQ digests, the native abundance digest, and all five stage requests
matched across builds. SHA-256 bytes and FASTQ decoder counts were
identical. Median elapsed time was 0.978 versus 0.998 seconds, within the
0.952–1.090 second trial range.

The batch removed 11 Rust lines overall and 16 outside the test paths.
Formatting, strict Clippy for the four affected crates, and 187 focused
tests passed, including the 23 independent scientific references and all
45 exact pipeline tables.

[Raw paired-archive measurements](../../bench/baselines/2026-12-01-descriptor-publication-sra-macos-arm64.json)

### Authenticate metadata during recovery and refresh

Recovering an uninstalled samplesheet authenticates the committed bytes
through the copy or parser that consumes them. Refresh also authenticates
retained history as it parses it and decodes the current edit while writing
its archived copy. The remaining saved files and receipt still go through
inventory verification. A malformed edit is retained for diagnosis when the
complete copy matches its source witness.

Three interleaved pairs per filesystem refreshed 512 runs with a pending
samplesheet install. The fixture had 12 metadata columns with 256-byte values.
All six checked TSV digests matched after replacing the project ID with a
fixed marker. Each installed samplesheet matched its committed view exactly.

| Filesystem | SHA-256 bytes per refresh | Median before → after |
| --- | ---: | ---: |
| APFS | 21,673,404 | 274 → 274 ms |
| Journaled HFS+ | 71,494,952 | 593 → 596 ms |

The regression changes the committed source after recovery staging begins.
Recovery returns `InputChanged` and preserves the installed view. The 26
focused storage, resolver and CLI tests passed, with formatting and strict
storage Clippy. The change added 41 Rust lines, including 35 test lines.

[Raw metadata refresh measurements](../../bench/baselines/2026-12-01-metadata-consumed-bytes-macos-arm64.json)

### Bound preprocessing functions and use typed download cancellation

Native preprocessing captures protected trim outputs and sums their byte
counts in the same helper. The runner is now 105 lines. Download
reconciliation uses the worker control as a typed cancellation probe.
Healthy checks read an atomic stop flag. A stopped waiter still waits
until the catalog cancellation has finished.

A Rust syntax-tree replay checked 3,104 functions across 364 crate
source files. It found no production functions over 120 lines and no
calls to closure-based cancellation fence constructors. Formatting,
strict Clippy for ingest and the CLI, and 94 focused tests passed. The
test batch included durable worker shutdown and all 45 exact pipeline
tables. These changes added 34 Rust lines, including three test lines.

Five interleaved macOS ARM64 debug pairs used the pinned
`SRR10664993` archive. All 430 extracted read pairs matched the ENA
fixture and native counts and requests matched across builds. A later
download command verified the existing archive without changing the
selected generations or run state.

| Operation | Median before → after | SHA-256 bytes per invocation | FASTQ decoder opens |
| --- | ---: | ---: | ---: |
| Archive extraction, preprocessing and quantification | 986.8 → 982.8 ms | 28,669,995 | 4 |
| Verify completed download | 92.3 → 91.9 ms | 5,376 | 0 |

[Raw structural batch measurements](../../bench/baselines/2026-12-01-typed-download-cancellation-macos-arm64.json)

### Read project report diagnostics in one catalog snapshot

The report selects run state, preprocessing QC, and the selected
quantification registration in one bounded query. It validates each
selected seal and registry before using the mapping diagnostic document.
Download and extraction also share the catalog allowance calculation for
their common project and run rows and retain their stage-specific queries.

Five interleaved macOS ARM64 debug pairs rendered the existing
200-library synthetic project with 603 generations. All ten Markdown
reports matched byte-for-byte, including all 200 run rows. The five
checked catalog tables retained their original digests.

| Report measurement | Before → after |
| --- | ---: |
| SQLite statement starts | 127 → 122 |
| SQLite preparations | 48 → 46 |
| Median wall time | 305.7 → 304.6 ms |

The batch removed four Rust lines. Formatting, strict Clippy for storage
and the CLI, and 60 focused tests passed. The tests covered report
rendering, download admission, archive extraction and recovery, and
the exact 45-table scientific replay.

[Raw report snapshot measurements](../../bench/baselines/2026-12-01-report-catalog-snapshot-macos-arm64.json)

### Find required generation outputs in the sorted inventory

Sealing uses the inventory's existing path order to find required outputs
without allocating a second index. The usual exact names take one binary
search per output. Explicit paths with redundant separators or dot components
still use filesystem path equality, with cancellation checked during the
fallback scan. Missing and empty required files still prevent publication.
The inventory order, file digests, and catalog publication checks are unchanged.

An optimized macOS ARM64 microbenchmark compared the lookup loops alone.
It used sorted, common-prefix payload paths, reverse-ordered requirements,
and seven alternating pairs. Each measured run found every required file.

| Required files | Median lookup before → after |
| ---: | ---: |
| 3 | 0.092 → 0.060 µs |
| 32 | 12.593 → 1.151 µs |
| 512 | 3.246 → 0.038 ms |
| 8,192 | 826.064 → 1.125 ms |

These timings exclude payload traversal, hashing, fsync, and SQLite. The
generation tests exercised exact paths, equivalent spelling, missing and
empty files, changed payloads, and cancellation. The exact 45-table replay
passed with the new lookup. The focused run also passed 111 CLI integration
tests on the fixture cleanup, 57 generation tests, and 17 SRA and analysis
policy tests. Strict Clippy passed for storage, ingest, stages, and the CLI.

### Reuse seal order for registry, lineage, and payload verification

The generation writer has sorted file witnesses by path since `eefa547`.
Catalog readers now check that order and reject duplicate or reordered
witnesses. Registry and payload checks look up paths in that list and use
indexed flags to detect duplicates or missing witnesses. Lineage checks
compare the existing list directly against the catalog's path-ordered
rows. This removes the intermediate ordered maps, duplicate set, and
lineage sort. Each missing payload still needs its own pruning evidence.

Seven alternating pairs previewed collection for all 603 generations of
the 200-library APFS project on macOS ARM64. Reports were identical and
all six checked catalog table digests matched before and after each run.
Median wall times were 253.0 and 251.3 ms, with overlapping ranges.
Median peak RSS was 32.47 and 32.23 MiB.

The typed design and export fixtures also share their condition-contrast
arguments. This batch removed 14 Rust lines overall. Formatting, strict
Clippy for storage and the CLI, 148 storage tests and 33 CLI tests passed.
The tests covered missing and changed files, duplicate and reordered
seals, retained and shared results, and exact replay of all 45 tables.

[Raw collection preview measurements](../../bench/baselines/2026-12-01-sorted-seal-validation-macos-arm64.json)

### Read project settings and their recorded root together

Quantification, reference verification, and analysis read the effective
settings and recorded root in one bounded, cached catalog query. They
use that root for the separate user configuration check. The catalog
query parses the settings from the borrowed JSON cell, without decoding
the other project fields. Analysis invocation overrides still compare
against the file baseline, and changed settings still prevent publication.

Five alternating pairs exported the 200-library APFS project in strict
TSV mode on macOS ARM64. The fixture's original reference inputs had
been cleaned up. The comparison restored both input files from the
sealed copies after checking their original sizes and SHA-256 digests.
All 19 exported files and all six checked catalog table digests matched.

| Strict export measurement | Before → after, median |
| --- | ---: |
| SQLite statement starts | 25,974 → 25,966 |
| SQLite preparations | 5,849 → 4,831 |
| Wall time | 3.311 → 3.288 s |

The timing ranges overlapped. Formatting, strict Clippy for the affected
crates, 16 policy and reference tests, and 59 CLI integration tests
passed. The tests included the exact 45-table scientific replay. The
batch added 23 Rust lines.

[Raw strict-export measurements](../../bench/baselines/2026-12-01-config-snapshot-macos-arm64.json)

### Return verified payloads in seal order

The inventory verifier records each authenticated file in its seal slot.
Historical selection and retirement use that order directly. Presence checks
and retirement receipt validation use the seal's path index, and each missing
file still requires its pruning proof. Both module PCA benchmark shapes use
the same expression fixture generator, with their original dimensions and
values. The batch removed ten Rust lines.

On macOS ARM64, five alternating pairs compared collection before trashing
128 of 129 synthetic correlation generations, then five more compared
collection with all 128 retirement receipts present. Within each phase the
reports, process counters, and all six catalog digests matched. Median times
were 37.0 and 36.6 ms for live candidates and 18.6 ms for both receipt
previews. The timing ranges overlapped. All 128 payloads moved to trash with
matching file digests. Restoring one preserved its payload and the selected
head.

Formatting, strict Clippy for the affected crates, 94 storage tests, nine
CLI tests, and all 11 in-memory benchmark smoke cases passed. The CLI
tests included the exact 45-table scientific replay.

[Raw retirement measurements](../../bench/baselines/2026-12-01-ordered-payload-macos-arm64.json)

### Verify strict export run policies under the run lock

Each current-request check verifies the run's source and scientific policy
under its run lock, alongside the disk settings and authenticated count
files. The earlier unlocked pass now checks only project settings,
contrasts and selected generations. The publication transaction still
checks every run's catalog policy. Download and quantification also
compare the typed source selection directly when checking a run against
an earlier observation. Cataloged request digests use the same schema.

Five alternating pairs exported the 200-library APFS project in strict
TSV mode on macOS ARM64. All 19 output digests and all six checked
catalog table digests matched. Each trial performed 626 whole-file
digests across 96,700,329 bytes. Median SQLite statement starts fell from
25,967 to 25,166. Preparations stayed at a median of 4,831. Median wall
time fell from 3.321 to 3.258 seconds, with some overlap between trials.

Six focused ingest tests and 26 CLI tests passed, including source
selection with reordered files, current-export refusal cases, and exact
replay of all 45 scientific tables. Strict Clippy passed for ingest and
the CLI. The batch added 28 Rust lines, including 14 test lines.

[Raw strict-export measurements](../../bench/baselines/2026-12-01-current-export-run-verification-macos-arm64.json)

### Keep the scientific request with its prepared seal

The prepared seal owns its frozen scientific request until publication.
The rollback test now attempts an invalid reseal before retrying the
original publication. The retry commits the original request and payload
together. Retirement checks in cleanup, path resolution, reference
selection and QC selection share one cached query. Disk admission checks
the same sets of destinations directly, without allocating a list for
each subset.

The cohort, biotype export and reference tests reuse the existing
command and catalog fixtures. The batch removed 36 Rust lines. CLI
test duplication measured 0.9% in six-line windows. The 135 focused
storage tests and 17 CLI tests passed, including the exact 45-table
scientific replay. The revised rollback case and strict Clippy for
storage and the CLI passed.

### Keep historical witness lookups within the verified payload

Historical reuse still looks up the serialized path in the sorted seal
first. A miss outside the generation payload now returns immediately.
Only paths inside the payload can use the fallback for equivalent path
spellings. Analysis manifests commonly cite inputs owned by other
generations. Each of those misses now takes a binary search and a path
prefix check, with no scan of the producer inventory. Shared results
use the same boundary check. The storage test exercises both an
equivalent spelling and a file sealed by a different generation.

File publication shares syscall result handling across macOS cloning
and Linux reflink and anonymous linking. Each operation retains its
original fallback error codes. Download, quantification, reference,
and guarded subprocess tests reuse their project and reservation setup.

On macOS, 150 storage tests and 45 CLI integration tests passed. The
CLI tests include exact replay of all 45 scientific tables and shared
reuse for quantification, DE, and correlation. Formatting and strict
Clippy passed for storage and the CLI. This batch did not exercise the
Linux syscalls. The dependency audit checked 59 registry packages
across 68 direct requirements and one Git pin with zero failures.

### Verify retirement and publication against the sorted file inventory

Publication and retirement find expected paths directly in the sorted
sealed inventory. The file walk tracks presence in one byte per witness
and refuses unexpected or repeated paths. Retirement validates receipt
order before recovery, including interrupted purges. An interruption
can leave files absent. An out-of-order receipt holds the remaining
files until the original receipt is restored. The recovery test checks
both refusal and successful completion with the original receipt.

Five paired macOS ARM64 debug trials retired 128 generations per run,
checked each retired container byte for byte, and restored one. The
reports, retirement inventories, and catalog tables outside retirement
matched. Both binaries hashed 863,242 bytes and started 921 SQLite
statements per collection. Median collection wall time was 1.282 and
1.237 seconds. Peak RSS was 24.80 and 24.97 MiB at the median.
[Trials and digests](../../bench/baselines/2026-12-01-retirement-sorted-payload-macos-arm64.json)

Formatting, strict storage Clippy, 94 storage tests and 20 CLI tests
passed, including the 45-table scientific replay. This batch added six
production lines and 21 regression test lines.

### Check retirement when reading live generation seals

Catalog reads for live committed seals check retirement in the same SQL
statement. Export, reuse, and cleanup continue verifying the seal witness,
lineage, and payload while holding maintenance access. Historical catalog
reads can still inspect a retired seal. The interrupted-retirement test
verifies that both head and output verification refuse the generation when
its payload is still on disk.

Five paired macOS ARM64 debug trials exported 200 transcript generations
per run. All 400 payload digests, stable manifest fields, and seven
catalog tables matched. Median SQLite statements fell from 2,544 to
2,144 and preparations fell from 64 to 63. Both versions hashed 63,384,719
bytes. Median wall time was 3.272 seconds before and 3.290 seconds after.
[Trials and digests](../../bench/baselines/2026-12-01-transcript-export-live-seals-macos-arm64.json)

Formatting, strict storage and CLI Clippy, 94 storage tests, and 78 CLI
integration tests passed, including the 45-table scientific replay. This
batch added 23 production lines and 10 test lines.

### Make file cleanup receipt queries explicit

File cleanup, restoration, and shared ownership select receipts through one
query interface with a project, run, or source scope. The same receipt,
catalog, and ownership checks follow each query. Shared ownership and
retained-view inspection also use the existing prunable-output group check.
SQLite query plans confirmed that the run and source lookups use their
respective indexes.

The batch removed 11 production lines and added three lines of formatting
in the existing tests. All 94 storage generation tests and 30 CLI tests
passed, including cleanup and restore recovery and exact replay of all 45
scientific tables. Formatting and strict storage and CLI Clippy passed.

### Reuse witnessed artifact I/O for shared results

Shared copy uses the artifact reader's existing authenticated publication
path. Ordinary and JSON copies check the canonical destination against the
producer project and payload. JSON decoding and receipt copying use the
source handle's admitted byte cap, including after suspension and resume.
Manifest reads use the registered witness they already selected by kind.
Registered output lookup and retained-view inspection share the committed
generation document query.

The batch removed eight production Rust lines. All 188 focused tests
passed on macOS ARM64, including cancellation during a copy, refusal of
source-project writes, retained-view recovery, and 45-table scientific
replay. Formatting and strict storage and CLI Clippy passed. Cleanup
removed 14 superseded local test executables totaling 565,324,528 bytes.

### Read selected manifests under the verification pin

Preprocessing recovery and quantification reconcile their registered output
witnesses and decode the manifest inside the existing verification pin.
Preprocessing previously reopened the pinned project paths and checked
retirement a second time before reading the manifest. The same guard now
covers verification and the read, and recovery no longer needs a project
paths argument for that lookup.

Download, reference, quantification, preprocessing, and correlation reuse
share the manifest schema, stage, and subject check. Preprocessing compares
the science fields by reference and excludes the same two execution fields
from equality. The engine-upgrade test also rejects an unexpected science
field. This batch removed two Rust lines overall.

On macOS ARM64, 109 storage tests, 38 ingest tests, and 94 CLI integration
tests passed, including retained-read recovery, shared analysis reuse, and
exact replay of all 45 scientific tables. One opt-in calibration test stayed
ignored. Formatting and strict Clippy for the touched crates passed.

### Share download worker shutdown

The download service and its transfer batches now use the same thread
handle. A panic requests cancellation before a sibling can block the join.
Dropping a partly started batch cancels and joins its own workers. The batch
shares its catalog, project paths, and configuration, and starts at most one
thread per queued run, up to the configured concurrency.

The consolidation removed 39 Rust lines. Coverage includes a panic before
the first join, an abandoned batch, cancellation during a response body,
and a foreign download that must finish under its original lease.

On macOS ARM64, 40 focused ingest unit tests and 66 CLI integration tests
passed, including exact replay of all 45 scientific tables. Formatting and
strict Clippy for ingest and the CLI passed.

### Share method parsers and extraction queue checks

The correlation method, transcript count mode, and quantification strand
parsers share the CLI's value definitions. Correlation formatting shares
the same canonical names. Configuration retains the entered correlation
spelling, count mode parsing is case-insensitive, and the transcript-only
mode keeps its explicit error.

The extraction scheduler shares its queued-state check between dispatch
and idle detection. Intake and recovery use the ingest archive preference
check directly. When an external worker reports pending work, the scheduler
skips the idle scan of run states and eligibility.

The batch removed 32 production Rust lines. Eighteen configuration probes
covered canonical names, aliases, mixed case, and invalid values. On macOS
ARM64, 42 analysis tests, 13 storage configuration tests, three scheduler
tests, and 59 CLI integration tests passed. The CLI tests included SRA
recovery, public yeast concordance, and exact replay of all 45 scientific
tables. Formatting and strict Clippy for the touched crates passed.

### Share manifest witnesses and external count declarations

Quantification, extraction, reference annotation, and correlation reuse
the conversion from a byte digest to a manifest artifact. Compact and
pretty JSON witnesses use the same fenced writer. Source verification in
metadata publication, FASTQ capture, preprocessing, quantification, and
external declaration uses the common typed input-changed error path.

External abundance uses the batch declaration entry point for one or
many runs. The eight-run contrast fixture declares all of its prepared
counts together and loads the reference index once.

The batch removed 22 Rust lines. On macOS ARM64, 25 storage tests,
106 ingest tests, 68 stage tests, and 67 CLI integration tests passed.
The CLI tests included exact replay of all 45 scientific tables and the
three-group contrast fixture. The two opt-in ingest calibration tests
were ignored. Formatting and strict Clippy for the touched crates passed.

### Reuse validated native HDF5 layout metadata

Native HDF5 readers reuse the element count and address from the schema
check. The table reader reuses the first numeric dataset and its validated
row count. Quantification and DE still use the library's numeric window
reader.

Seven interleaved debug pairs per format on Apple M5 compared library
window reads with direct reads at validated offsets. Each input contained
400,000 rows. Every run matched the fingerprint of all decoded IDs, values
and missing entries. Metadata bytes were identical per format. Direct reads
raised the median from 245.224 to 277.275 ms for quantification and from
236.283 to 259.790 ms for DE. The direct-read change was discarded.
[Paired HDF5 measurements](../../bench/baselines/2026-12-01-native-contiguous-hdf5-macos-arm64.json)

The retained code passed 35 format tests, 23 scientific reference tests,
and 26 CLI integration tests, including exact replay of all 45 scientific
tables. Formatting, strict Clippy for the affected packages, and the diff
whitespace check passed. The worktree has four more Rust lines than the
previous count, two more than the `eefa547` baseline.

### Reuse the generation lock for binding verification

Catalog writes and transactions, generation verification, and input restore
inspection use one helper to acquire shared maintenance exclusion. Binding
verification retains that lock while it checks every producer seal and input
receipt. Each producer check uses the existing ownership and cancellation
fence. The path removes one shared lock acquisition per producer.

The change removed 19 production Rust lines. On macOS ARM64, 296 storage
unit tests and 57 CLI integration tests passed. The CLI coverage includes
historical input rebinding, cleanup and restore, job ownership, strict
export, and exact replay of all 45 scientific tables. Formatting and strict
Clippy for storage and the CLI passed. Wall time was unmeasured.

### Share sorted payload presence tracking

Commit, historical reuse, and retirement track file presence against the
same sorted inventory. The tracker rejects unrecognized and duplicate
paths. Commit and retirement can finish the bounded walk after an extra
path. Live verification exits immediately with a failed payload check.
Pruning authorization still examines each missing file in seal order.

Live verification keeps one byte of presence state per file on ARM64,
down from one optional pointer per file. Reuse and input binding look up
present entries in the original inventory. Retirement collects the present
witnesses it needs for its durable receipt. The batch added 16 Rust lines.

On macOS ARM64, 296 storage unit tests and 37 CLI integration tests passed.
They include partial purge, historical input rebinding, retained views,
strict native export, and exact replay of all 45 scientific tables.
Formatting and strict Clippy for storage and the CLI passed. Wall time and
peak RSS were unmeasured.

### Reuse reference annotation patterns and store opening

Reference sizing and annotation writing reuse the same compiled attribute
patterns. Annotation derivation borrows normalized gene IDs until it inserts
a mapping or annotation, and an identical repeated transcript mapping keeps
its original entry. Conflicting normalized mappings fail validation.

Analysis and quantification use the same configured shared-store opener.
Download manifests read the staged fields directly. CPU and memory admission
use the same refusal construction for exhausted and oversubscribed capacity.
The batch removed 17 Rust lines.

Three alternating APFS pairs on Apple M5 prepared the compressed public
yeast reference with 41,879 annotation rows. All six trials mapped the
same 6,612 transcripts and reproduced the request and all five independently
hashed payloads. Median command time went from 10.60 to 10.47 seconds,
with overlapping ranges. Median peak RSS went from 279.0 to 280.4 MiB.
[Paired reference measurements](../../bench/baselines/2026-12-01-reference-annotation-sharing-macos-arm64.json)

On macOS ARM64, 28 resource tests, 36 ingest unit tests, and 37 CLI
integration tests passed. They covered reference source conflicts,
fresh downloads, shared-result reuse, and exact replay of all 45 scientific
tables. One opt-in calibration test stayed ignored. Formatting and strict
Clippy for the affected packages passed.

### Validate adjusted matrix rows once before publication

Adjustment uses the native matrix writer's existing ID and finite-value
checks. This removes a set of cloned gene labels and a second pass over
each adjusted row. Duplicate labels return `InvalidInput`, and validation
failure removes the staged file. The batch removed 12 Rust lines.

Six alternating pairs on Apple M5 ran `rnaa-bench analysis adjust` against a
synthetic 80,000-gene, 16-sample TSV with `~ batch`. Both builds used the dev
profile with debuginfo and incremental compilation disabled. Median command
wall time fell from 677.2 to 625.2 ms and peak RSS from 43.7 to 36.8 MiB.
All trials reproduced the adjustment plan, HDF5 matrix bytes, and model
design bytes. Release performance was unmeasured.
[Paired adjustment measurements](../../bench/baselines/2026-12-01-adjustment-validation-macos-arm64.json)

All 89 focused tests passed on macOS ARM64, including matrix formats,
duplicate gene rejection, scientific references, strict export, and exact
replay of all 45 scientific tables. Formatting and strict Clippy for the
formats, stages, and CLI crates passed.

### Apply inspection limits to selected-generation lists

The shared catalog reader charges each selected row's encoded bytes and
the aggregate row count before decoding its seal. Strict export resolves
current quantification paths for the eligible cohort when reconstructing
a DE request. Registered outputs use the payload inventory's path lookup
and duplicate detection. The code added 14 Rust lines outside test paths.

The regression fixture verifies that two individually admissible seals
can exceed either aggregate limit. A count path for one run remains
resolvable under both limits. The fixture added 46 Rust lines.

The storage suite passed 322 tests and the broader CLI batch passed 59.
After narrowing the path lookup, the budget regression and 19 CLI tests
passed, including strict export and exact replay of all 45 scientific
tables. Formatting, strict Clippy for storage and the CLI, and the diff
whitespace check passed. Wall time and peak RSS were unmeasured.

### Derive DE requests from the effective configuration

DE request construction takes its formula from the effective configuration
and its ordered sample IDs from the fitted design contract. Normalization,
DE, and strict export use the same inputs to construct the request.

The DE producer reader uses one verified request digest for its descriptor
and committed head checks. Catalog verification sorts owned input identities
once before computing the full and policy digests. The batch removed 21
Rust lines outside test paths and 12 lines in test paths.

All 195 focused tests passed on macOS ARM64, including 23 scientific
reference tests and exact replay of all 45 pipeline tables. The checks also
covered catalog request digests, DE producer descriptors, shared reuse and
strict export. Formatting and strict Clippy for storage, stages and the CLI
passed. Wall time and peak RSS were unmeasured.

### Publish typed fixtures through the stage runner

Export and archive benchmark fixtures, shared-store fixtures, and CLI
publication tests use `Publication::commit` for typed requests. The
shared-result discovery test checks the visibility of the prepared claim
in the runner's callback before the catalog commit. Tests that retry a
sealed generation call the internal seal and commit steps directly.

Removing the separate prepared-request seal and checked-outcome commit
methods cut 25 Rust lines outside test paths. The test changes added
seven lines, for a net reduction of 18 Rust lines.

All 214 focused tests passed on macOS ARM64, including cancellation,
publication rollback, shared-result visibility, and exact replay of all
45 scientific tables. The matrix and edge benchmark generators committed
their expected outputs and typed request receipts. The archive-history probe
committed two typed extraction generations linked to one synthetic download
seed. That probe exercised history publication. Formatting and strict
Clippy for storage, the benchmark binary, and the CLI passed.

### Reuse the validated reference fingerprint

Reference selection decodes the descriptor from the SQLite row and hands
its validated analysis fingerprint to selection and currency checks.
An identical selection also skips creating a second choice token. Fresh
and reused reference requests share the same role-based identity builder,
and the history check borrows source witnesses. The batch added two Rust
lines outside test paths. Wall time and peak RSS were unmeasured.

All 63 focused checks passed on macOS ARM64, including stale selection,
catalog tampering, reference reuse, and exact replay of all 45 scientific
tables. One opt-in calibration test stayed ignored. Formatting and strict
Clippy for storage, ingest, and the CLI passed.

### Reuse seal and registry checks during download screening

Historical download screening and verified result readers use the same
sealed file lookup. Exact paths use the sorted inventory, with an
equivalent-path check inside the payload when needed. Storage verifies
each original registry record against the seal before screening starts.
Download screening matches the manifest to those records and checks
current file presence and origin evidence. Storage authenticates the
complete payload before selection. This removes one seal inventory scan
per download file and adds one Rust line overall.

All 97 focused tests passed on macOS ARM64. They covered offline checksum
reuse, origin validators, cancellation, extraction evidence, shared-result
reuse, and exact replay of all 45 scientific tables. Formatting and strict
Clippy for storage, ingest, and the CLI passed. Wall time was unmeasured.

### Sync shared view staging once before installation

Shared-view materialization authenticates the staged file, applies read-only
permissions, and syncs the bytes and permissions together. The copy and
Linux reflink paths each have one staged-file sync instead of two. The
verified destination check, atomic rename, and destination directory sync
remain in publication order. Manifest copies to a named destination and
copies into existing staging use the same verified streaming copy.

The batch removed one Rust line. All 125 focused tests passed on macOS
ARM64, including cancellation, staged-file rewrites, shared reuse, and
exact replay of all 45 scientific tables. Formatting and strict Clippy for
storage and the CLI passed. Wall time and Linux runtime behavior were
unmeasured.

### Share the typed correlation sidecar contract

Correlation sidecar preflight and historical or shared reuse use the same
mapping from typed output to annotated filename. The annotation writer
takes its table role from the producer's artifact kind. DE manifest sealing,
correlation manifest writing, and annotation preflight borrow the stage's
output list directly. The batch removed five Rust lines overall.

All 48 focused tests passed on macOS ARM64, including native sidecar
bytes, shared-result reuse, capacity refusal, cancellation, and exact
replay of all 45 scientific tables. The output-contract test now uses the
normal constructor. Formatting and strict Clippy for stages and the CLI
passed. Wall time and peak RSS were unmeasured.

The subsequent dependency check found the benchmark annotation entry point
still passing bare paths. It now resolves their kinds using the same
sidecar rule. The benchmark compiled under strict Clippy and produced both
the edge and module sidecars in a direct smoke test.

### Complete durable input moves during recovery

Fresh and resumed input cleanup both sync the destination directory before
removing the source. When both surviving names refer to one inode, recovery
uses the same authenticated descriptor and name checks as a fresh hardlink.
Independent copies still require both digests. Restore eligibility and
commit borrow the operation's descriptors directly. The batch added six
Rust lines outside test paths and five in test paths.

All 66 focused tests passed on macOS ARM64, including a killed worker that
left a new destination link before syncing its parent, independent-copy
recovery, and exact replay of all 45 scientific tables. Formatting and
strict Clippy for storage and the CLI passed. Physical power loss and wall
time were unmeasured.

### Share the analysis output contract across reuse paths

DE and correlation each construct the same descriptor, manifest, and required
payload paths for local history and shared results. Shared readers verify the
recorded request and the exact set of registered outputs through that contract.
Module receipts use the same count and witness check. Local history still
authenticates all declared outputs against its seal. The batch removed 14 Rust
lines.

All 46 focused tests passed on macOS ARM64, including reuse of native DE,
correlation and module results, invalid shared candidates, publication failure,
and exact replay of all 45 scientific tables. Strict Clippy passed for the CLI
and benchmark command. Formatting passed. Execution time and peak RSS were
unmeasured.

### Plan FASTQ decoding from the request witnesses

Native preprocessing and quantification construct lane plans from the exact
read witnesses already selected for the scientific request. Quantification
maps trimmed reads when present and retains original-read witnesses for
lineage. Lane pairing, capacity estimates, and consumed-byte validation use
the existing checks. This removes the parallel registration slice from the
native entry points and the lookup that matched it back to the witnesses.
The batch removed 21 Rust lines overall.

All 122 focused tests passed on macOS ARM64, including complete mate groups,
strict and bypass preprocessing, retained inputs, and exact replay of all
45 scientific tables. Strict Clippy and formatting passed. The index probe
loaded one index for two workers. Each mapped 64 reads and produced the
same abundance digest. Before-and-after timing and peak RSS were unmeasured.

### Open FASTQ lanes by their validated input positions

Lane grouping retains positions in the witness or registration list. The
streaming reader opens each witness directly, and registration validation
gets the original path and artifact kind from the same entry. This removes
the cloned paths, the sorted witness lookup, and the registration path map.
Lane order still follows the input paths, and paired lanes still match by
filename. The batch removed 12 Rust lines.

All 143 focused tests passed on macOS ARM64, including reordered lanes,
download validation, preprocessing, quantification, and exact replay of all
45 scientific tables. Strict Clippy and formatting passed. Wall time and
peak RSS were unmeasured.

### Transfer FASTQ witnesses and preprocessing reservations directly

The fasterp sinks borrow the staged output's disk allowance for the scoped
engine call. The stage takes the reservation back by consuming its mutex.
Preprocessing moves the captured witnesses into its manifest. Quantification
serializes the selected lane witnesses and producer evidence directly as
lineage, and validates the request against the manifest's actual input list.
The batch removed 33 Rust lines.

All 144 focused tests passed on macOS ARM64, including memory and disk
contention, retained trimmed-read lineage, and exact replay of all 45
scientific tables. Strict Clippy and formatting passed. Wall time and peak
RSS were unmeasured.

### Carry quantification state through the stage runner

The owned quantification stage carries the pinned reference and input list
from preparation through execution and publication. Preparation handles
history, current-result reuse, and fresh input loading in order. Publication
consumes the computed result and holds the shared claim through the generation
commit. Removing the intermediate job adapter and its wrappers removed
91 Rust lines.

All 48 focused integration tests passed on macOS ARM64. Four tests also
passed after the final adjustment to claim drop order, covering concurrent
shared publication, failed native replacement, and exact replay of all 45
scientific tables. Strict Clippy and formatting passed. Wall time and peak
RSS were unmeasured.

### Publish the original trimmed read witnesses

The preprocessing result carries the original SHA-256 witnesses with their
trimmed-read roles. The publisher moves them into the final output inventory.
Raw and trimmed input selection share one lookup that matches an artifact role
and path and checks that the registered file is present. The batch removed
12 Rust lines.

All 116 focused tests passed on macOS ARM64, including preprocessing resource
limits, count and QC recovery, retained input views, and exact replay of all
45 scientific tables. Formatting and strict Clippy for ingest, the CLI, and
the benchmark command passed. Wall time and peak RSS were unmeasured.

### Prepare correlation requests within the owning stage

Correlation preparation owns the metadata binding and local reuse checks
through its existing job context. The stage executes and publishes its
prepared result directly. It removes its temporary metadata directory after
the request has copied the required files into the generation, and retains
only the contributing-run count for publication. The batch removed 78 Rust
lines.

All 28 focused tests passed on macOS ARM64, including custom matrix metadata,
admitted cache reuse, concurrent shared publication, and exact replay of all
45 scientific tables. Formatting and strict CLI Clippy passed. Wall time and
peak RSS were unmeasured.

### Prepare DE requests from the owned cohort

The DE and normalization request code builds and reconciles requests directly
from the selected cohort. It uses the cohort's work directory for the frozen
request and the existing stage context for reservation. The stage publishes
the fitted result directly with its generation paths. This removes the
parameter adapter, request-building and reuse callbacks, and the separate reuse
module, for a reduction of 83 Rust lines and one file.

The DE request sizing test and 29 focused integration tests passed on macOS
ARM64, including native DE, normalization, shared results, historical reuse,
and exact replay of all 45 scientific tables. Formatting and strict CLI
Clippy passed. Wall time and peak RSS were unmeasured.

### Validate an unchanged reference selection once

The selection transaction validates the proposed reference against the
current head and verifies the stored descriptor's fingerprint. It validates
the previous inventory separately only when the selection differs. The
reference build and history paths use the same preparation state and parent
cancellation fence. The batch removed four Rust lines outside test paths and
added six in test paths.

On a 20-transcript custom reference, the repeat `refs prepare` command went
from 35 SQLite statements to 34 in three consecutive runs. The selected
generation and all five payload digests matched, and SHA-256 volume was
7,573 bytes in each run. Wall time and peak RSS were unmeasured.

All 44 focused tests passed on macOS ARM64, including cancellation,
reference history, and exact replay of all 45 scientific tables. Formatting
and strict Clippy passed. The opt-in source calibration remained skipped.

### Check extraction roles before starting a decoder

Historical selection verifies the sealed registry's artifact roles directly.
Source capture uses the same completeness check. The worker duplicates lease
lock descriptors only when it launches a physical decode. The batch removed
five Rust lines.

All 60 focused tests passed on macOS ARM64, including evidence-only recovery,
guarded subprocesses, and exact replay of all 45 scientific tables. Formatting
and strict Clippy passed. Wall time and peak RSS were unmeasured.

### Select run registrations by artifact role

Download progress, extraction source verification, QC assessment and input
restore share the indexed artifact query. The query filters the project,
run and roles before decoding registrations and checking shared view overlays.
Restore checks the affected raw, trimmed or SRA families against the paths
in the verified receipt group. A QC fixture with two registrations now fits
a one-row inspection budget by selecting only its preprocessing report.
The regression uses a quantification registration as the unrelated row.

All 98 focused tests passed on macOS ARM64, including input restoration, SRA
extraction, QC recovery and exact replay of all 45 scientific tables.
Formatting and strict Clippy for storage, ingest and the CLI passed.
This batch added 24 Rust lines including the inline regression assertions.

### Carry typed read-processing requests through publication

Quantification uses one request constructor for execution, history lookup,
and recovery. The same typed request reaches native and shared publication.
Preprocessing carries its typed options and borrows the configured QC gate
until sealing. Removing the intermediate JSON conversions and request
wrappers cut 23 Rust lines.

On macOS ARM64, a 50-gene probe with two 300-fragment paired libraries
produced two preprocessing and two quantification requests per build. The
older cached executable embedded a different lockfile digest. Substituting
the current digest reproduced the catalog JSON byte for byte. Independent
SHA-256 calculations matched the recorded request and policy digests on
both builds. A repeat with the rebuilt executable reused all four of its
selected generations.

All 71 focused tests passed, including 23 scientific reference comparisons,
exact replay of 45 tables, and ingest request, shared reuse and recovery
checks. Formatting and strict Clippy for ingest, the benchmark and the CLI
passed.

### Register analysis outputs from the producer witnesses

The final analysis manifest leaves a single map of output witnesses for DE
and correlation. Registration consumes the recorded digest for each declared
role. Shared view sizing requires those producer witnesses and runs once
under the inspection allowance. After the capacity wait, the existing
inventory scan verifies the producer bytes, and view preparation still
checks the selected registrations against the admitted view digest.

All 53 focused tests passed on macOS ARM64, including cancellation and
rollback during publication, same-size rewrites, concurrent shared reuse,
23 scientific reference comparisons, and exact replay of 45 tables.
Formatting and strict Clippy for stages and the CLI passed. The batch added
18 Rust lines, including fixture changes to supply producer witnesses.

### Limit ingest and count admission to the required artifact roles

Download-state reconciliation uses one role set for candidate discovery and
the recheck under run exclusion. Original and trimmed read lookups pass their
roles to the existing indexed catalog query. Count admission reads the
required count registrations and applicable FASTQs in one snapshot, then
authenticates the selected generation as before. The download reconciliation
fixture now sets up only the fields its state check exercises.

The batch removed eight Rust lines. All 74 focused tests passed on macOS
ARM64, including historical count reuse, retained input views, SRA recovery,
and exact replay of all 45 scientific tables. Formatting and strict Clippy
for storage, ingest and the CLI passed.

### Share disk sizing for live and retained views

Retained-view migration uses the live-view budget for local staging and
distinct shared blobs. Migration preserves the additional local receipt
allowance and the 64 KiB shared owner allowance per path. The estimate
uses file sizes and digests already present in the migration plan.

The batch removed 15 Rust lines. All 70 focused tests passed on macOS
ARM64, including HDF5 reads and writes, retained view admission and
recovery, and exact replay of all 45 scientific tables. Formatting and
strict Clippy for formats, storage and the CLI passed.

### Measure retained-view metadata in the bounded encoder

The runtime encoder returns the number of bytes accepted by its output,
which it already tracks for the byte cap. JSON sizing uses that count
instead of a second counter. Retained-view migration measures candidates
with the existing descriptor cap and discards the encoded bytes as they
are emitted. Publication still serializes the actual receipts.

The batch removed one production line and added eight lines to the
exact-size test. All 103 focused tests passed on macOS ARM64, covering
JSON cap boundaries, cancellation, retained views, export and exact replay
of 45 scientific tables. Formatting and strict Clippy passed.

### Reuse authenticated input binding digests

The binding reader retains the digest it verifies against the canonical
JSON. FASTQ retention and reversible cleanup use that witness when they
write or verify a receipt. Retaining several files through the same
selection no longer re-encodes the full binding for every file. New
bindings are serialized once to produce both the stored JSON and digest.
The catalog schema and digest encoding stay the same.

All 165 focused tests passed on macOS ARM64, including binding tampering,
count reuse after input removal, cleanup and restore, and exact replay of
45 scientific tables. Formatting and strict Clippy passed. The batch
added 13 Rust lines. Wall time was unmeasured.

### Validate shared ownership in one project snapshot

Shared ownership and other read-only catalog readers now use the same
schema and project identity validation. Ordinary ownership checks inspect
the recorded project once. A completed input purge still requires a
nonblocking project pin and a fresh snapshot before a receipt can release
ownership. Purge verification uses the equality of the source and artifact
records already established by the durable receipt.

Five interleaved pairs on macOS ARM64 and APFS inspected the same 64
committed download owners. Preview output matched byte for byte. Median
time fell from 105.5 to 91.2 ms and SQLite statements fell from 1,420 to
1,228. Both builds opened 131 SQLite connections. Preview and applied
collection preserved every owner, blob, and project artifact, and all
64 project and shared payload digests matched.

All 140 focused storage and CLI tests passed, including rejection of a
catalog with a different project identity, purge-receipt validation
under maintenance exclusion, and exact scientific output replay.
Formatting and strict Clippy for the affected packages passed. The batch
removed 28 Rust lines, including the expanded inline test.

[Raw ownership measurements](../../bench/baselines/2026-12-01-shared-owner-snapshot-macos-arm64.json)

### Reuse the locked blob connection through collection and recovery

Collection, recovery, restore, and publication read the same blob state
record. Collection keeps its SQLite connection from reconciliation through
completion, with a durable intent before any rename or unlink. The trash
mark checks for owners and pins in the same statement that records the
intent. Destructive recovery still verifies ownership, external links,
copy intents, and the surviving bytes.

Five interleaved pairs on macOS ARM64 and APFS trashed and then purged
64 synthetic orphan blobs. Both builds reported identical decisions,
retained the expected hashes in trash, and reached the same final
catalog and filesystem states. An injected owner after reconciliation
prevented the trash intent and left the live blob intact.

| Applied phase | Median elapsed time | SQLite connections | SQLite statements |
| --- | ---: | ---: | ---: |
| Trash | 965.4 → 973.5 ms | 259 → 67 | 1,868 → 844 |
| Purge | 464.8 → 404.8 ms | 323 → 67 | 1,932 → 844 |

Both builds authenticated 139,264 bytes in each phase. All 137 focused
storage and CLI tests, including exact scientific output replay,
formatting, and strict Clippy for the affected packages passed. The batch
added 21 Rust lines, including two test lines.

[Raw collection transition measurements](../../bench/baselines/2026-12-01-shared-collection-transition-macos-arm64.json)

### Load the frozen index directly from the quantification group

Quantification checks the selected index path at entry. Layout inspection,
resource admission, and graph loading use the group's frozen index witness.
The loader still authenticates the file before and after loading, and
resident reuse still checks the frozen bytes. The engine receives the
reference manifest path as provenance. External abundance validation takes
the current index path. Test and benchmark fixtures omit unused bundle
fields. [Rust API migration](../../docs/adr/0051-load-the-index-bound-to-the-quantification-group.md)

On macOS ARM64, both builds quantified 64 reads per worker against the same
128-transcript synthetic index. All four runs produced the same abundance
SHA-256. Shared mode loaded one index for four workers and independent
mode loaded four. The warm-index tests still reject same-size corruption
and quantification rejects an alternate index path with identical bytes.

All 105 focused tests passed, including exact scientific output replay.
Formatting and strict Clippy for ingest, the CLI, and benchmarks passed.
This removed 110 Rust lines.

[Raw index and output replay](../../bench/baselines/2026-12-01-quant-frozen-reference-macos-arm64.json)

### Use the selected paths and reference in count verification

Count verification and recovery select count paths under the project pin.
The native reader takes the selected `QuantArtifacts` directly and
authenticates its outputs against the generation witnesses. Native source
and preprocessing checks still run during admission. External abundance
verification uses the index path from the selected reference record.

Retention verification borrows exact registered path names and looks up
a pruning receipt when a registration or file is absent. It still rejects
duplicate paths, mismatched roles, and bytes that differ from their witness.

All 91 focused ingest and CLI tests passed, including retention, historical
reuse, count recovery, strict export, and exact scientific output replay.
Formatting and strict Clippy for the affected packages passed. The batch
removed six Rust lines. [Rust API migration](../../docs/adr/0052-pass-selected-artifact-paths-to-the-count-reader.md)

### Filter retained-input binding candidates by manifest

The catalog screens committed producers by the exact file identity and
the requested pruning receipt before opening producer seals. Matching
candidates still require the authenticated producer, binding, consumer,
and exact artifact. SQLite plans the lookups with the file identity index
and the pruning receipt primary key.

All 89 focused storage and CLI tests passed, including input retention,
cleanup, recovery, and exact scientific output replay. Formatting and
strict Clippy for storage and the CLI passed. The batch added 12 Rust
lines.

### Share FASTQ scan verification across ingest paths

FASTQ capture and download staging use one scanner to open the codec and
authenticate the bytes consumed from each mate. Staging keeps its witnesses
in the input order used by the lane plan. Layout inspection uses the typed
roles already supplied by registered files.

All 132 focused ingest and CLI tests passed on macOS ARM64, including paired
and concatenated gzip FASTQs, corruption and cancellation during staging,
SRA extraction, restart, and exact scientific output replay. Formatting and
strict Clippy for ingest and the CLI passed. The batch removed 16 Rust lines.

### Keep closure-based cancellation constructors in test builds

The normal runtime accepts typed cancellation probes. HTTP transfer,
SRA extraction, and storage waits pass a typed reason to a deadline fence.
That fence checks the owning job first and builds the timeout diagnostic
only at expiry. Closure-based constructors are available through the
runtime's test-support feature, which RNAA test targets enable. Cargo's
normal CLI dependency graph excludes the feature.

All 123 targeted runtime, ingest, and CLI tests passed on macOS ARM64.
The deadline regression covers error classification, all three check
methods, and the owning probe. Exact scientific output replay, the normal
CLI build, formatting, and strict workspace Clippy passed. Both debug
`micro-ci` counter gates passed. Quantification used 12 decoder opens for
12 FASTQs and wrote zero temporary FASTQ bytes. DE wrote zero private HDF5
copy bytes and made three periodic ownership queries within a budget of 30.
The batch added 44 Rust lines.
[Rust API migration](../../docs/adr/0053-use-typed-cancellation-and-deadline-sources.md)

### Size FASTQ inputs from the validated lane layout

Download and read processing use one FASTQ codec probe for the decoded-size
bound. The read plan assigns the bound to a mate using the validated lane
indices. Index, analysis output, and reappearing reuse inputs use the same
required-witness check with their existing diagnostics.

The batch removed 18 Rust lines. All 82 focused tests passed on macOS ARM64,
including input binding, quantification index, archive download history and
exact scientific output replay. Formatting, strict Clippy for the touched
crates, and the diff whitespace check passed.

### Verify external counts against the selected index

Analysis admission and strict export pass the frozen index witness when
checking external abundance declarations. A declaration for a replacement at
the same path fails against the old selection. Declaration writing and
verification use the shared stage-manifest request methods. The serialized
declaration and scientific request digest remain unchanged for valid inputs.

The batch removed two Rust lines. The external-declaration regression and
25 CLI tests passed on macOS ARM64, including typed design, export, and exact
scientific output replay. Formatting and strict CLI and ingest Clippy passed.
[Rust API migration](../../docs/adr/0054-verify-external-counts-against-the-selected-index.md)

### Read count paths and input binding in one selection

Per-run quantification reuse, recovery, DE admission, and strict export
resolve count paths from the same pinned selection as the input binding.
Recovery uses that observation to detect an existing result. Payload, input
and reference checks still run. Count path resolution refuses a retired
selection and validates the input binding before opening the count paths.

Four interleaved before-and-after pairs used one macOS ARM64 `micro-ci`
project with six preprocessed, quantified libraries. Selected generation IDs
and both exported DE table digests matched in every trial.

| Warm command | Median SQLite statements before → after | Median elapsed ms before → after |
| --- | ---: | ---: |
| `export --what de --require-current` | 889 → 877 | 239.3 → 233.6 |
| `deseq2 --contrast condition B A` | 455 → 449 | 140.7 → 133.5 |
| `quant` | 539 → 533 | 116.4 → 114.3 |

The batch added 41 Rust lines outside test paths and 28 regression lines.
All 129 focused tests passed, including binding and retirement, cleanup,
recovery, strict export and exact scientific replay. Formatting, strict
Clippy for storage and the CLI, and the diff whitespace check passed.

### Share native analysis schema checks

Export and shared DE validation derive native matrix and table schemas from
the same artifact kind mapping. Delimited export and AnnData projection
share the authenticated matrix kind check. External abundance declaration
writers and readers share a typed parameter record and borrow its request
strings. The declaration fields and scientific digest remain unchanged.

The grouped-import tests write their abundance fixtures through one helper,
preserving the input rows and their pooling, scaling and refusal checks.
The batch removed 12 Rust lines overall, with 16 fewer lines in test paths
and four more elsewhere.

All 70 focused tests passed on macOS ARM64, including 23 scientific
reference tests and 32 CLI tests covering shared reuse, AnnData export,
typed design and exact scientific replay. Formatting and strict Clippy for
the touched crates passed.

### Verify unpublished cleanup receipts with the shared inventory tracker

Unpublished cleanup checks the terminal attempt and published references in
one SQLite statement per receipt. File trash and unpublished cleanup share
receipt path validation. The unpublished tree verifier uses the same
sorted-inventory tracker as generation checks and hashes files against the
receipt's digest and length directly. The writer already emits sorted
paths. A reordered receipt fails during catalog loading, including during
purge recovery.

Six interleaved pairs on macOS ARM64 verified 32 expired containers and
4,096 diagnostic files. All preview reports matched. SQLite statements
fell from 90 to 58 and preparations from 88 to 56, with 95,744 SHA-256
bytes in every trial. Median elapsed time was 534 ms before and 451 ms
after. An applied purge removed all 32 fixture containers and preserved
the terminal receipts and empty generation selection.

All 108 focused tests passed, including interrupted cleanup, reordered
receipt refusal, and exact scientific replay. Formatting and strict storage
and CLI Clippy passed. The batch added 26 Rust lines outside test paths
and 35 regression lines.

### Reuse the cleanup graph's committed seal for retention bindings

Cleanup verifies each input binding against the consumer seal already in
the graph. One query reads both kinds of permanent pruning edges, including
references to missing or foreign bindings so collection can refuse them.
The graph tracks unresolved retention digests in one map. Binding validation
reuses the sorted request inputs supplied by the catalog verifier, and
permanent FASTQ retention serializes the configured policy directly.

The six-library `micro-ci` fixture moved each pair of reads to identical
basenames at new paths and reattached all six original count generations.
Across ten interleaved previews of the seven committed generations, SQLite
statements fell from 59 to 52, preparations from 25 to 23, and median
elapsed time from 7.65 ms to 7.36 ms. Every preview matched. An applied
cleanup with a foreign binding refused the catalog and preserved all seven
containers in both versions.

The batch removed 23 Rust lines. All 136 focused tests passed on macOS ARM64,
including permanent pruning, reversible cleanup, dependency recovery and
exact scientific replay. Formatting and strict storage and CLI Clippy passed.

### Verify producer lineage from the captured cleanup graph

Generation cleanup checks each committed seal against both catalog indexes
before following producers. It reuses the captured producer inventory,
computes its seal digest once, and checks each input path, digest, and length.
Reachability walks those verified dependencies directly. Ordinary single-result
verification continues to use the indexed producer query.

Ten interleaved pairs on macOS ARM64 covered 15 generations and 46
dependency entries across 14 producers in the six-library `micro-ci`
workflow. Preview reports matched. SQLite statements fell from 58 to 50,
preparations from 21 to 20, and median elapsed time from 9.68 to 7.42 ms.
Applied cleanup refused both a changed producer seal digest and a changed
producer payload witness, with matching consumer index rows and all 15
generation directories preserved in both builds.

All 53 focused tests passed, including interrupted cleanup, binding
verification, historical reuse and output identity. Formatting and strict
storage and CLI Clippy passed. The batch added 28 Rust lines outside test
paths and 18 regression lines.

### Share verified gene-selection rows across TSV and HDF5

The two readers now verify the exact gene ID and decoded floating-point
bits through one row digest. The final source witness check still covers
the original bytes. Known passthrough scans validate every row and omit
the per-row digests. Both source encodings enter the same verified output
writer. The matrix reader checks the full native shape once, and the
selection collector has one entry point for annotated and ordinary rows.

Seven interleaved pairs in each format selected 2,048 of 16,384 rows
with 96 samples on Apple M5. All output SHA-256 digests and resource
estimates matched across versions for each format. Median elapsed time
for TSV fell from 810.39 to 648.31 ms. Native HDF5 was 315.97 and
318.53 ms with the same workload.

The batch removed 25 Rust lines outside test paths. All 240 focused
tests passed, including native/text identity, quoted identifiers and BOM
handling, source mutation and exact scientific replay. Formatting and
strict Clippy for the touched crates and benchmark passed.

### Use one file record through ingest

Download staging, FASTQ registration, and count reconciliation carry the
common manifest file record. The duplicate `VerifiedFile` type and its
unused integrity-source label are gone. Lane layout parses the typed
artifact roles at one boundary. The manifest wire format and the checks
of the named source, expected size, and digest continue to apply.

On six paired `micro-ci` libraries, separate fresh projects matched the
12 preprocessing and quantification request digests and all 24 output
digests for trimmed FASTQs, QC reports, and HDF5 abundance. Both runs
opened 24 decoders across the two stages and hashed 16,860,754 FASTQ
bytes. Both wrote zero temporary FASTQ or private copy bytes. A warm
quantification reused all six results with zero decoder opens.
A separate three-pair interleaved timing used the same six-library workload.
Median wall time was 8.29 s before and 8.37 s after. Both builds recorded
the same FASTQ decode and hash totals in every trial.

The batch removed 155 Rust lines, including 140 outside test paths.
All 295 focused tests passed, with two calibration tests ignored.
Formatting, strict Clippy for the affected crates, and exact scientific
replay passed.

### Bind transfer receipts to the installed download records

The staging operation returns the records it used at the final paths.
Publication carries those records into the manifest, releases the private
transfer descriptors, and checks each completed HTTP receipt against its
source and staged file. Archive sealing still verifies the actual installed
bytes. Catalog order controls transfer and receipt order. The retry fixture
requires an earlier file to reach the private cache before a later file fails.

Three interleaved pairs on macOS ARM64 each downloaded 24 gzip FASTQs in
reverse filename order and an 8 MiB opaque archive in a separate project.
Both builds matched request digests, catalog and payload SHA-256 digests,
receipt order, decode counts, digest byte counts, and peak memory
reservations. Median elapsed time was 2.588 and 2.559 s for the
FASTQ group, and 0.361 and 0.365 s for the archive. The changed-receipt
and same-size archive mutation cases refused publication without a head
or registered artifact.

All 45 focused tests passed, including multifile retry and exact scientific
replay. Formatting and strict ingest and CLI Clippy passed. The batch added
25 Rust lines, including 15 in test paths.

### Batch catalog inserts for run metadata

The single-run and cohort writers use the same transaction. Each run's
normalized fields are inserted in groups of up to 128, with SQL text
reused for each group size. The statements bind original text directly.
The regression fixture spans two groups and checks exact field names and
values, including embedded NUL, Unicode, and quotes. Refresh preserves
run state and removes fields absent from the incoming metadata.

Fifteen interleaved pairs on macOS ARM64 each inserted and refreshed
200 runs. Every trial verified metadata and run state from the real catalog.
The timings are medians, in milliseconds.

| Fields per run | Operation | SQLite statements before → after | Time before → after |
| ---: | --- | ---: | ---: |
| 2 | Insert | 1,006 → 806 | 3.73 → 4.00 |
| 2 | Refresh | 1,206 → 1,006 | 4.41 → 4.75 |
| 48 | Insert | 10,206 → 806 | 28.91 → 22.92 |
| 48 | Refresh | 10,406 → 1,006 | 37.41 → 36.34 |

Both builds prepared nine statements per operation. An experimental JSON
batch had the same statement counts but slower refreshes. The bound-value
implementation removed 10 Rust lines. All 80 focused tests passed,
including resolver, cohort, stale metadata checks and exact scientific
replay. Formatting and strict Clippy for the affected crates passed.

### Merge technical-run metadata while reading sample sheets

Sample planning resolves biological identity using the catalog's declared
ID, sample accession, and run fallback rules. It keeps one row per biological
sample as it reads the TSV. Required model values are normalized and must
agree across technical runs. An optional field with conflicting values
stays blank. Samples and member run IDs keep their deterministic order.

Ten interleaved before and after trials on macOS ARM64 serialized the exact
same plan in every pair. The pooled fixture has 12 runs per biological sample
and 24 annotation fields. Both fixtures contain 200 biological samples.

| Fixture | Median wall time before → after | Median peak RSS before → after |
| --- | ---: | ---: |
| One run per sample | 2.45 → 2.08 ms | 2.11 → 1.91 MiB |
| 2,400 pooled runs | 63.88 → 27.24 ms | 66.56 → 28.46 MiB |

All 217 focused tests passed, including cohort and metadata refresh,
typed model designs, export, and exact scientific output identity.
Formatting and strict Clippy for the affected crates passed.

### Share validated DE design checks with export

Design-only export and correlation admission now use the same DE producer
validation. Export authenticates the catalog request and checks the stage,
engine, and typed contracts. It compares current membership, normalized
model columns, settings, and replication directly. Full request validation
continues to reconstruct the current request with its full input selection.
The test cases retain their independent expectations for typed transformations,
offsets, stale metadata and changes to replication or configuration.

Ten interleaved before and after trials on macOS ARM64 exported counts from
the same sealed result for 200 synthetic libraries and 16 batch levels.
Every trial matched the five output SHA-256 digests, selected generation,
and design, admission and cohort proofs. Median command time was 270.62
and 267.89 ms. Median peak RSS was 43.31 and 42.82 MiB. Both medians held
at 2,853 SQLite statements and 215 whole-file digests. Normalization of the
100-level setup failed in rsdeseq2's Cox–Reid weighted design determinant
before an export fixture was available.

Sixty-one focused tests passed, including strict export, independent
model-validation cases and exact scientific output identity. Formatting
and strict Clippy passed. The batch removed 10 Rust lines overall.

### Write the complete DE manifest once

Native DE carries its output digests and manifest fields out of fitting.
It releases the fitted model and count matrix before writing the final
manifest. Shared DE passes verified copy digests to the same writer.
The writer verifies inputs and adds request identity and configuration
observations before atomically installing the manifest. Final publication
still verifies the complete payload inventory. The publication tests continue
to cover same-size changes to a producer output before admission and during
the capacity wait.

Six interleaved pairs on macOS ARM64 used fresh `matrix-ci` projects with
12 samples and 8,000 transcripts. All 12 strict exports matched the scientific
request and the SHA-256 digests of all ten scientific files.

| Median | Before | After |
| --- | ---: | ---: |
| Command elapsed time | 526.49 ms | 500.14 ms |
| Peak RSS | 53.13 MiB | 52.77 MiB |
| Whole-file digest passes | 46 | 45 |

The batch removed 123 Rust lines including module-local tests. The 92
focused tests covered native fitting, shared reuse, output identity,
publication races and the 23 independent scientific-reference cases.
Formatting and strict Clippy passed.

### Remove unused run and lineage compatibility

The current resolver starts runs in `RESOLVED`. New catalogs validate the
current ingest states with a table constraint, replacing triggers for retired
per-run analysis labels. Seal decoding requires an explicit lineage version.
An earlier seal missing that version leaves its payload in place and cannot
authorize a consumer. Tests that need complete active-run metadata use the
same cohort snapshot as analysis. Progress tests use the bounded reader.
Initialization omits four directories with no current writer.
[Catalog changes](../../docs/adr/0056-require-current-run-states-and-lineage.md)

All 185 focused tests passed, including seal rejection, cohort resolution,
metadata refresh, and exact scientific output identity. A fresh CLI project
confirmed the run-state constraint and the reduced directory layout.
Formatting and strict Clippy for the affected packages passed.

### Write the complete correlation manifest once

Native correlation and shared reuse carry the producer's manifest fields into
publication admission. Admission measures the encoded metadata and verifies
the numerical files and module manifests against their producer digests after
the capacity wait. The shared path also verifies its source and keeps the
sealed source receipt. The final writer binds the current request and records
the installed manifest and its digest together.

Six interleaved before and after pairs on macOS ARM64 used normalized
`matrix-ci` projects with 12 samples, 8,000 transcripts, and Pearson
top-five edges over 500 selected genes after residualization. All 12 strict
exports matched both scientific requests and the SHA-256 digests of all
11 scientific files.

| Median | Before | After |
| --- | ---: | ---: |
| Correlation command elapsed time | 483.23 ms | 467.79 ms |
| Peak RSS | 48.15 MiB | 48.60 MiB |
| Whole-file digest passes | 41 | 40 |
| SQLite statements | 683 | 681 |

The batch removed 49 Rust lines. All 57 focused tests passed, including
correlation and DE admission, concurrent shared reuse, output identity,
module reports, independent numerical references, and strict export.
Formatting and strict Clippy for the affected packages passed.

### Verify the same analysis records for local and shared reuse

Local history, shared reuse, and cached correlation models compare the typed
descriptor's input witnesses to the producer manifest. Both reuse paths
check the manifest's required numerical outputs against the generation seal.
The tests cover a missing witness list, changed input role, and incorrect
output digest. [Reuse contract](../../docs/adr/0057-require-exact-analysis-reuse-evidence.md)

Four interleaved pairs copied one fixed producer's normalization and
residualized Pearson correlation into fresh `matrix-ci` projects. The
producer used 12 samples, 8,000 transcripts, and Pearson top-five edges over
500 selected genes. All eight strict exports matched both request digests
and 11 scientific file digests. Both builds kept the new local heads on the
next invocation. Each stage used the same median whole-file digest count.

| Median elapsed time | Before | After |
| --- | ---: | ---: |
| Shared normalization | 470.82 ms | 423.47 ms |
| Shared correlation | 443.10 ms | 406.40 ms |
| First local normalization after copying | 195.43 ms | 203.26 ms |
| First local correlation after copying | 103.61 ms | 108.81 ms |
| Repeated local normalization | 75.13 ms | 75.14 ms |
| Repeated local correlation | 88.69 ms | 87.84 ms |

Repeated local timings used eight interleaved pairs on one project and
checked that both heads stayed fixed. All 103 focused tests, formatting,
and strict Clippy for the affected packages passed. The batch added 20
Rust lines. Repeated six-line windows covered 90 of 14,993 normalized
CLI test lines, or 0.6%.

### Verify declared abundances through project aliases

The previous build normalized a 12-run `matrix-ci` project using its
original path. The same command through a directory symlink then marked
all 12 runs `QUANT_FAILED`. The current validator compares the resolved run
directories and verifies the declared abundance bytes at the requested
path. It rejects a declaration copied into a sibling run directory even
when the sibling has a hardlink to the same abundance file.

The current build normalized a new project through an absolute symlink
and completed strict export through the symlink, original path, and a
relative symlink. Both selected generations and request digests stayed
fixed, and all 12 runs stayed `QUANT_DONE`. Five exports across the previous
and current builds matched all 11 scientific file digests. The changed
dependency lock fingerprint was the sole request field difference between
builds, so the existing project computed each stage once for the new key.

The TSV parser now uses one borrowed row type and requires the physical
length column at every entry point. Removing the unused owning and Serde
paths removed `serde` and `serde_json` as direct normal dependencies of
`rnaa-formats`. Serde JSON remains a test dependency for frozen HDF5
fixture receipts. The batch added 44 Rust lines including the alias check
and regression coverage. All 79 focused tests, including the 23 numerical
references, formatting, and strict Clippy for the affected packages passed.
[External abundance contract](../../docs/adr/0058-bind-external-counts-to-the-run-directory.md)

### Pass selected receipts through transcript import

DE groups runs using the frozen abundance receipts already indexed by run ID.
Single-run and pooled import consume those receipts directly. The transcript
map is selected once and checked against the reference before import. Tests and
the file-backed benchmark capture receipts before calling the Rust importer.
The former ambiguous mapping-list test exercised an input the new signature
cannot represent. The DE stage still checks for a unique mapping role and
verifies its path. [Import API](../../docs/adr/0059-pass-verified-abundance-inputs-to-import.md)

Four interleaved pairs normalized independent 12-library projects with
8,000 transcripts. All eight strict exports matched the scientific request
digest and all eight scientific file digests. A second set of four pairs swapped
builds across the same projects and used a fresh condition-only design. The
48-library fixture exceeded the 1 GiB allowance during reference setup.

| Median | Before | After |
| --- | ---: | ---: |
| Fresh normalization | 672.04 ms | 722.44 ms |
| Fresh import phase | 103.95 ms | 105.07 ms |
| Peak RSS | 53.53 MiB | 53.21 MiB |
| Condition-only normalization | 610.85 ms | 621.92 ms |
| Condition-only import phase | 83.09 ms | 93.01 ms |

Both builds used 44 median whole-file digest passes in both batches. Individual
import timings increased in some pairs and decreased in others. The batch
removed 52 Rust lines. All 74 focused tests, including the independent R
references, exact scientific output checks, and pooled imports, passed.
Formatting and strict Clippy for the affected packages passed.

### Store each transcript ID once during import

The first sample now records each normalized ID directly in the transcript
index and looks up its gene during the same read. A temporary vector of
borrowed gene names replaces the second owned copy of each transcript ID.
Once the importer assigns numeric gene positions, it drops the full mapping
before decoding the remaining samples. Each sample still contributes values
in file order, and gene names remain sorted.

The file-backed import benchmark used 24 TSV samples of 50,000 transcripts
with four Rayon threads and the unoptimized Cargo dev profile on macOS ARM64.
Each process ran a warmup and five timed imports. Four alternating pairs
produced the following median process results. Peak RSS includes fixture
construction.

| Measurement | Before | After |
| --- | ---: | ---: |
| Median timed import | 782.51 ms | 793.52 ms |
| Peak RSS | 47.89 MiB | 41.87 MiB |

The first implementation assigned genes by walking the hash table after the
read. Its paired benchmark was 10% slower. Assigning genes during the read
reduced that difference to 1.4%, with individual pairs moving in both
directions. The batch removed one Rust line. All 59 focused tests passed,
including the independent R references, pooled import, and exact scientific
output checks. Formatting and strict Clippy for the affected packages passed.

### Execute the DE job directly

The DE job carries the thread count used for import and fitting. Completed
files in an owned generation are protected before their digests are recorded.
The native fit captures those receipts in the same path-indexed collection
passed to the analysis manifest writer. It removes the temporary manifest
output list and its separate receipt role. The writer still authenticates
the inputs and records the output receipts in producer order.
[Rust API](../../docs/adr/0060-execute-the-de-job-directly.md)

The batch removed 37 Rust lines. All 91 focused tests passed, including
the 23 independent scientific-reference cases, exact tiny-pipeline output
identity, native and shared DE publication, and failure and retry cases.
Formatting and strict Clippy for the affected packages passed.

### Retire annotation of TSV-era sparse edge payloads

The annotation planner takes native HDF5 for sparse edge payloads and
writes native HDF5 sidecars. The edge reader dispatches by the registered
artifact kind. Module sidecars continue to use TSV. Portable edge exports
still support TSV and CSV.

Annotation tests now exercise native sidecars for quoting, missing genes,
header-only results, rewritten inputs and atomic replacement. The export
test compares decoded fields directly to the fixture records. The batch
removed 20 Rust lines. Formatting, strict Clippy and 57 focused tests
passed, including exact scientific output identity and shared correlation.

### Read report and export receipts with their generation heads

Initial export sizing reads the selected DE and correlation heads together
with their registered outputs. The same query serves the upstream DE
matrix of a strict correlation-only export. Export still verifies the
payloads during execution and before publishing the bundle. Project reports
read their reference producer and its manifest witness together. Sealed DE
tables dispatch by registered HDF5 artifact kind, and portable reports
continue to read delimited exports.

Four alternating pairs per workload used Cargo dev binaries on macOS ARM64.
The eight 200-library reports matched byte-for-byte, and the five inspected
catalog tables matched throughout. The 12-library export fixture matched its
selected generations, request digests and every file digest for each mode.

| Workload | SQLite statements before → after | Median elapsed before → after |
| --- | ---: | ---: |
| Project report | 112 → 107 | 437.0 → 436.1 ms |
| Strict export, 19 files | 644 → 642–643 | 351.8 → 358.6 ms |
| Strict correlation export, 6 files | 642 → 640 | 212.0 → 207.2 ms |

Formatting, strict Clippy and 37 focused tests passed, including exact
scientific identity, portable reports, and sealed-payload rejection.
The batch added 16 Rust lines.
[Paired report and export measurements](../../bench/baselines/2026-12-01-report-export-reads-macos-arm64.json)

### Write correlation sidecars directly to their staged outputs

The same row formatter writes to the HDF5 edge writer or the budgeted
temporary file descriptor. The separate output adapter and its heap
allocation are gone. Plain TSV uses the descriptor already opened for
atomic publication. The input reader still finishes verification before
the sidecar replaces its destination. Edge statistics use the same TSV
writer configuration as the other correlation tables.

The annotation benchmark replayed 100,000 HDF5 edges, 20,000 module
membership rows and 100,000 rank rows against 1,101 annotations with
quoted symbols. Its memory and output allowances matched and the three
published files were byte-identical.

| Output | SHA-256 |
| --- | --- |
| Annotated edges | `8555dbfd7098a2ede43d6dd5bb9c0591be3882dc27b7eb4dd184c651f26fdac4` |
| Annotated module ranks | `89dce75046b4d4ad2e7546c5ddfad334762c6246fcd5f9fb3ab63d5d3d2f1b3b` |
| Annotated module genes | `eeb7095199a9e0c61b8aee572cf049d02e38de176ee39c34b92b425a674bb97d` |

Formatting, strict Clippy and 47 focused tests passed on macOS ARM64.
Coverage includes cancellation, changed input, resource refusal, exact
edge probabilities and survey validation. The batch removed 39 Rust
lines and one source file.

### Verify the selected head through the production API

The generation verifier that took only a group and subject was used by
fixtures. They now read the expected head and call the production
verifier. The verifier checks that the same head is still selected before
authenticating its payload under the maintenance pin. Storage callers also
use one seal verification method with an explicit fence.

Resource pool fixtures call the same bundle admission method used for
pressure relief. The unused pool forwarding method is gone. Formatting,
strict Clippy and 138 focused tests passed on macOS ARM64. The checks
covered damaged seals, pruning evidence, restore, publication rollback,
and atomic bundle admission across processes. The batch removed 18 Rust
lines overall.

### Reuse validated lineage during payload verification

`lineage --verify` reads each generation's catalog lineage once for the
report and payload check. The same validated seal drives filesystem
verification under the maintenance pin. The history queue enrolls each
producer once even when several edges point to it.

Five alternating pairs per scope used the same six-library `micro-ci`
project on macOS ARM64. The full history covered 15 generations and 46
edges. DE history covered 14 generations and 38 edges. All JSON reports,
whole-file digest counts and SHA-256 byte totals matched. Bare lineage
and DE history without payload verification also matched.

| Scope | SQLite statements before → after | Median elapsed before → after |
| --- | ---: | ---: |
| Full verified history | 192 → 108 | 99.48 → 92.04 ms |
| Verified DE history | 160 → 100 | 93.21 → 87.91 ms |

Each scope prepared one additional statement to check retirement.
One full-history candidate trial took 1.61 seconds. It remains in the
record. Formatting, strict Clippy and 31 focused tests passed, including
corrupt payload reports, retired generations and input binding checks.
The batch added 39 Rust lines.
[Paired lineage runs](../../bench/baselines/2026-12-01-lineage-single-pass-macos-arm64.json)

## Keep the download outcome recorded by its owner

Status and quantification startup use the download outcome recorded by
publication, failure or recovery. The retired fallback promoted runs
from the presence of a registration and could clear a failed transfer's
diagnostic while a prior archive remained registered. The regression test
preserves that failure and still refreshes QC from a sealed report.

The batch removed 101 Rust lines. Both rounds of three alternating trials
per build on macOS ARM64 produced byte-identical status JSON. The table
shows the second round after warming both executables.

| Catalog | SQLite statements before → after | Median elapsed before → after |
| --- | ---: | ---: |
| 1,024 queued runs | 55 → 49 | 86.63 → 84.28 ms |
| Six completed libraries | 59 → 54 | 17.22 → 16.43 ms |

One updated queued run in the first round took 1.24 seconds. The record
includes all trials. Formatting, strict CLI Clippy and 58 focused tests
passed, including download retry, SRA recovery, and the exact 45-table replay.
[Paired status measurements](../../bench/baselines/2026-12-01-recorded-download-status-macos-arm64.json)

## Restore original registrations during count reconciliation

Count recovery verifies the selected generation and restores its original
registrations, including any shared ownership. Its transaction rechecks
the selection and input binding before recording the recovered state.
The branch that prepared new shared owners during reconciliation is gone.
Fresh view publication takes a resource allowance. Reading an existing
count manifest also avoids rebuilding the producer's output object.

Three paired debug trials on macOS ARM64 reset the state of 24 completed
libraries, removed their active abundance registrations, and enabled a
fresh shared store. Both builds kept all selected generations and the
same 24 request digests and abundance files. Each candidate trial restored
all 24 original rows. Each control trial assigned 24 new shared owners.
Both builds opened zero FASTQ decoders and started zero new count attempts.

| Median across three trials per build | Before | After |
| --- | ---: | ---: |
| Recovery elapsed | 2.056 s | 0.399 s |
| SQLite statements | 3,347 | 1,715 |

Formatting, strict Clippy for the affected crates, and 59 focused tests
passed. The tests covered shared publication, count recovery, retained
inputs, and exact scientific output verification.
[Paired count registration measurements](../../bench/baselines/2026-12-01-count-registration-repair-macos-arm64.json)

## Read retained binding proofs from their stored receipts

Retained-input lookup reads the committed seal in the producer query.
Pruning verification reads a binding and its committed count seal together.
Both checks keep the file identity, manifest digest, and exact dependency
requirements. Binding and dependency checks hash the compact JSON stored
by their writers and reject changes to the stored bytes.

Six interleaved pairs on macOS ARM64 each repeated the same verified lookup
256 times in a warm debug test process. The fixture binds an equivalent
FASTQ from a newer download to historical counts and prunes that read.
All 3,072 lookups returned the expected manifest artifact. Neither build
read the pruned file.

| Median across six trials per build | Before | After |
| --- | ---: | ---: |
| Elapsed | 106.092 ms | 94.763 ms |
| SQLite statements | 2,560 | 2,048 |

This benchmark measures one catalog path in isolation.
[Paired receipt measurements](../../bench/baselines/2026-12-01-retained-binding-proof-macos-arm64.json)
