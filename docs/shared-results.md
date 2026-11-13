# Scientific results across projects

Native quantification, normalization/DE and correlation can reuse a complete result
produced by another project using the same shared store. Configure an absolute root
or a project-relative path resolving to the same store:

```toml
[storage]
shared_root = "/path/to/shared-store"
```

Then run `quant` normally in each project. Each project still establishes its own
current input, reference, preprocessing and QC evidence. A matching result skips
native quantification/index loading; it does not skip those prerequisite checks.
The shared request matches input roles, filenames, SHA-256 values, sizes and lane
multiplicity, native scientific settings, index bytes and engine identities.
Input order and CPU/thread allocations do not change that request. Different
read content, an extra lane, a changed reference or fragment-length setting cannot
select the old result.

Run `normalize` or `deseq2` normally to reuse a matching complete analysis. Their
request includes abundance content, mapping/annotation inputs, sample membership,
typed model values, design, contrasts, transform, import policy and engine/contract
versions. Unused metadata, local paths and resource settings can differ while the
scientific request matches. Normalization and DE have separate request stages;
a reversed contrast or changed model/count input requires a different result.

Run `corr` normally to reuse a complete matching network and optional modules.
Its request binds matrix content, gene-selection inputs/algorithm, adjustment and
typed model, method/output settings, annotations, pathways and engine/contract
versions. Dense, top-k and threshold output are supported, with either no adjustment
or residualization. Equivalent local metadata/path observations can differ while
the scientific request matches. Fresh numerical correlation outputs now use verified
immutable project views. Broader semantic equivalences, remaining input/reference
payload views and retained migration remain open.

## What a consumer verifies and publishes

The shared catalog holds discovery pointers to project generations. A pointer or
an HDF5 blob alone is insufficient. The consumer checks the exact current request,
source project identity/schema, committed generation, complete sealed inventory,
lineage, native manifest and all required outputs. Retired, missing, corrupt,
unsupported-schema and incomplete sources cannot become successful results.
Other healthy candidates are considered before native recomputation.

The source project is opened read-only, without migrations, recovery, backfill or
durable pin-row writes. A shared OS maintenance lock protects its payloads while
they are inspected and copied. Initial verification admits CPU and decoded source
metadata together. Before header, copy or publication capacity waits, consumers
drop the decoded foreign proof and return its metadata allowance, retaining only a
bounded identity and the maintenance pin. The next phase atomically admits source
metadata plus its complete work request, then reauthenticates the canonical
scientific request and complete seal/registry evidence before reconstructing the
proof. A changed source, consumer attempt, pool or growing metadata is rejected.
Large retained-history estimates still require separate qualification.

The consumer copies native schema-1 `abundance.h5` and `run_info.json` onto
independent local inodes, verifying the bytes actually consumed. Copy memory and
future local/shared disk writes have explicit reservations. Its new sealed
generation records current local input/reference lineage and a `shared_result`
origin receipt in `rnaa_quant_manifest.json`. The receipt identifies the original
generation, seal/registry evidence and manifest digest. Original execution
statistics remain identified as producer observations, rather than a claim that
the consumer ran the native engine. HDF5 values and run statistics retain the original
computation; call/time remain in run statistics, outside the HDF5 data identity.

For normalization/DE, all raw, normalized and transformed matrices, size factors
and contrast tables are copied byte-for-byte onto independent local inodes.
`model_design.json` and `sample_metadata.tsv` are rebuilt from the frozen current
request and current metadata schema, without a second native fit. The new
`deseq2_manifest.json` records current local input/output witnesses and a
`shared_result` receipt. A sealed private copy of the producer manifest preserves
its fitting diagnostics and original execution observations. These independent
numerical HDF5 payloads now become verified read-only shared project views during
fresh local publication. Complete local copy fallbacks and global blob/owner writes
are admitted before any view replacement. Decoded designs and foreign source claims
are released before this final wait; the complete source/work bundle is revalidated
and held through commit. Existing committed files are not rewritten.

Correlation consumes verified copies of adjusted/selected matrices, complete network
output, annotations and optional module tables, then publishes them as read-only
independent-inode views over global content. All current numerical outputs have
separate durable file owners, including identical-content files. A private selected matrix is
copied only if it occurs in the sealed source inventory; selecting every row can
legitimately leave no such file. New producers register this auxiliary file as
`SELECTED_MATRIX`; older sources with a sealed unregistered selection remain eligible.
Only that exact authenticated optional file can extend the fixed public registry
contract. Other extras or incorrect roles are refused. Residualized model output
uses the current schema.
Network/module manifests have current local identities, input/output witnesses and
sealed producer receipts. Their original numerical diagnostics and execution
estimates remain explicitly producer observations. A reused generation can itself
become a source without requiring the original project to stay available.

Head selection, registrations, state and attempt success still use the normal
project transaction. Failed copy/publication or cancellation preserves prior
results and releases the reader and copy reservations. The shared HDF5 ownership
handoff includes the consumer's new generation. Its complete local outputs remain
readable if the source project is later retired or becomes unavailable.

## Concurrency and interruption

A per-request OS lock covers lookup, computation and publication. Competing
projects wait without CPU or working-memory reservations; idle resident indexes
are released before contention/inspection. Active indexes remain protected by
their users. Waiting checks cancellation and uses `resources.wait_seconds`; a
heartbeat timeout cannot steal a live producer's request lock.

Analysis request preparation has separate bounded inspection, planning and native
design claims. The full request is then frozen into authenticated private work;
only its compact stage/digest key survives the producer wait. Copy admission
includes the current metadata, request decoding, future files and retained source
inspection allowance. Inputs, schema, eligibility, reference and owned attempt are
checked again after waits and before publication. Large-cohort estimates still
need qualification; admission is cooperative rather than an allocator ceiling.
Source metadata is part of the complete next-phase bundle, so different request
keys cannot each retain a foreign proof while waiting for memory needed to copy
or publish it. Final correlation publication reserves shared discovery-index writes
as well as local metadata. Shared count publication also includes the current SRA
extraction-source recheck, using the same CPU allowance through commit rather than
entering a nested CPU wait. Small resident current-input witnesses remain retained;
this is not complete admission of every startup object or workflow allocation.

A discovery pointer is persisted after sealing and before the project commit.
Readers always require the source generation to be committed and fully verified.
An aborted producer therefore leaves an ineligible pointer. A crash immediately
after project commit still leaves enough discovery evidence to reuse the result,
without depending on a post-commit shared-store update. This is a verified handoff
between two catalogs, not a distributed SQLite transaction.

Source maintenance skips a pinned reader. Shared blob GC follows the existing
project ownership rules; discovery rows do not keep retired project data alive.
Unavailable and stale pointers remain harmless candidates for later inspection.
`storage status` reports `scientific_result_candidates` as a discovery count, not
as a verified reusable-result or byte count. Index-history maintenance and larger
combined-workflow/resource/crash qualification remain in the roadmap.

## Compatibility and evidence

Opening a shared store upgrades its catalog to schema 3, adding the request index
without changing blob ownership. Older RNAA binaries that support only schema 2
cannot open the upgraded store; preserve the matching store/project backup for
rollback. Source projects must have the current understood schema. An older or
newer source is skipped without modifying it.

Core tests cover read-only inspection, pinning, consumed-byte corruption,
cancellation, retired/unavailable sources and the pre-/post-project-commit
discovery boundary. Whole-command native tests cover two projects sharing all
HDF5 and statistics outputs, concurrent single computation, resource-only reuse,
input/lane/reference changes, failed registration/retry, cancelled request waits
and independent readability after source loss. These deterministic fixtures do
not qualify arbitrary large retained histories or full power-loss behavior.

Whole-command analysis tests cover complete normalization and contrasted DE reuse,
current metadata/schema, independent files and source loss, one computation across
concurrent projects, changed scientific inputs/settings, corrupt-candidate fallback,
failed registration/retry and cancelled or changed-input producer waits. The same
16 pinned scientific references continue to exercise the unchanged engines.
Correlation tests exercise every network mode, both adjustment modes, optional
selection files/modules, independent numerical files, current model/metadata and
module lineage, strict export after source loss and reuse through another consumer.
They also cover concurrent single computation, failed registration/retry,
private-file corruption fallback, producer-wait cancellation/changed metadata and
prompt refusal of impossible retained-source/publication memory combinations.

New results use the [native HDF5 contract](quant-storage.md). Historical TSV count
generations remain frozen, and new requests recompute under the explicit payload
format rather than silently converting or sharing an incompatible result.
