# Scientific results across projects

Native quantification can reuse a complete result produced by another project
using the same shared store. Configure each project with an absolute shared root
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

This extends complete native count results. Normalization/DE/correlation matrix
reuse across projects and broader semantic equivalences remain implementation
work; shared HDF5 blob deduplication alone does not establish those contracts.

## What a consumer verifies and publishes

The shared catalog holds discovery pointers to project generations. A pointer or
an HDF5 blob alone is insufficient. The consumer checks the exact current request,
source project identity/schema, committed generation, complete sealed inventory,
lineage, native manifest and all required outputs. Retired, missing, corrupt,
unsupported-schema and incomplete sources cannot become successful results.
Other healthy candidates are considered before native recomputation.

The source project is opened read-only, without migrations, recovery, backfill or
durable pin-row writes. A shared OS maintenance lock protects its payloads while
they are inspected and copied. Inspection reserves decoded metadata memory before
parsing and checks the consumer's ownership/cancellation throughout verification.
Growing metadata is rechecked after admission; large retained-history estimates
still require separate qualification.

The consumer copies native schema-1 `abundance.h5` and `run_info.json` onto
independent local inodes, verifying the bytes actually consumed. Copy memory and
future local/shared disk writes have explicit reservations. Its new sealed
generation records current local input/reference lineage and a `shared_result`
origin receipt in `rnaa_quant_manifest.json`. The receipt identifies the original
generation, seal/registry evidence and manifest digest. Original execution
statistics remain identified as producer observations, rather than a claim that
the consumer ran the native engine. HDF5 values and run statistics retain the original
computation; call/time remain in run statistics, outside the HDF5 data identity.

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

New results use the [native HDF5 contract](quant-storage.md). Historical TSV count
generations remain frozen, and new requests recompute under the explicit payload
format rather than silently converting or sharing an incompatible result.
