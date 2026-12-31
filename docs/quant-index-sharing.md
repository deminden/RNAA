# Shared quantification indexes

Fresh work now performs a bounded [index layout preflight](quant-index-resources.md)
and checks the estimated loading peak against its declared capacity before FASTQ
staging. The plan is an execution observation shared with the frozen group identity.
Owned CLI work now reserves scan/index/run capacity from the common local pool.
See [resource reservations](resource-reservations.md#current-quantification-integration).

A quantification phase owns one lazy, read-only kallistors counting index for its
compatible worker group. Concurrent workers and later waves share that allocation.
Each worker still owns its FASTQ readers, pseudoalignment counts, fragment/bias
observations, EM state and output files. Threads, strand and layout options remain
per run. The loader and scientific algorithms are unchanged.

The scheduler freezes the selected reference index descriptor before the first
quant worker claim. Constructing the group does not load an index. Historical
selection and reconciliation return before index loading, so healthy cached count
outputs do not require a loaded graph. The first actual quantification loads it;
other workers wait for that load and then borrow the same immutable allocation.
The group retains it for subsequent waves while capacity permits and releases it
when the group and its workers finish. Its resident memory claim lives with the
graph. Cold loading and first-run working capacity are admitted atomically; later
runs reserve only their own working state. There is no permanent process-global cache.

Kallistors 0.6.4 adds `quant --batch` to its standalone CLI. It saves repeated
index loads when processing samples in order. That fixed cost can account for
more of the runtime with small libraries. RNAA uses its in-process index group
for libraries of all sizes and keeps input checks, resource claims, and
publication per library. The 200-library replay with Kallistors 0.6.4 recorded
one successful index load across all sample manifests. Standalone batch is
deferred because RNAA already shares that load, including for small libraries.
[Kallistors 0.6.4 release](https://github.com/deminden/kallistors/releases/tag/v0.6.4) ·
[RNAA replay](../review/reports/WP1.md#buffer-compressed-preprocessing-output)

An idle graph may be evicted on a memory wait when the pool has no active CPU
owners, or by the scheduler when no quant work is ready or active. Active runs
protect their graph references. Eviction allows other projects and upstream
preprocessing to make progress and may require a later reload. Separate processes
coordinate capacity but still load independent graphs. A group rejects mixed
resource pools or admitted/unadmitted graph use.

The descriptor binds the reference path, SHA-256 and serialized byte count. Every
use verifies the frozen file, and an initial load is checked again before it is
installed. Quantification checks it once more before writing its manifest. A cached
graph cannot authorize a changed file or a different selected reference. Existing
reference-generation, input and publication fences remain in force. A normal
loading error installs no cached value and leaves the group available for retry;
a loader panic poisons the group and fails subsequent callers explicitly.

Library callers create a `QuantIndexGroup` from a frozen `REFERENCE_INDEX`
manifest artifact and the configured `QuantStrand`, then call
`QuantIndexGroup::quantify` with the run, the selected index path, and its
`QuantDestination`. Put the reference manifest path in
`reference_manifest` and the verified read witnesses in `inputs`.
Quantification maps the trimmed group when supplied and the original group
otherwise. Use
`Fence::never()` when the caller has no cancellation probe.
Reuse the group across calls to share the authenticated index. Supply an owned
`ExecutionResources` context to coordinate resource admission, as the CLI does.
Pass the selected reference in the destination to bind it in the manifest.
The returned `ProducedQuant` contains the output paths and the three artifact
digests. Callers publishing results also manage input, reference and transaction
guards.

## Execution observations

`quant.match_cache_mb` sets a separate exact-match lookup-cache allowance across
the mapping threads of each run, defaulting to 256 MiB (64 MiB before 0.15.3; an existing `rnaa.toml` keeps its
value). With five human runs of 2.5 GB and three mapping threads, 256 MiB took
38% less processor time than 64 MiB, and 512 MiB saved no more. `quant` and `run` accept
`--match-cache-mb N`. Zero and unaddressable sizes fail validation. RNAA may
lower the allowance before mapping to leave room for the index and streaming
read buffers under the pool's memory limit. The library rounds individual
thread tables down to powers of two. A run gets more than 64 MiB only if a quarter
of the memory limit stays free beside it, for reads that need more than expected. Manifests record both requested and
allocated bytes. Status prints the configured per-run MiB. This allowance covers
only the exact-match cache, not the graph, other lookup structures, reads or EM.
The engine restores its default 8 MiB thread-local table on scope exit; run memory
accounting includes that transient capacity. Mapping executes in a joined scoped
thread so private thread-local allocations end before its resource guard drops.

Upstream's automatic policy assigns 512 MiB for one or two mapping threads and
larger tiers for more threads. Applying that policy independently to many RNAA
runs multiplied memory use even for tiny inputs. RNAA now passes an explicit
per-run allowance. Cache size is an execution setting; numerical equivalence and
resource-only reuse checks include different cache allowances.

New quantification manifests include `parameters.index_execution` with a process
group label, loader/engine identity, index digest, serialized byte count and load
attempt/success/eviction counters. `parameters.resource_execution` adds the working
estimate and independently owned index/run reservation descriptors for admitted
work. The cold loading estimate includes the captured FASTQ inventory. The
initial reservation covers the larger of that estimate and the resident graph
plus mapping memory. These observations do not enter the scientific request.
Changing worker allocation or using a shared index does not invalidate healthy
count generations or rewrite their original manifests. Scientific strand changes
still select or compute the appropriate distinct generation.

Reference preparation retains the index SHA-256 in the catalog once its file
identity has settled. Later quantification can reuse it across invocations.
`rnaa lineage --verify` rereads the index and other payload bytes directly.

`index_bytes` describes the serialized file, not resident memory. Sharing an
index does not impose a memory ceiling. Shared CLI reservations account for its
estimated resident lifetime and per-run work. Downloads also reserve their transfer
and publication phases. References admit decoded planning and native publication.
The combined workflow replay checked memory bounds on both pinned cohorts.
[Workflow qualification](../review/reports/WP6.md#qualify-buffered-workflows-on-both-pinned-cohorts)

## Verification and scale probe

Real-index tests check shared pointer identity and lifetime, lazy construction,
failed loads, same-size corruption and reference mismatch. Six concurrent
scientific attempts match independently loaded abundance tables and run metrics
for single/paired layouts, all three strand modes and different thread allocations.
Native CLI checks exercise multiple worker waves, resource-only
reuse, scientific strand changes, historical selection and one failed run followed
by repair while preserving the other successful generations.

To measure loading separately from reference construction:

```sh
cargo build --release --locked -p rnaa-bench
python3 scripts/benchmark_quant_indexes.py \
  --transcripts 1000 2000 --length 600 --workers 1 4 --match-cache-mb 64 512 \
  --report target/release-evidence/quant-index-scale.json
```

The probe builds each deterministic reference in a separate process. Each measured
process prepares a temporary owned quantification attempt per worker and starts
the timer before loading and mapping. All workers share one resource pool and
quantify 64 mapped reads apiece, retaining the loaded groups until every worker
finishes. Independent mode gives each worker its own group. Shared mode gives
all workers one group. With one mapping thread per run, 512 MiB
matches upstream's former automatic allowance. Reports include observed load counts,
identical abundance hashes, elapsed time, process peak RSS, platform/toolchain and
source hashes. Peak RSS includes fixture setup, validation, mapping, EM and output.
Each attempt writes results inside its temporary generation for comparison before
the fixture removes the project.
