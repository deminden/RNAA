# Correlation computation and limits

Correlation prepares input rows once for Pearson, Spearman and bicor, then
computes bounded tiles. Spearman ranks the original values with average ties;
bicor uses WGCNA's default biweight preparation and individual Pearson fallback
for zero MAD. Kendall and HellCor use the pinned mincorr cross-matrix APIs; their
private row preparations are currently repeated per tile. All five methods pass
the checked-in [independent R references](../validation/scientific/README.md).

Top-k keeps at most k candidates per row in the current stripe and never builds
the full gene-by-gene matrix. For G genes, S samples and fixed block size B, its
numerical storage grows with `G*S + B*k + B*B`, plus bounded method scratch.
Dense and threshold outputs keep one stripe, bounded by `B*G`, and write rows in
input order. Dense disk output still grows quadratically. Threshold output may
also contain every distinct pair when the threshold is zero.

Top-k edges are directed, exclude self/undefined pairs and sort by descending
absolute coefficient, then original target order for exact ties. Threshold edges
use the inclusive absolute threshold, emit only the upper triangle and preserve
source/target input order. Constant-row pairs remain undefined; dense HDF5 preserves undefined IEEE values and its text export writes
`NaN` for them and edge outputs omit them. Variable-row self-correlations are one.
Coefficients within eight machine epsilons of -1/1 become exact endpoints, with
raw independent estimates retained in the validation corpus. Algorithm revision 7
invalidates old correlation requests for this policy/kernel change.

## Edge statistics (algorithm revision 8)

Pearson and Spearman edge tables have two further columns after `r`:

- `p_value`: two-sided test of zero correlation from the t distribution,
  computed as `I_{1-r^2}(df/2, 1/2)` so very small values keep their precision.
  Without adjustment `df = n - 2`. After residualisation the coefficient is a
  partial correlation and `df = n - 1 - rank([1, X])`, where `X` is the frozen
  adjustment design (for an intercept model with `q` further independent
  columns, `n - 2 - q`). Zero degrees of freedom give `NaN`.
- `q_value`: Benjamini–Hochberg adjustment over every evaluated pair in the run
  (each unordered pair with a defined coefficient once), not only the written
  edges. All pairs are counted in a 2^20-bin histogram of `|r|`; pairs that
  share a bin with a written edge but were not written (including exact ties)
  are not counted towards its rank, so the reported value is never below the
  exact BH value and is monotone in the p-value. The manifest's
  `edge_statistics` records the degrees of freedom and the number of evaluated
  pairs.

Spearman p-values use the same t approximation as R's `cor.test(method =
"spearman", exact = FALSE)`. Kendall, biweight midcorrelation and Hellinger
tables keep three columns. Computing the statistics stages the table once in
the correlation directory, so the disk claim is twice the output estimate, and
the histogram adds 40 MiB to the working estimate.

The example configuration includes:

```toml
[corr]
block_rows = 256
max_memory_mb = 1024
max_output_mb = 65536
```

Both limits use MiB. Before loading the numerical matrix, a streaming shape scan
estimates the numerical working payload, growable buffers, method scratch and
worst-case output size. Invalid limits/modes or estimates over either cap fail
before creating correlation output. Dense output uses a native binary growth plan;
edge output estimates allow unusually long decimal representations and quoted
identifiers. Neither mode materializes the complete network as an extra output buffer.
Reduce genes/k/block size or raise the declared limit when appropriate. Resource
settings do not enter the scientific request identity. Changes to block size or
thread count preserve exact edge ordering in the allocation regression gate.

Correlation reuses a small query-only database connection for hot ownership
checks. Every callback still queries current cancellation, owner, token and lease
rows; no positive decision or read transaction is cached. Replacing the named
catalog invalidates the session. Atomic operations use their own current
transaction, and publication writes retain their independent transaction fence.

These payload admission estimates are not process RSS or OS memory caps. For fresh
CLI work, larger upstream metadata preparation, request/model preparation, gene selection, adjustment, network computation, module validation/computation and
annotation make cooperative shared resource reservations; the network reserves estimated memory and primary-output disk space
before computation. Other phases remain outside complete shared admission, and
runtime/allocator overhead and unrelated processes can exceed estimates. See
[resource reservations](resource-reservations.md#correlation-resource-coordination)
for the precise scope. Module enrichment uses
[bounded graph/PCA/enrichment work](module-enrichment.md) with the same limits
and an owned thread pool. Its inspection uses fixed buffers, allocating reads
enforce the admitted shape, and consumed input hashes are checked before output.
Module tables and their manifest share an enforced output-byte cap. Source input is
expected to remain immutable during computation; owned CLI generations provide
the existing publication/content guards.

[Gene selection](correlation-selection.md) now has separate inspection and
execution claims, authenticated HDF5/TSV input shapes and a selected-table write cap.
Filtered requests record selection revision 1 to preserve data-row BOM identifiers;
older filtered results recompute while retained generations remain available.

[Adjustment](correlation-adjustment.md) has separate inspection/execution claims,
reuses the frozen analysis model and streams rows under consumed-shape/digest
guards. Its disk reservation includes the adjusted matrix and exact model JSON
encoding; both writes have byte caps. Model reload memory is reserved separately
within each phase; native decomposition still has coarser cancellation.

[Early model preparation](correlation-model-preparation.md) now rejects oversized
formula expansion before the native builder using `corr.max_memory_mb`, with
fixed source/depth limits and checked structural bounds. Its residualization
inputs now have fixed-buffer shape inspection and bounded, digest-verified reads.
Input-contract revision 1 requires one correlation recomputation while retaining
earlier generations. Fresh source inspection, disposable table planning, native
construction and private request freezing now have shared claims. Models are
evicted before later waits and reloaded under adjustment/publication admission.
Exact-source cache proofs avoid refitting, with larger proofs separately admitted.
Larger producer/custom metadata reads now have inspection/execution claims and
capped atomic writes. Frozen producer metadata proof avoids another native DE fit.
Initial reads, retained startup objects, nested upstream validation readers and
bounded small metadata/cache envelopes remain outside complete shared admission.

[Annotation sidecars](correlation-annotation.md) have separate inspection and
execution claims, bounded consumed inputs and one enforced sidecar output cap.
Final correlation sealing and catalog publication use separate
`corr.publication-inspect` and `corr.publish` claims. Inspection uses one CPU and
64 MiB, retaining at most 4096 payload entries, depth 64 and a 16 MiB encoded
inventory. It counts request metadata without constructing a JSON tree and sizes
catalog collections, historical producer/binding documents and JSON witnesses.
After releasing inspection, publication reserves one CPU, estimated decoded
metadata/model-reload memory and future local metadata/SQLite writes together. It repeats the
plan and payload fingerprints after any wait; changed inputs fail before sealing.

The generation owns the reservation through final reference/QC/settings checks,
manifest/descriptor writes, sealing, the atomic commit and decoded seal/request
lifetimes, including rollback. Scoped catalog rows, JSON documents, configuration
reads and payload inventories reject growth beyond their admitted limits.
Hashing and streamed JSON writes check cancellation. Correlation registers local
paths; this path does not copy results into the shared store. SQLite/WAL overhead
and decoded memory are conservative estimates, not OS allocation/write ceilings;
qualify them on larger retained histories. Native JSON decoding/canonicalization
and individual SQLite operations still have coarser cancellation boundaries.

Manifests record configured limits, estimated bytes, evaluated/undefined entries,
maximum tile/stripe size and maximum retained edge count. A process-level scale
probe is available:

```sh
cargo build -p rnaa-stages --example correlation_scale --release
/usr/bin/time -l target/release/examples/correlation_scale 4000 16 10 64 2 pearson
```

On Linux use `/usr/bin/time -v`. Arguments are genes, samples, k, block rows,
threads and method. The probe generates deterministic input in a temporary project,
reports correlation wall time/output bytes/counters as JSON and removes its data.
The external measurement includes process startup and input generation. Release
profiles, representative public cohorts and supported-host measurements remain
required before setting production performance guarantees.

The initial [development-profile measurements](../validation/correlation-scale/README.md)
record 2,000/4,000-gene top-k runs with raw process RSS, output sizes and source hashes.
