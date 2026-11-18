# Phase 2 — kernels RNAA owns, and Phase 1 results

## Measured effect of Phases 1 and 2 (micro-ci, 2 threads, 4 GiB, Apple M5)

| | eefa547 + counters | after Phase 2 |
| --- | ---: | ---: |
| `quant-only` wall time | 12.35 s | 1.02 s |
| samples per hour | 1,749 | 21,188 |
| FASTQ bytes hashed per input byte | 19.0 | 1.0 |
| index bytes hashed per index byte | 90.0 | 1.0 |
| whole-file digest passes (quant) | 682 | 178 |
| SQLite connections opened (quant) | 6,379 | 90 |
| probes reaching the catalog (quant) | 5,795 | 408 |
| `de` wall time | 0.61 s | 0.30 s |
| probes reaching the catalog (de) | 8,979 | 86 |
| full test suite | 62 min | 13 min 50 s |

Result files: `bench/baselines/2026-11-17-eefa547-metrics-micro-ci.json` and
`bench/baselines/2026-11-17-phase2-micro-ci.json`. CI counter limits were
lowered accordingly. FASTQ decode passes per file are still 2 (WP1.3 open) and
private HDF5 copies remain (WP1.5 open).

## WP2.1 Dense import

String-keyed `BTreeMap`s replaced by a transcript index fixed by the first
sample and dense per-gene arrays; each sample is accumulated in its own row
order, so every sum is formed in exactly the previous order. Count mode is an
enum parsed once. One validity predicate (`rnaa_formats::quant_h5::valid_abundance`)
serves the HDF5 writer, the importer and technical-replicate pooling. Samples after the first are now read and decoded in parallel (batches of one
sample per thread of the stage's pool; the DE stage installs a pool of its
admitted CPU threads around import) and then summed one after another in
sample order, because the unmapped-length fallback accumulates across samples
and its order is part of the result. Retained rows are at most one batch,
inside the existing `transcripts x samples x 128` byte import estimate. The
abundance sources and cancellation checks are now `Sync`.
`import 24 samples x 50000 transcripts` (kernel benchmark, release, 10
threads): 189 ms -> 63 ms. Outputs are guarded by the import R-oracle tests and
the identity test. Not done: in-memory pooling (pooling still writes a private
TSV for multi-run samples).

## WP2.2 DESeq2 threads

Bit-identity across thread counts was established (identity fixture and a
24-sample × 10,000-gene synthetic cohort at 1 and 8 threads: all ten exported DE
tables byte-identical). The DE stage now admits and uses the scheduler's CPU
budget (`deseq2_threads = cpu_budget`, capped by the pool).

## WP2.3 Correlation tiles

Steps 1, 2 and 3 done (step 3 for top-k; see below).
Bookkeeping is parallel over rows; tiles are `block_rows` rows by up to
16 × `block_rows` (≤ 4,096) columns; for dot-based methods top-k computes each
unordered pair once and offers it to both rows (heap order is total, so the
retained set is independent of offer order, and `dot(a,b) == dot(b,a)` bitwise).
Kendall and Hellinger keep the full square. Memory estimate: tile
`block × width × 16`, heaps `n × k × 32`. Tests that asserted `block_rows²`
tiles and `block_rows × k` heaps now assert the new bounds.

### Step 3: blocked products with exact re-check (top-k)

For Pearson, Spearman and bicor top-k, tiles now come from blocked matrix
products (`ndarray::linalg` / `matrixmultiply`, already in the tree) in
64 × 256 panels, in parallel. Rows have unit length, so any summation order is
within `gamma_m` of the exact dot product; `Prepared::approximation_tolerance`
bounds the difference from the reference kernel at
`(4m + 32) * eps` (`m` samples; 4.4e-13 at 500 samples). A value is recomputed
with the reference per-pair kernel whenever its last bits could matter:

* heap offers: unless the heap is full and `|approx| + tol` is below the
  retained worst `|r|`, the exact value is computed and offered, so every
  retained edge carries the reference value and the retained set is the
  reference set (heap order is total);
* edge-statistics pair counts: unless `|approx| ± tol` falls in one of the
  2^20 `|r|` bins, the exact value is counted.

Undefined entries and the diagonal are decided by the same rules as before.
Threshold and dense modes, Kendall and Hellinger still use the reference
kernel. Guards: a unit test that fast tiles stay within the tolerance at 301
samples; a unit test that top-k files and pair counts equal those derived from
the reference tile for three methods, three `k` and three block sizes, with
duplicated, constant and tied rows; and the existing property test
(streamed top-k equals top-k of the dense reference matrix).

`correlation_scale` (release, 20,000 genes x 500 samples, k = 20, 8 threads,
same machine; output SHA-256 identical before and after for each method):

| | before | after |
|---|---|---|
| Pearson, `block_rows` 64 (default) | 4.63 s | 3.59 s |
| bicor, `block_rows` 64 | 3.63 s | 2.61 s |
| Spearman, `block_rows` 64 | not measured | 3.69 s |
| Pearson, `block_rows` 256 | 4.32 s | 2.94 s |

Of the remaining 3.6 s at the default, about 1.5 s is the products, 1.0 s is
offering and pair counting (one atomic increment per pair), and the rest is
reading, preparation and writing. With the fast path, larger tiles pay off
(2.94 s at 256 rows); the `block_rows` default was left at 64 because it also
sets the admitted memory estimate, and changing a default is the owner's call.

## WP2.4 Modules

Neighbours use the same symmetric parallel pass; connectivity is computed only
over pairs inside each module, each gene summing partners in ascending order
(the order the full square used), in parallel per gene. Module outputs are
identical (identity test). Residualisation and PCA were not changed.

## WP1.7 Build profile

Measured on `micro` (6 × 200,000 paired fragments), same machine:

| | no LTO | thin LTO |
| --- | ---: | ---: |
| quant-only | 2.28 s | 2.35 s |
| de | 0.36 s | 0.37 s |
| corr-topk | 0.44 s | 0.42 s |
| binary size | 72.9 MB | 71.6 MB |

No measurable gain, so the release profile stays default (shorter builds); a
`[profile.bench]` with line tables was added. Fat LTO, a single codegen unit,
mimalloc and an explicit gzip backend were not measured: after Phase 1 the
quantification wall time is dominated by the second FASTQ decode and the
pseudoaligner, which these would not change by more than noise on this data.

## WP1.3 (part): bounded FASTQ reader

The quantification reader that enforces the preflight promise checked every
byte twice (once in `fill_buf`, again in `consume`). It now jumps line to line
with `memchr`, caches the position computed in `fill_buf` so `consume` does not
rescan, and still hands the engine at most one record per call (a longer slice
made the engine's line-wise consumer rescan, which measured 40% slower).
Pseudoalignment phase time on `micro`: 0.75 s -> 0.64 s (sum over workers);
quant-only wall time within noise (2.28 s -> 2.19-2.27 s). The preflight decode
pass itself remains (decode passes per file still 2).
