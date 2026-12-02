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
the identity test. Multi-run samples pool fractional counts within the import
batch that consumes them. The pool visits transcripts in sorted order and
keeps only one sample's map per active worker. DE admission sizes those live
maps and decoders. See [WP1.5](WP1.md#wp15-hdf5-read-in-place).

The streaming pool and the shared authenticated text row counter remove 41
Rust lines. All 59 focused tests passed, including R tximport reference
comparisons, technical-replicate pooling, and exact pipeline output identity.
[Technical replicate measurements](../../bench/baselines/2026-11-23-technical-replicate-import.json)

## WP2.2 DESeq2 threads

Bit-identity across thread counts was established (identity fixture and a
24-sample × 10,000-gene synthetic cohort at 1 and 8 threads: all ten exported DE
tables byte-identical). The DE stage now admits and uses the scheduler's CPU
budget (`deseq2_threads = cpu_budget`, capped by the pool).

## WP2.3 Correlation tiles

Output bookkeeping, top-k symmetry, and blocked products are implemented.
The network reads into a flat allocation and prepares rows in parallel.
Bookkeeping is parallel over rows; tiles are `block_rows` rows by up to
16 × `block_rows` (≤ 4,096) columns; for dot-based methods top-k computes each
unordered pair once and offers it to both rows (heap order is total, so the
retained set is independent of offer order, and `dot(a,b) == dot(b,a)` bitwise).
Kendall and Hellinger keep the full square. Memory estimate: tile
`block × width × 16`, heaps `n × k × 32`. Tests that asserted `block_rows²`
tiles and `block_rows × k` heaps now assert the new bounds.

### Steps 1 and 2: parallel bookkeeping and top-k symmetry

The changes originally landed together in `a0b1c51`. To measure them
separately, the middle build used that commit's parallel bookkeeping and
wide tiles with symmetry disabled. The first build was its parent, and the
third used the commit as written. Each build ran the original
`correlation_scale` fixture on the Apple M5 with 20,000 genes × 500 samples,
Bicor, `k = 20`, 64 rows per tile, and eight threads. The stage times
exclude creation of the input TSV and hashing of the output.

| Build | Tile entries evaluated | Median stage time | Median peak RSS |
|---|---:|---:|---:|
| Serial bookkeeping, square tiles | 400,000,000 | 10.107 s | 166 MiB |
| Parallel bookkeeping, wide tiles | 400,000,000 | 6.587 s | 166 MiB |
| Parallel bookkeeping, wide tiles, symmetry | 200,639,488 | 3.760 s | 176 MiB |

All nine interleaved trials produced byte-identical edge tables. A release
run from the current worktree reproduced the same table on that fixture
in 3.311 s with 102 MiB peak RSS.
[Release trials](../../bench/baselines/2026-11-20-correlation-bookkeeping-symmetry.json)

### Flat input and parallel row preparation

The network decodes HDF5 and TSV rows into one row-major buffer, and the
admitted Rayon pool prepares those rows in place before tiling. The TSV
reader reuses its record buffer. Tests verify that ownership of the cell
allocation transfers to the kernel and row order, constants, and coefficient
arithmetic agree bit for bit with serial preparation.

On the Apple M5, the Bicor top-k stage on native HDF5 used 20,000 genes × 500
samples, `k = 20`, 256 rows per tile, and eight threads. Each invocation took
the median of five measured runs after a warmup and included reads,
preparation, tiling and output. Before this change the two medians were
1.622 s and 1.528 s. After the change they were 1.379 s and 1.420 s. All four
outputs had SHA-256
`8f1652248dc7743a2e6af57b764fbdf8add8253df5bd5ca056a619984c733f74`.
Process peak RSS was about 214 MiB before and 210–217 MiB after.
The final admission check measured 1.739 s and 217 MiB peak RSS with the
same output digest. The network estimate plus the CLI's fixed 64 MiB
allowance reserves 269 MiB for this fixture. The estimate retains a
matrix-sized allocation allowance beyond the live cell buffer.
Run with `cargo bench -p rnaa-stages --bench kernels -- topk-scale`.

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
* the benchmark below used binned edge statistics, which refined values
  whose interval crossed a bin boundary. Current exact all-pair BH (WP3.5)
  uses the reference kernel whenever it needs nonzero-degree-of-freedom
  p-values for every pair.

Undefined entries and the diagonal are decided by the same rules as before.
Dense mode, Kendall and Hellinger use the reference kernel. Guards include a
unit test that fast tiles stay within the tolerance at 301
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

### Threshold selection

For a positive cutoff with a dot-based method, the blocked tile can discard
a pair when its approximate magnitude plus the tolerance is below the
cutoff. All other candidates are recomputed with the reference dot product
before the inclusive comparison and before writing. A zero cutoff uses the
reference kernel immediately because every defined coefficient is required.
Pearson and Spearman with exact all-pair p-values also use the reference
kernel. Bicor threshold output uses the blocked product in normal CLI runs.

The filtered-dense property test now covers all five methods, duplicated
rows, ties, and cutoff values at or one ULP from a reference coefficient.
Another test compares the threshold table and every probability used in
exact BH for Pearson and Spearman, including pairs below the cutoff.

On the Apple M5, the Bicor threshold benchmark used 20,000 genes × 500 samples,
a cutoff of 0.99, 256 rows per tile, and eight threads. Each invocation took
the median of five measured runs after a warmup, excluding row preparation.
The two reference medians were 3.075 s and 2.585 s. The blocked medians were
1.070 s and 1.109 s. The interleaved runs peaked at 183 MiB RSS for reference
and 194–195 MiB for blocked. All four runs emitted the same 276 edges and
SHA-256 `97dd57e59fa7501cdf9cb5a9b4d3f4e8b02e8f9abdadd2aa53d0f59fea1a7ed5`.
Run with `cargo bench -p rnaa-stages --bench kernels -- threshold-scale`.
The current probe uses the native HDF5 stage. The timings above measure
the original standalone TSV stream.
Seventeen focused tests, formatting, and strict Clippy passed.

## WP2.4 Modules

The residual projection keeps the transposed SVD basis for the whole cohort
and applies the original per-row arithmetic. On the Apple M5, the in-memory
2,000-gene, 200-sample benchmark with a three-column design fell from
1.425 ms to 1.082 ms (24%). Seven interleaved runs per executable, each the
median of five warmed iterations, gave 1.583, 1.478, 1.418, 1.416, 1.417,
1.430, 1.425 ms before and 1.082, 1.005, 1.065, 1.113, 1.089, 1.090,
1.052 ms after. The cached transpose adds one 4,800-byte matrix and removes
one allocation and transpose per gene for this shape.
An experimental blocked projection changed 30,652 of 51,200 values on a
200-sample, seven-column design, with maximum absolute difference
3.5 × 10⁻¹³. The production projection uses the previous per-row arithmetic.

Neighbours use the same symmetric parallel pass; connectivity is computed only
over pairs inside each module, each gene summing partners in ascending order
(the order the full square used), in parallel per gene. Module outputs are
identical (identity test).

Module graph preparation now borrows the input matrix and fills the flat
correlation buffer directly. Module PCA borrows its member rows. Graph, PCA
and enrichment share one admitted thread pool. The shape checks, arithmetic
and resource estimate use the existing contracts.

Five interleaved release trials per binary and shape on the Apple M5 gave
the following medians. The workspace test suite was active during the trials.

| genes × samples | threads | peak RSS before → after | module wall before → after |
| --- | ---: | ---: | ---: |
| 2,000 × 250 | 2 | 23.2 → 19.1 MiB | 168 → 165 ms |
| 4,000 × 500 | 4 | 63.8 → 47.4 MiB | 772 → 761 ms |
| 8,000 × 50 | 4 | 32.2 → 24.5 MiB | 396 → 359 ms |

Module diagnostics and output sizes agreed in all 30 runs. The admitted
memory was at most 5.8 times the measured median peak in these three shapes
and 6.1 times the peak in the 2,000 × 30 calibration case. Raw results are
in `bench/baselines/2026-11-20-module-row-copies.json`.

### Blocked PCA and smaller eigendecomposition

`rnaa-analysis/src/module_pca.rs` stores standardized gene vectors as
columns, forms one Gram product and solves the smaller symmetric problem.
For a gene-space solve, RNAA maps the leading axes back to sample space with
the corresponding singular values before applying the existing tie and sign
policies. The module request and manifest use algorithm version 4 so an
earlier result cannot satisfy the revised request.

Five interleaved release trials per version on the Apple M5 gave these median
kernel times. The comparison builds the old and new functions together with
the workspace numerical dependency versions. Workspace checks were running.

| genes × samples | before | after | maximum absolute score difference |
| --- | ---: | ---: | ---: |
| 500 × 200 | 13.90 ms | 5.82 ms | 1.2 × 10⁻¹³ |
| 25 × 500 | 82.51 ms | 0.14 ms | 2.0 × 10⁻¹³ |
| 60 × 2,000 | 6.37 s | 1.47 ms | 1.9 × 10⁻¹³ |

The same shapes produced the same leading multiplicities and orientations.
The standalone kernel bench includes the 2,000-sample case. Raw timings are
in `bench/baselines/2026-11-20-module-pca.json`. Existing R and WGCNA PCA
fixtures and the R module workflow pass at their original tolerances. The
tiny pipeline's eigengenes differ by at most 4.9 × 10⁻¹⁵. Only their exact
macOS digest was refreshed. All 45 rounded table digests and the other 44
exact digests match the previous version.

The Gram product uses borrowed matrix views, and admission sizes the
eigensolver from the smaller dimension. On the 60-gene, 2,000-sample
`module_scale` probe, median admitted memory fell from 560.0 to 72.2 MiB
and peak RSS fell from 71.3 to 11.7 MiB. On the 4,000-gene, 500-sample probe,
the standardized rows raise peak RSS from 49.3 to 66.2 MiB compared with the
preceding borrowed-row workflow. All 12 revised allocation trials were
inside the existing 1–8× calibration band. A new preflight test exercises
the smaller reservation with a 30-gene, 1,024-sample matrix under an 80 MiB cap.

## WP1.7 Build profile

Measured on `micro` (6 × 200,000 paired fragments), same machine:

| | no LTO | thin LTO |
| --- | ---: | ---: |
| quant-only | 2.28 s | 2.35 s |
| de | 0.36 s | 0.37 s |
| corr-topk | 0.44 s | 0.42 s |
| binary size | 72.9 MB | 71.6 MB |

This first comparison kept the default release profile and added a
`[profile.bench]` with line tables.

### Cold builds with Thin and Fat LTO

All three executables were compiled from the same frozen source with
Rust 1.99.0 and six Cargo jobs on the Apple M5. Each cold build used its
own empty target directory. Thin and Fat LTO each used one codegen unit.
Runtime figures are medians of five interleaved `micro` trials after one
warmup per build and scenario.

| Release profile | Cold build | Executable | Quantification | DE | Top-k correlation |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cargo default | 149.23 s | 53.50 MB | 0.811 s | 0.293 s | 0.492 s |
| Thin LTO, one codegen unit | 142.19 s | 40.60 MB | 0.820 s | 0.292 s | 0.490 s |
| Fat LTO, one codegen unit | 214.14 s | 36.47 MB | 0.789 s | 0.289 s | 0.486 s |

RNAA selects Thin LTO with one codegen unit. It reduced executable size by
24.1%. Its measured stage medians were within 1.2% of the default profile.
Fat LTO took 72 seconds longer than Thin LTO for a difference of up to
31 ms in the measured stages. Each build time is one cold observation.

An initial run exposed an existing timing-dependent quantification result
when the default build was repeated. In `SYN0004`, kallistors 0.6.1 used
10,000 and 20,000 fragment-length observations with the same inputs and
mapping settings. The paired estimate differed by 0.07 bases, transcript
estimated counts differed by up to 0.01543, and the result propagated to
VST and correlation. All six abundance files, eight DE tables, and five
correlation tables matched across builds in the completed timing batch.
The output-identity fixture also accepts a prebuilt executable for checking
release binaries against the committed digests. All three profile builds
matched the same 45-table fixture.

### Repeat paired quantification with kallistors 0.6.2

Quantification algorithm version 5 uses kallistors 0.6.2. The engine's
paired sampling fix makes results repeatable with the same inputs and
thread count. The upgraded Thin LTO binary passed the 45-table fixture.
Five fresh `micro` trials per scenario reproduced all six abundance files,
eight DE tables and five correlation tables from the completed 0.6.1
profile comparison. DE and correlation median times were 0.284 and 0.485
seconds.

Eight additional interleaved `quant-only` trials per engine at two mapping
threads matched all abundance hashes across builds and repeats. Median
quantification time was 0.760 seconds with 0.6.1 and 0.810 with 0.6.2.
The median paired difference was 52 ms. Median peak RSS rose from 378 to
394 MiB. These trials qualify repeatability at a fixed thread count. The
request for a sample independent of thread count remains open.
[Trial data and output digests](../../bench/baselines/2026-11-26-release-lto-and-paired-sampling.json)
[Kallistors 0.6.2 sampling behavior](https://github.com/deminden/kallistors/releases/tag/v0.6.2)

### Include effective mapping threads in paired result reuse

`quant` and `run` resolve the CPU budget before looking up existing counts,
recovering inputs or dispatching workers. The paired request records that
effective mapping count. The local and shared stores use the same request,
so a count produced with a different sample quota cannot satisfy the lookup.
Single-end requests keep their previous identity. Analysis and strict export
verify the selected generation with the sampling count in its sealed request.

The CLI regression verified that requesting two threads under a one-CPU
budget reused the one-thread result. Admitting two mapping threads selected
a different request, and returning to one restored the original generation.
The tiny paired pipeline used a one-off thread override, passed strict count
export and reproduced all 45 scientific table digests. All 25 focused CLI
tests and 45 ingest quantification tests passed on macOS ARM64.

### Allocator and gzip backend comparison

On macOS ARM64 (Apple M5), four `flate2` 1.1.11 backends decoded all 12
`micro` lanes to the same pinned hashes. Median throughput was 932 MiB/s
for miniz_oxide, 1,305 for zlib-ng, 1,364 for zlib-rs and 1,967 for the
system zlib. Each trial reads compressed inputs from memory, warms up once,
and times three decode passes. The five trials rotate backend order.

The release workflow comparison used the same source snapshot, eight
available CPU threads, 4 GiB of admitted memory and two threads per
quantification run. One warmup and five interleaved trials per case used
fresh projects. These are median wall times for the measured commands.

| Allocator and gzip backend | Quantification | DE | Top-k correlation |
| --- | ---: | ---: | ---: |
| System allocator, zlib-rs | 0.767 s | 0.294 s | 0.493 s |
| mimalloc 0.1.52, zlib-rs | 0.777 s | 0.288 s | 0.486 s |
| System allocator, system zlib | 0.794 s | 0.288 s | 0.503 s |

The comparison matched six abundance digests, eight DE tables and five
correlation tables. HDF5 scientific datasets were compared after decoding
for DE and correlation because backend selection can change compression
bytes. mimalloc raised median peak RSS in every scenario. The system zlib
improved isolated decode throughput and had a slower median for
quantification and correlation. RNAA keeps the system allocator and
declares zlib-rs with runtime CPU detection in the workspace manifest.
Cargo resolved the same package, version and feature sets before and after
the declaration for macOS ARM64 and Linux ARM64 and x86-64.
[Trial data and output digests](../../bench/baselines/2026-11-26-allocator-and-gzip-backends.json)

## WP1.3 (part): bounded FASTQ reader

The quantification reader that enforces the preflight promise checked every
byte twice (once in `fill_buf`, again in `consume`). It now jumps line to line
with `memchr`, caches the position computed in `fill_buf` so `consume` does not
rescan, and still hands the engine at most one record per call (a longer slice
made the engine's line-wise consumer rescan, which measured 40% slower).
Pseudoalignment phase time on `micro`: 0.75 s -> 0.64 s (sum over workers);
quant-only wall time within noise (2.28 s -> 2.19-2.27 s). The preflight decode
pass itself remains (decode passes per file still 2).

## Module input loading and residual work buffers

Fresh correlation plans the network and module work under one inspection claim.
The plans share the adjusted matrix witness and verify the GMT against the
frozen request. Module execution loads and validates each input once, then
releases its resource claim before network computation. Both stages use the
same row-major matrix loader.

Three paired macOS ARM64 debug trials on `matrix-ci` with 1,000 selected genes
matched the memory and disk estimates, the scientific request and 15 payload
digests. SQLite statement starts fell from 952 to 936. Median wall time was
2.582 to 2.713 seconds and median peak RSS was 58.8 to 58.5 MiB. The hash
counters matched. Both builds wrote zero private HDF5 copies and decoded
scratch bytes.

Residual adjustment reuses the input row, coefficients and fitted-value buffers
throughout the stage. The projection keeps the original matrix products and
subtraction order for each gene. The adjusted matrices and design JSON matched
byte for byte at 2,048 genes by 32 samples, 32,768 genes by 96 samples, and 256
genes by 2,048 samples with 128 coefficients. All six executions stayed within
the same estimate. The widest case peaked at 26.1 MiB after the change against
a 177.1 MiB claim. [Measurements](../../bench/baselines/2026-11-24-module-and-adjustment-io.json)

Formatting and strict workspace Clippy passed. The stage suite passed for the
module change. The final batch passed the residual, adjustment, scientific
reference, module admission, shared reuse and exact pipeline replay checks.
The combined change added two Rust lines.

## Reuse the imported count and length buffers

DE passes the imported count vector and both label vectors into
rsdeseq2's `CountMatrix` by ownership. Fitting, expression-marker QC,
and the native raw-count writer all use that matrix. The fit manifest
takes its design, reference and contrasts from its existing request.

Length imputation retains the per-sample matrix only for `no` count mode,
where it converts the lengths to offsets in place. Scaled count modes
still validate every imputed length and accumulate the same gene means.
Imputation reuses one scratch vector across genes. The arithmetic order
and conservative admission estimate remain the same.

The paired macOS ARM64 debug fit on `matrix-96` (25,036 genes and 96
samples) avoided a 9,613,824-byte count copy and a 19,227,648-byte
effective-length allocation in separate phases. Peak RSS fell from
310.61 to 300.22 MiB. Wall time was 23.093 and 23.363 seconds. The
`matrix-ci` fit in `no` count mode used 53.84 and 53.48 MiB and took
0.519 and 0.521 seconds. These are single pairs. Both pairs matched the
scientific request, five native HDF5 payloads, frozen design and sample
metadata. The larger baseline project held a prior result for a different
request. Both measured commands performed a fresh fit.
[Measurements and digests](../../bench/baselines/2026-12-01-de-import-buffers-macos-arm64.json)

Formatting and strict Clippy passed for analysis, stages and the CLI.
Seventy focused tests passed on macOS ARM64, including 23 reference
tests and exact replay of all 45 scientific tables.

## Count undefined coefficients during top-k selection

Top-k selection counts undefined cells during the first endpoint pass over
each tile. That count includes the diagonal and any lower-triangle cells
in the tile. The transposed pass gives edges to the other endpoints.
The change removes a separate parallel scan and one production Rust line.
The existing reference test now compares tile counts to the dense matrix
across five methods and several block sizes.

Four alternating pairs per workload and build profile ran on Apple M5.
Both profiles used Cargo dev builds. One optimized the analysis and stages
crates at level 3. The timings include planning and stage execution.

| Workload | Default dev median before → after | Optimized crates median before → after |
| --- | ---: | ---: |
| Pearson top-10, 3,000 genes × 16 samples | 2.954 → 2.956 s | 1.694 → 1.681 s |
| Bicor top-10, 3,000 genes × 16 samples | 0.3644 → 0.3572 s | 0.1509 → 0.1467 s |
| Spearman modules, 2,500 genes × 16 samples | 1.009 → 1.010 s | 0.0758 → 0.0746 s |

All 60 invocations matched their workload's payload digests, statistics,
and resource estimates. The module timing ranges overlapped in both
profiles. Release timing was unmeasured.
[Paired measurements and counters](../../bench/baselines/2026-12-01-topk-tile-statistics-macos-arm64.json)

All 165 focused tests passed on macOS ARM64, including tile statistics,
the scientific reference suite, resource checks, and exact replay of all
45 scientific tables. Formatting and strict Clippy for the affected crates
passed.

## Write fixed-width scratch records for sparse edge adjustment

The scratch writer records two gene positions, the exact coefficient and
its p-value in 32 bytes per edge. It collects the adjustment targets while
writing. The final pass checks record length and gene positions, looks up
the q-value and formats the five output columns once. The adjustment
still uses every defined unordered pair and retains the original edge order.

Two paired debug runs per workload used the 12-library `matrix-ci` fixture
with two CPUs on macOS ARM64 and APFS. Every strict export authenticated its
files and matched the two request digests and 13 scientific file digests
for that workload.

| Pearson workload | Emitted edges | Scratch table before → after | Median elapsed before → after |
| --- | ---: | ---: | ---: |
| Top 2,000 variance, cutoff 0.6 | 131,769 | 5.45 → 4.22 MB | 5.623 → 5.091 s |
| 1,000 genes, cutoff 0 | 499,500 | 21.03 → 15.98 MB | 10.610 → 9.219 s |

Scratch reads fell from two to one. The table sizes use the original
three-column records reconstructed from the matching exports and 32 bytes
per fixed-width record. The all-pairs sort files still fit the existing
admission bounds. The batch added 50 Rust lines. Formatting, strict Clippy
and 76 focused tests passed, including independent scientific references,
quoted labels, storage limits and exact pipeline output checks.

## Admit the fixed-width edge scratch bound

The network reserves 32 bytes per possible emitted edge for its private
table. The writer enforces that limit. The final HDF5 output and the
all-pairs probability sort keep their existing bounds. The CLI uses the
total supplied by the library plan.
[Planning API](../../docs/adr/0062-budget-fixed-width-edge-scratch.md)

The 12-library `matrix-ci` fixture selected 1,988 genes under its
top-2,000 variance cap with a Pearson cutoff of 0.6. A journaled HFS+
volume offered 2,273,861,632 bytes at the original network admission.
The original request for 2,667,966,828 bytes was refused, leaving no
selected correlation output. The revised command used the same project
and completed with a 1,858,128,160-byte reservation, a 30.4% reduction.

| Network reservation | Before | After |
| --- | ---: | ---: |
| Final HDF5 output | 1,763,324,416 B | 1,763,324,416 B |
| Temporary edge table | 873,041,164 B | 63,202,496 B |
| All-pairs sort files | 31,601,248 B | 31,601,248 B |

Strict export independently authenticated every listed file. Both scientific
request digests and all 13 scientific file digests matched the APFS replay
from the previous change. Top-k and threshold writers accepted their exact
scratch cap and refused one byte less. All 61 focused tests passed, with four
targeted rechecks after removing the unused API. Formatting and strict Clippy
passed. The batch removed 14 Rust lines outside standalone test paths and
added 22 regression-test lines.

## Bound coefficient text for threshold output

The minimum emitted magnitude bounds the number of leading zeroes in the
fixed-decimal coefficient. The estimate still covers every possible pair,
quoted identifiers, and both probability columns. Top-k, zero and subnormal
cutoffs use the full coefficient bound. When the tighter text bound crosses
the HDF5 compression boundary, the planner selects the lower physical
reservation.

On macOS ARM64 and APFS, the 12-library `matrix-ci` fixture selected 1,988
genes with a Pearson cutoff of 0.6. A 640 MiB output cap refused the original
1,763,324,416-byte HDF5 estimate before selecting a correlation generation.
The same project completed with a 534,833,152-byte HDF5 estimate, a 69.7%
reduction, and a 629,636,896-byte total network disk reservation. Strict
export authenticated every listed file and matched both request digests
and all 13 scientific file digests from the earlier replay.

Formatting, strict Clippy for the affected crates, and 121 focused tests
passed. The tests cover the decimal bound across binary exponents, the
HDF5 layout boundary, scientific references and native count reuse.

## Reuse the retained module neighbours

Neighbour heaps retain coefficients while selecting the strongest positive
Spearman pairs. Both graph modes then use the same sorted neighbour IDs.
Connected components traverse reciprocal entries directly. The shared
neighbour graph computes each pair's Jaccard weight once, and Louvain
borrows that graph for its first level. This removed 24 Rust lines.

Three alternating CLI pairs per mode used 1,500 genes and 12 samples.
Each pair matched its scientific request digest, graph diagnostics, module
summaries and all 12 scientific payload digests.

| Median on Apple M5, debug | Connected components before → after | Louvain before → after |
| --- | ---: | ---: |
| Graph phase | 863 → 760 ms | 639 → 545 ms |
| End-to-end correlation and modules | 3.053 → 2.667 s | 3.254 → 2.815 s |
| Peak resident memory | 64.12 → 63.31 MiB | 66.30 → 63.83 MiB |

Timing ranges overlapped. A preliminary comparison built the candidate
with a different Cargo test package set and measured slower medians in
both modes, including the ordinary network tile phase. The table uses
matching build commands. Formatting, strict Clippy and 48 focused tests
passed, including the Louvain oracle and strict export.
[Paired module measurements](../../bench/baselines/2026-12-01-module-graph-macos-arm64.json)
