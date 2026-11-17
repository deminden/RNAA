# Phase 0 — make cost visible (WP0.1–WP0.5)

Branch `hardening/0.4`, on top of `eefa547`. Machine for all numbers: Apple M5,
10 cores, 32 GB, macOS 27.2, APFS. A second full build and the baseline test
suite were running at the same time, so wall times are noisy; counters are not.

## WP0.1 Process-wide counters

New crate `crates/rnaa-runtime` (no dependency on the catalog or formats, so
`rnaa-formats` can use it too) with `metrics`: atomic counters, a
`Snapshot`/`since` delta, static-name phase timers and a `Counted<R/W>`
wrapper. Instrumented: SHA-256/MD5 bytes and whole-file digest passes
(`manifest.rs` both passes, `util::compute_*`, `VerifiedArtifactReader`, HTTP
stream and resume prefix), digested bytes by file kind (FASTQ, index, HDF5),
gzip output of the FASTQ decoder, FASTQ decode passes (`fastq::reader::open`,
fasterp input), private copies and temporary bytes (`frozen_hdf5`,
`matrix_io::open_hdf5`, FASTQ staging), cancellation probes and the subset that
reached the catalog, SQLite connections opened and statements started
(`trace_v2`, so `rusqlite` gains the `trace` feature). Phase timers:
`quant.pseudoalign`, `quant.em`, `de.import`, `de.fit`, `corr.tiles`,
`corr.modules.graph`, `preprocess.fasterp`.

`rnaa --metrics` (or `RNAA_METRICS=1`) prints one line per command;
`--metrics-json PATH` (or `RNAA_METRICS_JSON`) writes the full snapshot.

Deviation: the counters are not written into stage manifests. Manifest sizes are
admitted and budgeted (`seal_checked` refuses growth beyond the admitted size,
and several tests pin manifest bytes), so adding a variable-size block would
change admission. Metrics go to stderr and to the JSON file instead, outside any
request identity. Revisit when manifests become typed (WP4.4).

## WP0.2 Benchmark datasets

`bench/` is a workspace crate (`rnaa-bench`) with a seeded generator
(SplitMix64, pinned by a test) and offline project setup using the same library
calls as RNAA's integration tests. Datasets: `micro` (2,000 genes, 6 paired-end
samples × 200,000 fragments), `micro-ci` (400 genes × 20,000 fragments),
`matrix` (200 samples × 200,000 transcripts of abundance HDF5/TSV),
`matrix-ci`. Each writes `MANIFEST.sha256`; the uncompressed FASTQ payloads,
tables and sample sheet define the dataset, gzip/HDF5 bytes are informational.
`bench/datasets/micro-ci.sha256` is committed. The yeast set stays as described
in `examples/public_yeast.md`.

## WP0.3 Runner and baseline

`bench/run.py` builds release binaries, generates/validates the dataset, runs
each scenario in a fresh temporary project, times measured commands under
`/usr/bin/time` with `--metrics-json`, and writes machine, commit, wall time,
peak RSS, counters, phases and derived ratios.
`bench/baselines/2026-11-17-eefa547-metrics-micro-ci.json` is the first
baseline (CI resource settings: 2 threads, 4 GiB).

Baseline on `micro-ci` (6 samples × 20,000 paired fragments):

| | quant-only | de |
| --- | ---: | ---: |
| wall time | 12.4 s | 0.61 s |
| time inside pseudoalignment + EM (all workers) | 0.28 s | – |
| time inside import + fit | – | 0.14 s |
| SHA-256 bytes | 213 MB | 54 MB |
| whole-file digest passes | 682 | 723 |
| FASTQ bytes hashed per FASTQ input byte | 19.0 | 3.0 |
| index bytes hashed per index byte | 90.0 (15 per sample) | 21.0 |
| FASTQ decode passes per file | 2.0 | 0 |
| private copy bytes per project HDF5 byte | 0 | 1.07 |
| cancellation probes reaching the catalog | 5,795 (469/s) | 8,979 (14,733/s) |
| SQLite connections opened | 6,379 (517/s) | 725 |
| SQL statements | 34,262 | 13,339 |
| samples per hour | 1,749 | – |
| peak RSS | 111 MB | 36 MB |

The headline: in `quant-only`, about 2% of the wall time is spent in the
pseudoaligner and EM; the rest is hashing (each FASTQ ~19 times, the index
15 times per sample), catalog traffic (one new SQLite connection per read, ~500
per second) and cancellation probes. DE hashes the raw FASTQs and the index
again although it reads only abundances.

Kernel benchmarks: `crates/rnaa-stages/benches/kernels.rs` with a minimal
harness (median of five runs after a warm-up, no new dependency) over a
`#[doc(hidden)] corr::kernels` surface: row preparation and a 256-row tile for
Pearson/Spearman/bicor, Kendall and Hellinger tiles, top-k selection, residual
projection, module score and gene import. Baseline (2,000 genes × 200 samples
unless stated, median of five):

| Kernel | Time |
| --- | ---: |
| prepare rows: Pearson / Spearman / bicor | 1.4 / 9.4 / 11.1 ms |
| one 256 × 2,000 tile: Pearson / Spearman / bicor | 4.2 / 4.4 / 4.4 ms |
| Kendall tile 64 × 500 | 94 ms |
| Hellinger tile 8 × 64 (50 samples) | 347 ms |
| top-k (k = 20) over the full 2,000² square, 64-row tiles | 104 ms |
| residual projection, 3-term design | 2.7 ms |
| module score, 500 genes | 15.5 ms |
| import 24 samples × 50,000 transcripts (TSV) | 1,932 ms |

The full Pearson square is about 33 ms of tile arithmetic (8 tiles of 256 rows),
but top-k selection takes 104 ms: the serial per-element bookkeeping and 64-row
tiles cost about twice the arithmetic, as the review predicted (WP2.3).
Import is about 80 ms per sample per 50,000 transcripts (WP2.1).

## WP0.4 Output-identity harness

`crates/rnaa/tests/output_identity.rs` runs a complete tiny pipeline (150
genes, 6 paired samples × 4,000 fragments: quant → DESeq2 → Pearson top-k with
modules and fgsea → dense Spearman), exports every table and digests decoded
cells. 44 tables are covered. Two digests per table: rounded to 9 significant
digits (must match everywhere; the earlier qualification saw 3e-15 DE
differences between macOS and Linux) and exact (must match on platforms where
one is recorded: `macos-aarch64` now). Run twice; identical. Takes 29 s in a
debug build. Regenerate deliberately with `RNAA_UPDATE_OUTPUT_IDENTITY=1`.

## WP0.5 CI gate

New `bench-smoke` job: release build, `micro-ci` `quant-only` and `de` with 2
threads, `--check bench/ci-counters.json` (limits on decode passes, hash ratios,
digest passes and private copies; never wall time), artifact upload. Counters
were identical across two local runs.

## Tests

Added: `rnaa-runtime` (3), `rnaa-bench` (2), `output_identity` (1). None
removed or changed.

## Baseline test suite

`eefa547` in a separate worktree: see WP0-tests note below once complete. One
pre-existing failure was already observed under load:
`analysis_progress_integration::cancelling_running_correlation_preserves_the_published_head_and_releases_claims`
(30 s window to observe a tile being written). `abundance_analysis_integration`
alone takes 452 s in a debug build.

## Net lines

See the commit.
