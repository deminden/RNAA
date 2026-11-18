# Hardening programme — summary

Branch `hardening/0.4` from `eefa547`, not pushed. Default owner decisions
applied throughout (section 10 of the prompt). Detailed reports:
`WP0.md` … `WP5.md` in this directory. Every commit passed `cargo fmt`,
`clippy -D warnings` and the full workspace test suite (967 tests at the end, after legacy removal; 1,097 before it),
apart from the load-sensitive tests listed at the bottom.

## Headline numbers (same machine, Apple M5)

| | before | after | where |
|---|---:|---:|---|
| `quant-only` wall, micro-ci | 12.35 s | 1.02 s | WP1.1, WP1.2, catalog connection reuse |
| samples per hour (quant, micro-ci) | 1,749 | 21,188 | same |
| FASTQ bytes hashed per input byte | 19.0 | 1.0 | WP1.2 |
| private HDF5 copy bytes (de / corr-topk / corr-modules) | 0.49 / 0.98 / 1.21 MB | 0 / 0 / 0 | WP1.5 |
| `de` wall, micro-ci | 0.61 s | 0.29 s | WP1, WP2.2 |
| top-k correlation, 20,000 x 500, k = 20, 8 threads | 4.63 s (Pearson) | 3.59 s | WP2.3 step 3 (steps 1–2 earlier) |
| tximport, 24 samples x 50,000 transcripts | 189 ms | 63 ms | WP2.1 |
| full test suite | 62 min | about 10 min | Phases 1, 5 |
| `rnaa` test targets rebuilt from clean | 21.9 s, 40.6 GiB | 13.2 s, 1.8 GiB | WP5.1 |
| production functions over 120 lines in `crates/rnaa/src` | 63 | 0 | WP4.3 |
| `too_many_arguments` allowances | 36 | 0 | WP4.1 |

Scientific outputs were frozen in Phases 0, 1 and 4 by the output-identity
test; the performance work in Phase 2 kept outputs bit-identical (identity
test, R-oracle import tests, and output SHA-256 before and after for the
correlation benchmarks).

## Status by work package

Legend: **done**, **partly** (what remains is stated), **deferred** (with the
reason), **owner** (needs a decision the defaults do not cover).

### Phase 0 — Measurement
- 0.1–0.5 **done**: counters and `--metrics`, benchmark datasets and runner,
  baselines in `bench/baselines/`, output-identity harness, CI counter gate.

### Phase 1 — Waste
- 1.1 throttled cancellation probe **done**; 1.2 hash once **done**;
  1.5 HDF5 read in place **done**; 1.7 build profile **done** (measured).
- 1.3 one FASTQ decode pass, 1.4 trimmed reads without an uncompressed detour:
  **deferred** — both need changes inside fasterp/kallistors, which the ground
  rules forbid; filed in `docs/adr/0002-upstream-requests.md`. The bounded
  FASTQ reader part of 1.3 is done.
- 1.6 scheduler **partly**: the idle two-second sleep is gone; set-based
  run-state queries and a benchmark-chosen worker split are not done.

### Phase 2 — Kernels
- 2.1 dense, parallel import **done**: dense indices, one validity predicate,
  parallel decoding (3x), and technical replicates pooled in memory (no private
  TSV, no re-parse; values are the same f64s the TSV round trip produced).
- 2.2 DESeq2 threads **done** (bit-identical across thread counts, verified).
- 2.3 correlation tiles **done** for top-k (parallel bookkeeping, symmetric
  pairs, blocked products with exact re-check). Threshold mode still uses the
  reference kernel. The `block_rows` default is now 256 (owner decision; 2.94 s
  versus 3.59 s).
- 2.4 modules **done** for neighbours and connectivity.

### Phase 3 — Science
- 3.1 real-data oracles: **deferred** — needs R (DESeq2, tximport) to generate
  references; generators are ready to extend.
- 3.2 large-group regime **done** (behaviour pinned and documented).
- 3.3 typed options **partly** (validators wired at load; not every option typed).
- 3.4 DE options: **deferred** until each is validated against R (ADR 0002).
- 3.5 edge statistics **done** (p- and q-values).
- 3.6 modules **done**: configurable neighbours, chaining warning, ORA as the
  primary table with global BH, preranked `padj_global`, opt-in deterministic
  SNN Louvain validated against networkx and planted partitions.
- 3.7 defaults **done**: decisions 7 and 8; decision 5 kept the behaviour and
  made it explicit (`corr.model` documented as the nuisance model separate from
  `deseq2.design`, CLI help, a log line naming the removed model on every run);
  `refs.ensembl = "latest"` is pinned in `rnaa.lock.toml` and a different later
  resolution stops with both releases named. The user agent already carries the
  package version.
- 3.8 smart inputs: **deferred** — needs an engine sampling API (ADR 0002).
- 3.9 outputs **mostly done**: `rnaa export --format h5ad` (AnnData, verified
  with anndata 0.13), tested Python and R reader snippets with the documented
  layout, and the per-export Markdown report (`rnaa report`). Native 2-D
  storage and compression are not done.

### Phase 4 — Structure
- 4.1 **done**. 4.2 **mostly done**: single-implementation traits removed; with
  converted inputs gone, the correlation ladders collapsed to one entry point
  each (`preflight_adjustment*`, `adjust_matrix*`, `prepare_residualization*`,
  model-input, gene-selection and preparation-plan rungs: 16 functions removed).
  The tximport/DESeq2 convenience wrappers used by tests remain.
- 4.3 **partly**: the function-length target is met; the generic `Stage` trait
  was not introduced (reason in WP4.md).
- 4.4 **partly**: `JobStage` enum, typed manifest request accessors. Typed
  per-stage parameter structs and typed stage outputs are not done.
- 4.5 **partly**: configuration saves keep comments; `rnaa.lock.toml` holds the
  reference pin (it is the machine-owned file; other resolved values are not
  moved there yet).
- 4.6 **partly**: `rnaa-runtime` split, workspace lints; the storage / analysis /
  ingest split is **not done**.
- 4.7 **mostly done** (owner: no legacy compatibility): deleted legacy lineage
  import, `storage migrate-formats`, every converted-representation read path
  and the `rnaa-core` representations subsystem (about 19,000 lines with
  tests), TSV-era quant payload reading, the quant request revision-3
  projection and the R-era `VST_RDS` kind. Kept: `shared_store/legacy` (it
  resolves `legacy_hold` blobs) and SQL migrations so existing catalogs open.
  See `docs/adr/legacy-inventory.md`.

### Phase 5 — Tests
- 5.1 **done**. 5.4 **partly** (correlation, residualisation, module scores,
  import and length offsets; selection and FASTQ properties remain).
- 5.5 **partly**: no direct sleeps in tests (one documented helper, lint
  enforced); the waits are not yet replaced by hooks or an injected clock.
- 5.6 **partly**: typed `Condition` for cancellation, resource refusal and
  invalid configuration.
- 5.3 **done** for the three named self-oracles (independent closed-form and
  normal-equation expectations; two test-only implementations deleted).
- 5.2 shared fixtures **partly**: `tests/support/worker.rs` (child-process
  harness, capacity waits, private pool, blockers) and `support/cli_fixture.rs`
  (CLI and FASTQ helpers five files repeated). Duplicated six-line windows in
  the `rnaa` tests: 21.4% -> 18.7% (`scripts/duplication.py`); the 5% target
  needs table-driven rewrites of the remaining near-copies.
- 5.7 **partly**: coverage job in CI; the real-read end-to-end fixture is not added.

### Phase 6 — Docs and process
- Two-page README, `ROADMAP.md`, `docs/glossary.md`, `CONTRIBUTING.md`,
  ADRs, network-filesystem detection: **done** (`356a24a`, `762df0b`).
- Resource-estimate calibration **partly**: `bench/calibrate.py` checks
  peak <= admitted <= 8 x peak for correlation, module and reference-build
  and DE stages (all pass). Fixed: an under-counted edge-statistics term, and a
  reference-build reservation 20-25x the peak (54 GB for a 93 MB transcriptome,
  now 6 GB against a 2.4 GB peak). The DE reservation was 9-29x its peak
  (the 200-sample benchmark planned 36 GB and could not run on a 32 GB machine);
  it is now 3.9-5.7x and the benchmark runs. Quantification was in bounds
  (2.2-6.5x); preprocessing reserved up to 11x for small runs and now caps its
  in-flight window by the input's batch count (1.5-4.0x). Export is not yet
  probed (WP6.md).

## Definition of done (section 12): where it stands

- Benchmarks before/after with attributable changes: met for quantification, DE
  and correlation (tables above and in WP0–WP2).
- Counters: one hash pass per input byte and no private HDF5 copies are met; one
  FASTQ decode pass is not (engine change needed).
- R-oracle suite with real data and ten-per-group designs: not met (3.1).
- Analysis crate without a database: not met (4.6).
- No production function over ~120 lines: met in `crates/rnaa/src`; 35 remain in
  `rnaa-core` and `rnaa-stages`. No `too_many_arguments` allowance remains.
- Workspace materially smaller: not met — Rust lines grew from 143k to about
  152k (benchmarks, counters, identity harness, new scientific outputs and their
  tests). The deletions that would shrink it depend on 4.2, 4.6 and the owner's
  4.7 mark-up.
- README on two pages: met.

## Known load-sensitive tests

Pass on rerun; all are timing-dependent and belong to the rest of 5.5:
`busy_later_run_releases_earlier_views_and_full_capacity_before_retry_or_cancel`
(rnaa unit), `changed_trash_or_catalog_and_transaction_failure_do_not_authorize_deletion`
(rnaa-core unit), the extraction-lease retarget test (rnaa-stages), and the
download-worker owner-count test (kept in its own `isolated` binary).
