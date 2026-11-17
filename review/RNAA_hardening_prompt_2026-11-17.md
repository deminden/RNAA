# Prompt: RNAA 0.4 — measurably fast, scientifically defensible, and much smaller

You are working in the RNAA repository (Rust workspace: `crates/rnaa`, `crates/rnaa-core`, `crates/rnaa-stages`, `crates/rnaa-formats`). Read this whole prompt before changing anything. It is long on purpose: it gives you the reasoning behind each task so that you can make good local decisions without asking, and it tells you where you must stop and ask.

## 1. Mission

RNAA's stated goal is to be the fastest and smartest way to analyse RNA-seq datasets in Rust: resolve public accessions, download, optionally trim (fasterp), pseudoalign and quantify (kallistors), import to genes, normalise and test (rsdeseq2), compute adjusted co-expression (mincorr), and annotate modules (rsfgsea).

A review of commit `eefa547` (see `review/RNAA_code_review_2026-11-17.md`; read it first, it contains the file and line references this prompt relies on) found that the project has drifted. About 20,000 production lines in `rnaa-core` implement a storage engine (generations, shared store, representations, retained views, codec scratch, resource pool, leases); about 3,000 lines across the workspace compute scientific results; and the safety machinery sits on the hot paths, so that the pipeline hashes, decodes and copies its data many times over. Nothing measures any of this. Scientific validation is careful but narrow, and the code is organised around long hand-inlined lifecycles and ladders of near-identical wrapper functions.

Your job is to turn that around in six phases:

0. make cost visible;
1. remove self-inflicted overhead from the hot paths without changing any scientific output;
2. speed up the numerical code RNAA itself owns;
3. widen scientific validation and close method gaps;
4. restructure so the guarantees are implemented once;
5. consolidate and sharpen the tests;
6. bring docs and process back to a size people can read.

Phases are ordered by dependency and by value. Finish and report each work package (WP) before starting the next unless the WP says it can run in parallel.

## 2. Ground rules

These apply to every work package.

**Scope.** Work only on RNAA's own code. Do not modify, fork further, or re-research the engines: kallistors, rsdeseq2, rsfgsea, mincorr, and `vendor/fasterp`. Use their public APIs as they are. If a task turns out to need an engine change, stop that task, write the required API down in `docs/adr/` as an upstream request (what signature, why, what RNAA would do with it), and move on to the next WP.

**No new storage features.** Until Phase 4 is complete, do not add any capability to generations, the shared store, representations, retained views, codec scratch, legacy import or the resource pool. You may simplify, fix, or delete there; you may not extend. If a change in another area seems to require a new storage concept, that is a signal the change is designed wrongly; find the design that does not.

**Scientific outputs are frozen in Phases 0, 1 and 4.** In those phases every numerical output must stay bit-identical for the same inputs: counts, normalised counts, VST, DE tables, correlation edges and dense values, module membership, scores and enrichment. Prove it with the existing reference tests plus the output-identity harness you build in WP0.4. In Phases 2 and 3 a numerical change is allowed only when the WP says so, and then you must bump the relevant `*_ALGORITHM_VERSION` constant, state the size and reason of the change in the changelog, and keep the R-oracle tests within their declared tolerances.

**Compatibility may be broken, with a written reason.** The owner has said backward compatibility can go when there is a justification. For each break, add a short ADR in `docs/adr/NNNN-title.md` with: what breaks, who is affected, why it is worth it (lines removed, speed gained, risk removed), and the migration (usually: re-run the stage, or export with 0.3.1 first). Never break compatibility as a side effect.

**Measure before and after.** For any change that claims a speed or memory benefit, record the WP0 counters and timings before and after, on the same machine, in the WP report. A change that claims speed and shows no measured gain gets reverted.

**Never weaken a test to get it to pass.** If a test asserts an implementation detail that your change legitimately alters (exact number of cancellation polls, byte-identical JSON key order, an error substring), replace it with an assertion of the behaviour it was protecting, and say so in the report. If a test protects a real guarantee and your change breaks it, the change is wrong.

**Keep the repository's own gates.** `AGENTS.md` requires, before every commit: `cargo fmt --all -- --check`, `cargo clippy --workspace --all-targets --all-features -- -D warnings`, `cargo test --workspace --all-features`. Keep doing that. Do not add `#[allow(...)]` to get past clippy; each WP in Phase 4 has a target for removing existing allows.

**Small, reviewable commits.** One logical change per commit, aiming for under about 600 changed lines excluding moved code and fixtures. A WP is normally several commits. Net line count should go down in Phases 1, 4, 5 and 6; report the net change per WP.

**Report format.** After each WP, write `review/reports/WP<id>.md` containing: what changed (files and one paragraph), counters and timings before and after where relevant, tests added, replaced or removed and why, net lines added and removed, anything you were unsure about, and any follow-up you recommend. Keep it factual and short.

**When to stop and ask.** Stop and ask the owner before: deleting a user-facing command or config key; dropping a file format reader; changing a default that alters scientific output (WP3.7); anything that touches release tags or publishing; and whenever two rules in this prompt conflict. Section 10 lists decisions that the owner should make up front; if they are unanswered when you reach the dependent WP, use the stated default and note it in the report.

## 3. Phase 0 — Make cost visible

Nothing in the repository measures speed. There is no benchmark target, no timing in manifests beyond start and finish stamps, and no CI gate. Fix that first; every later phase depends on it.

### WP0.1 Process-wide counters

Add a small `rnaa-core::metrics` module with atomic counters and a snapshot struct that serialises to JSON. Count at least: bytes read for hashing (SHA-256 and MD5 separately), number of whole-file digest computations, bytes decompressed (gzip), number of FASTQ decode passes started, bytes copied into private temporary copies (the HDF5 "freeze" path and FASTQ staging), bytes written to temporary directories, number of cancellation-probe calls and number that actually reached the database, number of SQLite statements prepared, and wall time per named phase (a scoped timer guard keyed by a static phase name).

Instrument the existing code paths without changing their behaviour: `ManifestArtifact` digest functions and `compute_sha256`/`compute_md5` in `rnaa-core/src/manifest.rs` and `util.rs`; `frozen_hdf5::freeze` and `matrix_io::open_hdf5`; `fastq/reader.rs::open` and `fastq/plan.rs::scan`; `Database::check_job`. Write the snapshot into each stage manifest under a new `execution_metrics` key (execution-only; it must not enter any request digest) and print a one-line summary at the end of each command when `RNAA_METRICS=1` or `--metrics` is given.

Done when: running any command with `--metrics` prints, per stage, wall time and the counters above, and the counters appear in the stage manifest.

### WP0.2 Benchmark datasets

Create `bench/` with a `README.md` and scripts that materialise three fixed inputs, each identified by SHA-256 so results are comparable over time.

The first is a synthetic micro set generated deterministically by a script (seeded): a small transcriptome of a few thousand transcripts, and six paired-end samples of about 200,000 fragments each, gzip-compressed, small enough to generate in seconds. This is for CI smoke timing and for the output-identity harness.

The second is a real small set: a public yeast experiment with at least six runs (reuse the one in `examples/public_yeast.md` if suitable), with accession list and expected file checksums pinned. Not run in CI; used locally and for release qualification.

The third is a matrix-scale set for the analysis phase that needs no reads: a deterministic generator for a counts-like abundance set of N samples by T transcripts (parameters; defaults 200 samples by 200,000 transcripts) written directly as RNAA quant HDF5 files, plus a samplesheet with condition and batch. This lets import, DE, correlation and modules be benchmarked at cohort scale without downloading anything.

Done when: `bench/README.md` explains how to build each set and each set's manifest of checksums is committed.

### WP0.3 Benchmark runner and baseline

Add `bench/run.py` (or a Rust `xtask`, your choice, but keep it simple) that builds the release binary, runs a named scenario against a named dataset in a fresh temporary project, and writes a JSON result with machine description (CPU model, cores, RAM, OS, filesystem type of the project directory), git commit, per-stage wall time, peak resident memory of the process (from `getrusage` or `/usr/bin/time -v`, whichever is available), and the WP0.1 counters. Scenarios: `quant-only` (references prepared beforehand), `quant-with-preprocess`, `de`, `corr-topk`, `corr-dense`, `corr-modules`, and `run-all`.

Record the baseline for the current code on the owner's machine in `bench/baselines/<date>-<commit>.json` and summarise it in the WP report as a table. Derive and report these ratios, because they are the targets for Phase 1: bytes hashed per input byte, for FASTQ inputs and for the reference index; FASTQ decode passes per file; bytes privately copied per byte of HDF5 read; cancellation probes per second reaching the database; and samples per hour for `quant-only`.

Add criterion benchmarks (`benches/`) for the pure kernels that RNAA owns, operating on in-memory data: transcript-to-gene import, residualisation of a matrix, one correlation tile for each method, top-k selection over a tile stream, module PCA.

Done when: a baseline file exists, the report states the ratios above, and `cargo bench -p rnaa-stages` runs.

### WP0.4 Output-identity harness

Build a test helper that runs a complete tiny pipeline (the synthetic micro set from WP0.2, pre-generated into `fixtures/` at a size small enough to commit, or generated in the test) and produces a canonical digest of every scientific output: decoded numerical values and labels, not file bytes, so that container layout and metadata changes do not matter. Store the expected digests in a committed JSON file. Add one integration test that runs the pipeline and compares. This is the guard for "scientific outputs are frozen" in Phases 1 and 4. When a later WP is allowed to change numbers, it updates this file in the same commit and says why.

Done when: the test passes on the current code on all CI platforms and fails if any output value changes.

### WP0.5 CI smoke gate

Add a CI step that runs the synthetic `quant-only` and `de` scenarios in release mode and fails on counter regressions, not on wall time (shared runners are too noisy for time). Counters are deterministic: for example, fail if FASTQ decode passes per file exceeds the committed value, or digest computations per run rise. Upload the JSON as an artifact.

## 4. Phase 1 — Remove self-inflicted overhead

Every WP in this phase must leave scientific outputs bit-identical (WP0.4) and must show its effect in the counters.

### WP1.1 A throttled fence instead of a bare closure

Today cancellation is a closure `check: &impl Fn() -> Result<()>` threaded through more than two hundred signatures, and in production it is `|| db.check_job()`, which performs two stat calls and an unprepared joined SQL query. Some loops call it per row: `QuantReader::visit` in `rnaa-formats/src/quant_h5.rs` (once per transcript), the TSV abundance reader in `rnaa-stages/src/abundance.rs`, and the tx2gene reader in `tximport/mapping.rs`. Others hand-roll their own cadence (`matrix_h5/checkpoints.rs`, `fastq/reader.rs::ScanControl`).

Introduce one type, in `rnaa-core` (and re-exported so `rnaa-formats` can use it without depending on the database; if the dependency direction is awkward, define the trait in `rnaa-formats` or a tiny new `rnaa-fence` crate):

```rust
pub struct Fence<'a> {
    probe: &'a (dyn Fn() -> anyhow::Result<()> + Sync),
    min_interval: std::time::Duration,   // default 50 ms
    // last real probe, as nanoseconds since a process-start Instant
    last_probe_ns: std::sync::atomic::AtomicU64,
    calls: std::sync::atomic::AtomicU64,
}
impl Fence<'_> {
    /// Cheap; reaches the probe at most once per `min_interval`.
    pub fn check(&self) -> anyhow::Result<()>;
    /// Always reaches the probe. Use immediately before any publication,
    /// commit, rename-into-place, or deletion.
    pub fn check_now(&self) -> anyhow::Result<()>;
    pub fn never() -> Fence<'static>;   // for tests and library callers
}
```

`check` should be cheap enough for an inner loop: increment a counter and only consult the clock every N calls (for example every 256), then only call the probe if the interval has elapsed. A sticky failure is fine: once the probe has returned an error, later `check` calls return an error immediately.

Then migrate. Replace `check: &impl Fn() -> Result<()>` with `fence: &Fence` across the stages and formats crates; replace `&|| Ok(())` with `&Fence::never()`; replace `&|| db.check_job()` with a fence constructed once per job. At every place that currently calls `check()` immediately before an atomic publication (`publish_file_checked`, generation seal and commit, writer `finish`), use `check_now()`. Delete `Checkpoints`, `ScanControl`'s cadence logic and every `is_multiple_of(256)`-style throttle around `check()`: callers may now call `fence.check()` wherever convenient. Also make `JobIdentity::check` use a prepared, cached statement.

Fourteen tests assert the exact number of `check` invocations. Rewrite each to assert the property: a probe that starts failing causes the operation to return that error, having performed no publication, within a bounded amount of further work (give the fence a zero interval in those tests so they stay deterministic).

Done when: no production signature takes a bare cancellation closure; the "probes reaching the database" counter for the `de` scenario is bounded by elapsed time divided by the interval rather than by row count; cancellation tests pass; a new test proves a cancel request is observed within, say, 200 ms during import of a large synthetic abundance file.

### WP1.2 Hash each file once

`ManifestArtifact::snapshot` reads a file twice (digest plus a confirmation pass), `matches_file` reads it again on every call, and `compute_sha256` is called directly in many places. For one quantified run the reference index is hashed at least nine times and each FASTQ about a dozen times (the review lists the call sites).

Add a process-wide digest cache in `rnaa-core`, keyed by canonical path and validated by file identity: device, inode, length, mtime and ctime in nanoseconds (the same fields `same_observation` already compares). API sketch:

```rust
pub struct FileIdentity { dev: u64, ino: u64, len: u64, mtime_ns: i128, ctime_ns: i128 }
pub fn digest(path: &Path, fence: &Fence) -> Result<(FileIdentity, Sha256Hex)>;   // cached
pub fn digest_uncached(path: &Path, fence: &Fence) -> Result<(FileIdentity, Sha256Hex)>;
```

`digest` stats the file; on a cache hit with identical identity it returns the stored digest without reading; otherwise it hashes once, re-stats, and stores the result only if the identity is unchanged across the read. Apply the "racy timestamp" rule only where it is needed: when the filesystem reports coarse timestamps (the nanosecond fields of the file are zero) and the file's mtime or ctime is within two seconds of the current time, do not trust a cache hit and do not insert an entry; hash instead. On filesystems with nanosecond timestamps, identity is sufficient. On platforms without inode identity, always hash. Persist the cache in the project catalog (a table keyed by path with the identity fields and digest) so a restarted command does not re-hash a multi-gigabyte index; treat the persisted row exactly like an in-memory entry (validate identity on use).

Route everything through it: `ManifestArtifact::snapshot*` and `matches_file*` become thin calls to the cache (remove the confirmation second pass; the identity check before and after the read is the stability test); replace direct `compute_sha256` calls on inputs and references with the cache. In `quant_request` (`rnaa-stages/src/quant.rs`), take the index digest as a parameter supplied by `QuantIndexGroup`, which already holds it, instead of hashing the index file. Keep an explicit `--verify` path (`rnaa lineage --verify`, storage verification commands) that calls `digest_uncached` so users can still demand a full re-read.

In the downloader (`http_transfer.rs`, `download/files.rs`), compute MD5 and SHA-256 in the same streaming pass that writes the file and seeds the cache with the result, instead of re-reading the completed file twice. On resume, the existing prefix hash covers SHA-256; keep an MD5 state alongside it or, if that is awkward, re-read once for MD5 only on resumed transfers.

After sealing a generation, set its payload files read-only. This is cheap, makes accidental modification unlikely, and any later chmod or write changes ctime and so invalidates the cache entry.

Done when, for the `quant-only` scenario: whole-file digests of the reference index per process is 1 (0 on a warm persistent cache); bytes hashed per FASTQ input byte is at most about 1 when the file was downloaded in the same project (the streaming hash) and at most about 1 more when it was registered from disk; and a test shows that modifying a file (same size, different content, with timestamps advanced) is detected by the next `matches_file`.

### WP1.3 One decode pass per FASTQ

Today `FastqPlan::inspect` gunzips and parses every file to produce a `FastqSummary`, then mapping gunzips again through `quant/input.rs::Bounded`, which walks every byte twice in scalar loops and hands the engine one record per `fill_buf`. Multi-lane or non-normalised inputs are additionally decoded to a temporary file.

Redesign as validate-while-streaming:

Write a `BufRead` adaptor (call it `CheckedFastq`) that passes the underlying buffer through unchanged and validates as bytes are consumed, using `memchr` to find newlines rather than a per-byte branch. It tracks the record phase (line index modulo four), enforces the line-length and decoded-size limits, checks that header lines start with `@` and separator lines with `+`, that sequence and quality lengths match, and accumulates the same totals `FastqSummary` holds today. It must not shorten the buffer to one record. Errors surface as `io::Error` and fail the run. Because quantification output is unpublished until the end, a late validation failure simply discards the attempt; that is the same outcome as a preflight failure, reached without a second pass.

For paired data, the current preflight compares read identifiers mate by mate. Preserve that guarantee without lockstep reading: have each mate's adaptor fold the normalised read identifier of every record into an order-sensitive running hash and count records; after mapping, require equal counts and equal hashes, otherwise fail the run.

For multiple lanes, chain the lane readers (R1 lanes in order for mate one, R2 lanes for mate two) inside the adaptor; normalise line endings on the fly if a lane has CRLF or lacks a final newline. Delete the decoded staging to temporary files and the `needs_staging` logic.

Resource admission currently uses the exact decoded size from the preflight. Replace it with a bound that does not need a pass over the data: mapping memory is governed by batch size, thread count, cache size and index size, not by file size. Compute the request from those; keep the configured decoded-size cap as an in-stream limit.

Apply the same adaptor on the preprocessing input so that preprocessing no longer pre-scans either.

Produce the `FastqSummary` after the fact from the adaptor's totals and record it in the manifest as now.

Done when: FASTQ decode passes per file is 1 for `quant-only`; no decoded FASTQ is written to the temporary directory in any scenario; the malformed-input tests in `fastq/` and `quant/input/` still reject every case they reject today (adapt them to the streaming API); outputs are identical (WP0.4).

### WP1.4 Trimmed reads without an uncompressed detour

Preprocessing writes `trimmed.fastq` uncompressed and quantification then reads it back. First check what the linked fasterp API offers without modification. If it can write to an arbitrary `Write` or stream records, feed its output directly into the pseudoaligner in process and write a compressed copy only when `fastq_retention` keeps trimmed reads. If it only accepts output paths, do the minimum that removes the cost without touching the engine: have it write gzip or zstd-compressed output if it supports that by file extension or option; failing that, on Unix connect the two stages with a named pipe so that no file is written unless retention asks for one. If none of these is possible with the public API, write the upstream request ADR and leave preprocessing as it is.

Done when: with preprocessing enabled and retention set to drop trimmed reads, bytes written under the project and temporary directories for trimmed reads is zero, or the ADR exists explaining why not.

### WP1.5 Read HDF5 without copying it

`frozen_hdf5::freeze` and `matrix_io::open_hdf5` copy the whole file to an anonymous temporary file (or into memory) before parsing, to defend against the file changing during random access. Replace the copy with: open the file once, take its `FileIdentity`, confirm the digest through the WP1.2 cache, read through that descriptor (positional reads or a read-only memory map; the descriptor pins the inode, so a rename over the path cannot affect it), and re-check the identity when the reader is finished. If the identity changed, fail exactly as the witness mismatch fails today. Remove the scratch-disk reservations that existed only for the copy. Raise the 64 KiB per-read cap in `hdf_source.rs` to something that allows whole-chunk-run reads for wide matrices, keeping a bound.

In `QuantReader::visit`, read identifiers for a window of transcripts in one read rather than one read per transcript.

Done when: bytes privately copied per byte of HDF5 read is 0; the tests that replace a file after authentication still see either the original content or an error, never mixed content.

### WP1.6 Scheduler

`drive_quant_phase` polls with a two-second sleep and re-reads all runs each iteration. Give workers a channel on which they announce completion and have the driver block on it with a timeout (for progress printing and for external download completion), so that a freed slot is refilled immediately. Fetch run states, QC eligibility and generation heads in set-based queries once per iteration rather than per run.

Then use the benchmark to choose defaults. Measure samples per hour on the real small set for several splits of the same CPU budget (for example one worker with all threads, versus budget/4 workers with four threads each, versus budget/2 with two) after WP1.3 has removed the reader bottleneck, and set the default `quant.threads` and worker derivation to the best general choice. Set the default `refs.index_threads` from the CPU budget instead of 1 if the engine's index build is deterministic across thread counts (check by building twice and comparing digests); if not, leave it and document why.

Done when: idle time between a worker finishing and the next starting is no longer bounded below by a sleep; the WP report contains the throughput table and the chosen defaults.

### WP1.7 Build profile, allocator and codec selection

Add a `[profile.release]` to the workspace `Cargo.toml` with link-time optimisation and a single codegen unit, and measure: binary size, build time, and `quant-only`, `de`, `corr-topk` timings before and after. Try thin and fat LTO and keep whichever wins clearly; if the gain is under a few percent, keep thin for build time. Add a `[profile.bench]` inheriting from release with debug symbols.

Try a faster global allocator in the `rnaa` binary (the engines already depend on mimalloc, so it adds nothing to the dependency tree) and keep it only if the scenarios improve measurably.

Select the gzip backend explicitly in the workspace `flate2` dependency rather than relying on feature unification, choosing the fastest pure-Rust or system backend that builds on all three CI platforms; record the decode throughput.

Done when: the WP report has the before and after table and each choice is justified by a number.

## 5. Phase 2 — Kernels RNAA owns

### WP2.1 Dense, parallel import

Rewrite `import_kallisto_abundances_with_sources_checked` (`rnaa-stages/src/tximport.rs`) and the pooling in `tximport/grouped.rs` around indices instead of string-keyed trees. Resolve transcript identifiers to gene indices once, from the first sample: a `Vec<u32>` of gene index per transcript position (with a sentinel for unmapped) plus the sorted gene list. For each further sample, verify that the transcript identifier sequence is identical (compare a digest of the identifier block, which the quant HDF5 can provide cheaply, falling back to element-wise comparison) and then accumulate counts, TPM and TPM-weighted length into dense `f64` slices indexed by gene. Process samples in parallel with rayon inside the stage's thread budget, writing into disjoint columns of the output buffers. Parse the count mode into an enum once. Pool technical replicates in memory with the same formulas as now instead of round-tripping a temporary TSV. Factor the row-validity predicate (finite, non-negative, zero effective length only with zero mass) into one function used by the importer, the pooler and `quant_h5`.

The results must be bit-identical to the current implementation: keep the same summation order within a gene (transcript order as read) and the same imputation rules. The R-oracle tests in `tests/scientific_reference/import.rs` and the identity harness are the gate.

Done when: on the matrix-scale set, import time and peak memory are reported before and after, with memory roughly proportional to genes × samples × 8 bytes × a small constant.

### WP2.2 Differential expression threading

`DeseqBuilder::new().threads(1)` is hard-coded. Establish whether the engine's results are bit-identical across thread counts by fitting the reference fixtures and the matrix-scale set at 1 and at N threads and comparing every output. If identical, take the thread count from the scheduler budget and record it in the manifest as an execution detail outside the request identity. If not identical but within the declared tolerances, stop and ask the owner whether reproducibility across thread counts is required; the default if unanswered is to keep one thread and document the measured difference.

### WP2.3 Correlation tiles

Three independent improvements; do them as separate commits with outputs identical after each.

Parallelise the bookkeeping. In `corr/stream.rs`, the loop that consumes each tile runs serially per element. Restructure so that each row of the row-block is finished by one rayon task that scans its values across all column tiles, or so that tiles are consumed row-parallel. Keep the output order and tie rules exactly as they are. Prepare rows (including Spearman ranking) in parallel too. Stop loading the matrix as `Vec<Vec<f64>>`; read rows directly into the flat array. Raise the default `block_rows` to a value chosen by benchmark, and decouple numerical tile size from the configuration key if the key must stay for compatibility.

Use symmetry for top-k. Compute each unordered pair once and offer the value to both rows' heaps. The retained heaps occupy `n × k` small entries, which is negligible. For dense output, symmetry needs the mirrored half either in memory or written out of order; do this only if the benchmark shows dense mode matters, and prefer a two-pass write that keeps memory bounded.

Use a blocked product for the dot-based methods while preserving exact outputs. The current per-pair `dot` exists so that rounding does not depend on tile geometry. Keep that as the reference kernel. Add a fast path that computes the tile with a blocked matrix product (ndarray's `general_mat_mul`, which uses `matrixmultiply`, already in the dependency tree), and then recomputes with the reference kernel only the values that can affect a decision: for top-k, the candidates in each row's heap plus any value within a small tolerance (for example 1e-12) of the heap boundary; for threshold mode, values within the tolerance of the threshold. Selected edges are then written with reference-kernel values, so output stays bit-identical. Dense mode keeps the reference kernel unless the owner agrees to a tolerance-based definition of dense output. Guard this with a property test: for random matrices with planted exact ties, duplicated rows and near-threshold values, fast path output equals reference path output for all methods and modes.

Done when: `corr-topk` on a 20,000-gene by 500-sample matrix is reported before and after each of the three steps.

### WP2.4 Modules

In `corr/modules/graph.rs` the full Spearman square is computed twice. Compute neighbours with the symmetric tile pass from WP2.3 (or reuse the correlation stage's tiles when the method is Spearman and the matrix is the same), and compute connectivity only over pairs within the same module by iterating member-by-member tiles per module. Stop cloning the whole matrix in `workflow.rs`; borrow rows.

In `corr/modules/pca.rs`, build the Gram matrix with one blocked product instead of one allocated rank-one update per gene, and decompose the smaller side: if the module has fewer genes than the cohort has samples, decompose the genes-by-genes matrix and map the leading vector back. Keep the existing sign, tie and standardisation policies and the R-oracle tolerances. Only consider an iterative method if the benchmark at 2,000 samples still shows PCA dominating.

Residualisation: precompute the transposed basis once and apply it to blocks of rows as a matrix product rather than allocating per gene. Results must be identical; if a blocked product changes the last bit, keep the per-row arithmetic and only remove the allocations.

## 6. Phase 3 — Scientific hardening

Follow the existing conventions in `validation/scientific/`: expected values come from running pinned R packages (or the reference C++ kallisto for quantification concordance), generators and provenance are committed, CI never regenerates.

### WP3.1 Real-data and realistic-scale oracles

Add reference families on real count data, with the generator scripts beside the existing ones: a classic small two-group dataset, a dataset with a batch covariate, and at least one with ten or more samples per group so that DESeq2's outlier replacement is active. Compare size factors, normalised counts, VST, dispersion fit type, and for each contrast the full results table including which genes are NA and why. Add a tximport reference built from real kallisto output for a handful of samples in all three count modes.

Report concordance, not just pass or fail: maximum absolute and relative difference per column, number of genes whose significance call at the default alpha differs, and rank correlation of statistics.

### WP3.2 The seven-or-more-replicate regime

Using the dataset from WP3.1, establish exactly what RNAA produces where R replaces outliers and refits. If the engine exposes replacement, use it under the same rule as R (default minimum replicates of seven) and validate. If it does not, do not emulate it in RNAA: record the discrepancy in the manifest (`outlier_policy`), state it in the user documentation, and file the upstream request ADR. Either way the tests must pin the current behaviour so it cannot change silently.

### WP3.3 Typed analysis options and complete validation

Turn every enumerable option into an enum with `serde` and clap `ValueEnum` derives: count mode, transform, adjustment, correlation method, output mode, gene-set selector, merge strategy, download preference, cleanup mode and schedule, FASTQ retention, export format, quant engine. Parse the gene-set and output specifications into typed values at configuration load. Add `Deseq2Config::validate`, make `CorrConfig::validate` cover every field, and make `ProjectConfig::validate` call every section's validator, including download and refs, so that an invalid configuration is rejected by `ProjectConfig::load` and never after an expensive computation. Name the transformed matrix by its transform (or keep one name and record the transform in the file's attributes and manifest; choose one and apply it consistently); today rlog output is written to `vst.h5`. If rlog cannot be validated against R in WP3.1, remove it from the accepted values with an ADR.

### WP3.4 Differential expression options

Expose what the engine already supports and validate each against R: the significance level used for independent filtering, a log-fold-change threshold with its alternative hypothesis, shrunken fold changes, and a likelihood-ratio test against a reduced formula. For each feature the engine lacks, write the upstream request rather than implementing statistics in RNAA. Label `size_factors.h5` honestly when length offsets are in use (it is RNAA's centred summary, not a DESeq2 size-factor vector).

### WP3.5 Edge statistics

For Pearson and Spearman edges, add columns for the p-value from the t distribution with residual degrees of freedom `n − rank(design) − 2` when the matrix was residualised (the adjustment model's rank is in the frozen design) and `n − 2` otherwise, and a Benjamini–Hochberg adjusted value computed over all evaluated pairs in the run, not only the written ones. Use the same degrees of freedom for the module `t_value`. This adds columns; say so in the changelog and bump the correlation algorithm version.

### WP3.6 Module detection and enrichment

Make the neighbour count a configuration value recorded in the request (default 20, so existing behaviour is unchanged). Report the component size distribution and warn when one component holds more than half of the genes, which signals chaining. Add a second, opt-in detection method based on community detection over the shared-nearest-neighbour graph with a resolution parameter and a fixed seed, implemented deterministically; validate it on planted-partition synthetic data (recover known modules above a stated adjusted Rand index) and against an R or Python reference implementation on a fixture.

For enrichment, add an over-representation test of module membership against the gene universe (hypergeometric, BH across all module-by-pathway tests) as the primary table, keep the preranked test as secondary, add a global adjusted p-value across modules to it, and state in the documentation that the preranked p-values are descriptive because module members are top-ranked by construction and genes are not independent.

### WP3.7 Defaults (ask first)

Prepare, but do not merge without the owner's decision, changes for: separating the correlation nuisance model from the biological design (so that removing the condition effect before co-expression is an explicit choice); pinning the resolved reference release into the project on first `refs prepare` and failing closed if `latest` later resolves differently; using the package version in the HTTP user agent; and a policy for `rnaa run` when some runs fail or are QC-ineligible (default proposal: continue with eligible samples when at least a configured fraction succeeded, print a prominent summary, exit non-zero only if below that fraction or if a contrast loses its minimum replicates).

### WP3.8 Smart inputs

Implement library-type inference: before quantifying a run, pseudoalign a bounded sample of reads (for example the first 200,000 fragments) and estimate strandedness from orientation counts and, for paired data, the fragment-length distribution. Record the inference and its evidence in the manifest. Use it when the configuration says `auto`; when the user specified a strandedness that contradicts strong evidence, warn. Validate on real stranded and unstranded runs.

Add a cohort QC step after normalisation: sample-to-sample correlation and principal components on the transformed matrix, flagging outlying samples by a robust rule, checking declared sex against sex-linked genes where the organism preset supports it, and testing whether leading components associate with metadata columns not in the design (a possible unmodelled batch) or whether a contrast is confounded with study accession. These are reports and warnings, never automatic exclusions.

### WP3.9 Outputs people can open

Either store matrices as two-dimensional datasets with conventional string label datasets, or add an export target that writes an AnnData-compatible file; and commit short reader snippets for R and Python in the docs, tested in CI where the interpreters are available. Enable chunk compression for count and edge data if the pure-Rust HDF5 library supports a standard filter. Add a single self-contained HTML or Markdown summary report per project: samples and QC, mapping rates, size factors, dispersion fit, PCA, contrasts with counts of significant genes, modules and top enrichments, plus the software and reference versions.

## 7. Phase 4 — Structure

Scientific outputs are frozen again in this phase.

### WP4.1 A context instead of ten arguments

Introduce a `StageCtx` that carries the fence, the resource handle, the project paths and the job-scoped database handle. Replace argument lists that pass those separately. Target: zero `#[allow(clippy::too_many_arguments)]` in production code (there are 36).

### WP4.2 Collapse wrapper families

For each operation keep one public entry point that takes the context and a typed source, and delete the ladder above it. Concretely, reduce these families to one function each: `prepare_residualization*`; `preflight_adjustment*` and `adjust_matrix*`; `preflight_gene_selection*` and `select_genes*`; `preflight_module_gsea*`, `run_module_gsea*`, `validate_module_gsea*`; `import_kallisto_abundances*` and `import_grouped_kallisto_abundances*`; `deseq2*`; `quantify*`; `preflight_model_inputs*`. Drop the `_checked` suffix everywhere once the unchecked variants are gone. Update tests to call the single entry point with `Fence::never()`.

Remove the traits in `rnaa-core/src/traits.rs` that have a single real implementation and are not used for dispatch. Merge `compute_md5` and `compute_sha256` into one generic function. Unify `DesignContract`, `ScientificDesign` and `ContractView` into one type with a borrowed serialisation view if still needed. Merge the two adjustment estimators. Unify text and native gene selection behind one row-source trait.

Delete implementations kept only as test oracles (`legacy_adjust_for_test`, the `#[cfg(test)] write_matrices`, and similar), after WP5.3 has replaced the tests that used them.

Aim for roughly a quarter fewer production lines in `rnaa-stages`, with no behavioural change; report the actual figure.

### WP4.3 One stage lifecycle

`cmd_corr_owned` (529 lines), `run_deseq2_stage_owned` (432), `process_quant_run_owned` (299) and the reference builder each inline the same sequence: lease, recover, build request, look for reuse (local history, then shared store), open resources, begin generation, execute, seal, admit publication, verify currency, commit, register views. Write that sequence once as a generic runner parameterised by a small trait:

```rust
trait Stage {
    type Request: Serialize;          // scientific identity
    type Output;                      // paths + typed summary
    fn group(&self) -> OutputGroup;
    fn request(&self, ctx: &StageCtx) -> Result<Self::Request>;
    fn estimate(&self, req: &Self::Request) -> Result<ResourceRequest>;
    fn execute(&self, ctx: &StageCtx, req: &Self::Request, out: &Path) -> Result<Self::Output>;
    fn still_current(&self, ctx: &StageCtx, req: &Self::Request) -> Result<()>;
}
```

Migrate one stage at a time, starting with normalise/DE, then correlation, quantification, preprocessing and references, keeping the integration tests green at each step. The "verify current settings" checks that today appear three or four times per orchestrator should happen at the points the runner defines (before execute, before commit, inside the commit transaction) and nowhere else. No function in `crates/rnaa/src` should exceed about 120 lines when this is done.

### WP4.4 Typed manifests and artifact kinds

Replace `json!`-assembled `parameters` with a typed struct per stage carrying a schema version, and replace string indexing such as `manifest.parameters["request_sha256"]` with field access. Return typed outputs from stages (kind plus path) instead of inferring `ArtifactKind` from file names in `crates/rnaa/src/analysis/mod.rs`. Replace string stage names in `jobs.rs` and callers with an enum. Reformat the long macro lines.

### WP4.5 Stop rewriting the user's configuration

Commands currently save overrides back to `rnaa.toml` with `toml::to_string_pretty`, discarding comments. Treat `rnaa.toml` as user-owned and read-only. Record effective settings for each invocation in the catalog (they already are, as `config_json`), and resolve configuration as file plus command-line overrides each time. Where a command genuinely needs to persist a choice (for example a pinned reference release), write it to a separate machine-owned file such as `rnaa.lock.toml` and document the precedence. Build `CorrArgs` for `rnaa run` from the same defaults as the parser rather than literal copies.

### WP4.6 Crate boundaries

Split along the line the code already implies: a storage crate (generations, shared store, resource pool, leases, catalog) with a narrow public API; a pure analysis crate containing import, design, DE wrapper, correlation, modules and selection as functions from in-memory or reader inputs to in-memory or writer outputs, with no dependency on the storage crate or SQLite; an ingest crate (resolver, download, extract, preprocess, quant, references); and the CLI. The test of success is that the analysis crate's unit tests and benchmarks compile and run without creating a project directory or a database. Add `[workspace.lints]` with a small agreed set, and `#![forbid(unsafe_code)]` in every crate that has none.

### WP4.7 Legacy inventory and format epoch (ask first)

Produce `docs/adr/legacy-inventory.md`: a table of every backward-compatibility path in the code (pre-generation project readers, TSV-era outputs and their kinds such as `vst.rds`, request revision projections like the quant revision 3 to 4 rule, legacy lineage import, legacy shared-store import, retained-format migration, codec scratch recovery for older writers), with for each: which released version produced that data, the production and test lines it costs, and what a user would have to do if it were removed. Recommend, per row, keep or drop. Do not delete anything until the owner has marked up the table. The default proposal is a 0.4 format epoch: 0.4 reads only what 0.3.1 and later wrote, and 0.3.1 remains available for exporting older projects.

## 8. Phase 5 — Tests

### WP5.1 One integration binary per crate

The `rnaa` crate has 58 integration-test binaries, 25 of them with one or two tests. Move them under a single `tests/it/main.rs` with modules (a second binary for Unix-only crash tests is fine), sharing `support/`. Do the same for the other crates. Report build-and-test wall time before and after.

### WP5.2 Shared fixtures

Replace the duplicated project set-up across integration tests with one builder (`TestProject::new().with_runs(n).with_counts(...).with_design(...)`) and table readers. Target: duplicated-window share of the `rnaa` tests under 5% at a six-line window (it is about 21% now).

### WP5.3 Replace self-oracles and tautologies

For each test that compares production code against a copy of itself kept under `#[cfg(test)]`, or re-derives the formula inline, substitute an independent expectation: a closed-form case, an R-oracle fixture, or a property. Then delete the test-only copies (WP4.2).

### WP5.4 Property tests for numerics

Add `proptest` and cover at least: import (gene counts sum to mapped transcript counts in `no` mode before rounding; invariance to sample order and to transcript row order; scaled modes preserve each library's mapped total within rounding); offsets (row geometric mean of normalisation factors is one); residualisation (idempotent; residuals orthogonal to every design column; a design extended by a redundant column is rejected as rank deficient); correlation (symmetric; diagonal one for non-constant rows; within [−1, 1]; invariant to positive affine transforms of a row for Pearson, to monotone transforms for Spearman and Kendall; top-k output equals top-k derived from the dense matrix; threshold output equals the filtered dense matrix); selection (top-variance equals a full sort); module PCA (score has zero mean and unit variance; sign rule holds); FASTQ adaptor (accepts exactly the records a simple reference parser accepts; totals match).

### WP5.5 Deterministic concurrency tests

Replace sleeps in tests with explicit synchronisation: barriers, channels, or test hooks that pause a worker at a named point. Where a test needs time to pass (lease expiry), inject a clock. Target: no `sleep` in tests outside one helper that documents why it is unavoidable.

### WP5.6 Loosen brittle assertions

Replace byte-for-byte file comparisons with comparisons of decoded content where the bytes are not themselves the contract, and replace error-substring assertions with matches on typed errors (introduce a small error enum with `thiserror` for the conditions tests care about: input changed, cancelled, resource refused, invalid configuration, invalid input).

### WP5.7 Coverage and an end-to-end real-read test

Add line coverage reporting to CI and publish the number per crate, with particular attention to the analysis crate. Add one CI test that runs the complete pipeline on a few thousand real reads committed as a fixture (yeast, tiny transcript subset) and checks the outputs against values produced by the reference tools.

## 9. Phase 6 — Docs and process

Rewrite `README.md` to about two pages: what RNAA is, install, a five-command quickstart, a table of commands, links. Move operational detail into `docs/`. Replace `DEVELOPMENT_PLAN.md` (265 KB) with a one-page `ROADMAP.md` stating goals as measurable targets, and move decisions worth keeping into short ADRs; the old plan stays in git history. Add `docs/glossary.md` defining witness, admission, fence, seal, generation, view, representation, retained, frozen, claim and authority in one sentence each, and use plain words in user-facing messages. Fix stale statements (for example the validation README naming rsdeseq2 0.3.1). Document filesystem requirements: the catalog and pools are SQLite in WAL mode with advisory locks, which is unsafe on many network filesystems; detect the filesystem type at `init` and in `doctor`, warn or refuse, and document a supported layout for clusters (catalog and pool on local disk, payloads on shared storage) if the storage layer can support it without new features. Add a `CONTRIBUTING.md` with the commit-size rule and the requirement that every change either moves a benchmark or validation number or removes code.

Calibrate or simplify resource estimates: add a test harness that runs each admitted phase on scaled synthetic inputs, records peak resident memory, and asserts estimate ≥ measured peak and estimate ≤ a stated multiple of it. Where a formula cannot be made to satisfy both, replace it with a simpler bound derived from the dominant term and document it.

## 10. Decisions for the owner

Answer these before the dependent work package; defaults apply otherwise.

1. Do any real projects exist that were created before 0.3.1 and must keep opening without re-running? (WP4.7. Default: no; 0.4 is a format epoch.)
2. Is cross-project sharing through the shared store used in practice, and by more than one user or machine? (Decides how much of `shared_store` is worth keeping. Default: keep as is, no extensions.)
3. Must results be bit-identical across thread counts and across CPU architectures, or is agreement within a declared tolerance enough? (WP2.2, WP2.3 dense mode. Default: bit-identical for edge lists and DE tables; tolerance acceptable for dense matrices only with explicit sign-off.)
4. What cohort size should the defaults be tuned for: tens, hundreds, or thousands of samples? And which machine is the reference for "samples per hour"? (WP1.6, WP0.3. Default: 200 samples on the owner's workstation.)
5. Should correlation remove the condition effect by default? (WP3.7. Default: keep current behaviour, make it explicit.)
6. Is rlog needed? (WP3.3. Default: keep only if it validates against R.)
7. Is running on network filesystems a requirement? (Phase 6. Default: detect and warn.)
8. Should `rnaa run` continue when some runs fail? (WP3.7. Default: yes, above a configurable success fraction.)

## 11. What not to do

Do not add another admission phase, witness type, view kind, representation, migration, or recovery path. Do not add configuration keys for things that can be decided by measurement. Do not introduce async runtimes or new heavyweight dependencies; prefer what is already in the lockfile. Do not rewrite the engines' algorithms inside RNAA. Do not change numerical policies (rounding, tie-breaking, endpoint snapping, constant-row handling, imputation) outside the work packages that name them. Do not make a test pass by widening a tolerance. Do not produce commits of thousands of lines. Do not extend `DEVELOPMENT_PLAN.md`; write the WP report instead.

## 12. Definition of done for the whole programme

A reader can open `bench/baselines/` and see, for the same machine and datasets, the 0.3.1 numbers and the current numbers, with samples per hour for quantification and wall time for DE and correlation each improved and each attributable to named changes. The counters show one decode pass and about one hash pass per input byte, one index digest per process, no private HDF5 copies, and cancellation polling bounded by time. The R-oracle suite includes real datasets, a ten-per-group design and realistic dimensions, and reports concordance figures. The analysis code lives in a crate that builds and tests without a database. No production function exceeds about 120 lines, no cancellation closure or `too_many_arguments` allowance remains, and the workspace is materially smaller than it was at `eefa547`. The README fits on two pages and says what the tool does, how fast it is, and how closely it agrees with the reference implementations.
