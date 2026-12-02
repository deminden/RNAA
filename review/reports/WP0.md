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

Fresh reference preparation, resolution, download, extraction, native
preprocessing and quantification, external quantification registration, DE,
correlation, module, export, and survey manifests record `execution_metrics`.
Export and survey measure from admission through manifest assembly and name
table conversion and the survey summary as separate phases. Each record
contains stage wall time and process-wide counter deltas. Measurement ends
when the manifest is assembled. Concurrent stages in one process can record
overlapping counts. Command-level totals give the aggregate for benchmarks.
Metrics are outside the scientific request and remain attached to the original
generation when results are reused.

An explicit preprocessing bypass also records execution metrics. The
measurement starts when the bypass checks its inputs. The owning fence checks
the inputs and writes the report and manifest. The regression test verifies
the metrics and checks that cancellation preserves the existing output.

Focused checks for export and survey passed, including AnnData output,
survey compatibility, failed publication, and scientific output identity.
The AnnData and survey cases assert positive stage wall time and the recorded
table or summary phase. The AnnData case also checks the SHA-256 counter.

The storage connection now counts successful statement preparations
separately from SQLite's trace events. A prepared statement counts even if
the caller drops it before execution. Cache checkout uses the count of live
SQLite statement handles before the cache can evict an entry. One cached
statement run three times records one preparation and three starts. Batch
statements, commits and rollbacks pass through the same counter. SQLite's
internal compilation and automatic recompilation are outside this metric.
See [SQLite's live statement API](https://www.sqlite.org/c3ref/next_stmt.html).

Connections for the project, read-only inspection, resource pool, and
shared store use the same measurements. The older start and open counters
had narrower coverage, so their values in earlier baselines use a different
scope. The counter test isolates its process and covers an unexecuted
statement, a cache hit, a second checkout while the first statement is
borrowed, invalid SQL, a multi-statement batch and automatic rollback.

Three paired APFS debug trials of six `micro-ci` libraries matched all
abundance digests. With the new counter scope, the median command recorded
2,623 preparations, 3,264 starts and 179 connection opens. The earlier
scope recorded 3,187 starts and 97 opens. Median wall time was 1.47 seconds
before and 1.51 seconds after. All 272 storage unit tests and 11 targeted
CLI tests passed, including scientific output identity. Formatting and
strict Clippy passed for the affected packages.

## WP0.2 Benchmark datasets

`bench/` is a workspace crate (`rnaa-bench`) with a seeded generator
(SplitMix64, pinned by a test) and offline project setup using the same library
calls as RNAA's integration tests. Datasets: `micro` (2,000 genes, 6 paired-end
samples × 200,000 fragments), `micro-ci` (400 genes × 20,000 fragments),
`matrix` (200 samples × 200,000 transcripts of abundance HDF5/TSV),
`matrix-ci`. Each writes `MANIFEST.sha256`; the uncompressed FASTQ payloads,
tables and sample sheet define the dataset, gzip/HDF5 bytes are informational.
The `micro`, `micro-ci`, `matrix`, `reads-cohort` and `reads-large` checksum
manifests are in `bench/datasets/`. The runner rejects missing, new or changed
stable entries.
The `yeast` dataset uses eight complete ENA FASTQs from PRJNA675088 and the
Ensembl Fungi 63 reference. Its two conditions are represented at both time
points, with two replicates per cell. The runner checks the compressed
publisher bytes and generated sample sheet against `bench/datasets/yeast.sha256`.
The real-read dataset stays outside CI.

## WP0.3 Runner and baseline

`bench/run.py` builds release binaries, generates/validates the dataset, runs
each scenario in a fresh temporary project, times measured commands under
`/usr/bin/time` with `--metrics-json`, and writes machine, commit, wall time,
peak RSS, counters, phases and derived ratios. The counter gate also fails
when a required metric is absent.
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
cells. All 45 tables must match at nine significant digits on every platform.
The exact checks cover 43 complete tables and every field outside the raw
`p_value` column in each of the two Pearson edge tables on every platform.
Those two columns also have exact digests for `macos-aarch64`, `linux-aarch64`,
and `linux-x86_64`. Other platforms must match both raw column digests from
one of those baselines. Regenerate deliberately with
`RNAA_UPDATE_OUTPUT_IDENTITY=1`.

The 23 November qualification used Ubuntu 24.04.5 ARM64, Linux 6.8.0-142,
ext4 and Rust 1.99.0, with the same lockfile and fixture as macOS ARM64.
The checkout archive verified in the guest had SHA-256
`56a194e33bafdfa82a3b3da1dbb3fc940267e747c84509d605ff72ce7905111c`.
Of 45 rounded digests, 38 matched. Dense Spearman and six module tables
(membership, fgsea, t-values, top genes and both annotated variants)
diverged. Both adjusted matrices, the Pearson edges, eigengenes, ORA,
quantification and DE exports matched at the recorded precision.

In the default additive design, the batch indicator minus the condition
indicator is the contrast between `BIO0001` and `BIO0004`. The contrast
lies in the design column space, so these two coordinates are exactly
equal after least-squares residualization. Differences between the
exported macOS and Linux residuals were at most 3.55e-15, but exact
ranking ordered this pair differently for 11 of 40 dense genes and 35
of 120 module genes. For example, one dense coefficient was
0.05797710356524488 on macOS and 0.02857142857142858 on Linux.
The committed baseline still detects the discrepancy. Correcting
the projection for these exact ties would change scientific output
and needs a decision under the plan's numerical freeze.

The earlier rsdeseq2 0.5.0 checkout was tested with Rust 1.99.0 on macOS ARM64
and in Ubuntu 24.04.5 on ext4. Linux ARM64 ran natively in the guest and
Linux x64 ran through Rosetta translation. The two Linux builds produced
identical exact digests for all 45 tables. Compared with macOS, 38 rounded
digests and 25 exact digests matched. Both Linux runs failed the same
seven rounded checks. The largest absolute differences in the unrounded
DE contrast and VST tables were 1.22 × 10⁻¹² and 1.78 × 10⁻¹⁵, respectively.

An independent least-squares calculation over exact rational numbers
confirmed equal residuals for the two sample coordinates in all 150
input genes. Applying the rank tie only to that pair in the exported
residuals gave identical rank vectors on macOS and Linux x64 for all
40 dense genes. The full-pipeline test records actual digest values when an
output differs and writes them to `observed-digests.json` in the retained
test project. The macOS test, formatting, and strict linting passed.
[Cross-platform measurements](../../bench/baselines/2026-11-23-cross-platform-output-identity.json)

### November 24 qualification with rsdeseq2 0.6.1

The unchanged nine-significant-digit fixture passed on macOS ARM64 and on
Ubuntu 24.04.5 with ext4. Ubuntu ran ARM64 natively and x64 through Rosetta.
Both Linux builds matched all 45 exact digests. Each passed the harness again
after adding its exact digests to the fixture. The 45 rounded digests and 45
original macOS exact digests were preserved.

macOS and Linux matched 43 exact digests. Both edge exports differ in six
of 1,200 directed Pearson raw p-values, by at most 6.94 × 10⁻¹⁸. Edge
membership, coefficients, and adjusted p-values match exactly. All 150
DE and VST rows and all 1,600 dense Spearman cells match exactly. The
old disagreement in residual ranks is absent in this fixture.
[Cross-platform measurements](../../bench/baselines/2026-11-24-rsdeseq2-0.6.1-output-identity.json)

The current harness uses one shared exact baseline for the fields that
matched on all three platforms. The Linux p-value baselines were derived
from the six recorded differences in each export and verified against the
previous whole-table digests for both Linux targets. The macOS pipeline
passed with the new fixture. A regression test verifies that a one-bit
change to an adjusted p-value fails even on a platform without a raw
p-value baseline.

The six raw p-value differences were reproduced in the published statrs
beta function with identical inputs. An isolated prototype using portable
elementary functions matched all 480 values between macOS ARM64 and Ubuntu
ARM64. The shared fixture still uses published statrs.
[Measurements](../../bench/baselines/2026-11-24-portable-beta-probe.json)
[Upstream request](../../docs/adr/0002-upstream-requests.md#statrs)

### November 24 Linux replay with Rust 1.100

The current worktree and fixture passed on Ubuntu 24.04.5 with ext4 and
Rust 1.100.0. Both native ARM64 and Rosetta-translated x86-64 matched all
45 rounded tables, the shared exact fields, and the exact raw Pearson
p-value columns recorded for their platform. All 23 scientific reference
tests also passed on ARM64, along with the changed model test and seven
invocation-setting tests. Hosted Linux CI remains unverified.

The Rust 1.100 check flagged a range loop in the intercept-removal test.
The test now compares the entire expected design column. The unused
direct `url` and workspace `num_cpus` declarations were removed. Both
packages remain transitive dependencies. The lockfile change removes one
dependency edge, which changes the lockfile fingerprint used for reuse.
The final snapshot passed workspace formatting and strict Clippy on ARM64.
[Linux replay record](../../bench/baselines/2026-11-24-linux-output-identity-rust-1.100.json)

### Exact checks for unlisted platforms

The harness checks the two raw Pearson p-value digests together on a platform
without a dedicated baseline. A complete match to one qualified platform
passes. A mix of digests from different platforms or a new exact value fails.
Named platforms keep their own exact checks. The regression also exercises
the common adjusted p-value check on an unlisted platform.

Both selected tests passed on macOS ARM64 with Rust 1.99.0 and on Ubuntu
24.04.5 with Rust 1.100.0, natively on ARM64 and under Rosetta on x86-64.
The Linux guest used glibc 2.39 and ext4. Both Linux builds used the same
source archive, with SHA-256
`a78c6e2818ff6c5b02a1456c3f58bc11f1333ca957ee84378a5c1e23d52af4d1`.
The existing fixture and dependency lockfile matched the earlier Linux
replay. The batch added ten Rust test lines. Formatting and strict Clippy
for the CLI integration target passed on macOS. Hosted CI for this branch
remains unverified.

### November 25 qualification with rsdeseq2 0.6.2

The 45 exact and 45 rounded tiny-pipeline digests match the committed
fixture, including the platform's two raw Pearson digests. Four paired
normalization runs at 48, 256, 512, and 1,024 samples matched all 16
scientific matrix digests. Each scientific request and policy digest
changed with the recorded engine version. Both builds satisfied the
publication memory bound. The two 512-sample cases with 49 and 65
coefficients still failed in the engine's Cox–Reid determinant check.
All 56 focused workspace tests and 212 vendored fasterp tests passed.
The vendored WebAssembly build, formatting, and strict Clippy also passed.
[Dependency-refresh measurements](../../bench/baselines/2026-11-25-rsdeseq2-0.6.2.json)
[Wide-design diagnosis](../../docs/adr/0002-upstream-requests.md#rsdeseq2)

Native Ubuntu ARM64 passed the 23 scientific-reference tests, both exact
output identity tests, the public yeast workflow, and formatting. The
cross-platform concordance reports differed in one relative-error summary
for yeast normalization (2.68 × 10⁻¹⁵ on macOS and 2.32 × 10⁻¹⁵ on Linux).
The corresponding maximum absolute error was 1.56 × 10⁻¹³ on both systems.

Quantification passed the `micro-ci` gate at 224 MiB with 12 decoder opens
for 12 inputs, one hash pass over 8,479,566 FASTQ bytes, zero scratch
writes, and matching abundance digests. DE made three periodic ownership
queries against a budget of 24, hashed zero index bytes, and made zero
private HDF5 copies. Four normalization publication runs matched all four
macOS requests and 16 matrix digests. The 1,024-sample run reserved
413.8 MiB against 91.4 MiB peak RSS.
[Native Ubuntu ARM64 measurements](../../bench/baselines/2026-11-25-rsdeseq2-0.6.2-linux-arm64.json)

The follow-up exact TSV comparison at 512 and 1,024 samples found one-step
differences in two raw Pearson p-values per cohort, and in four adjusted
p-values at 512 samples. Edge membership and coefficients matched. The
192-sample control matched every field. The scaled replay therefore leaves
the cross-platform bit-identity target for edge probabilities open.
[Scaled output comparison](../../bench/baselines/2026-11-25-analysis-preparation-linux-arm64.json)

## WP0.5 CI gate

New `bench-smoke` job: release build, `micro-ci` `quant-only` and `de` with 2
threads, `--check bench/ci-counters.json` (limits on decode passes, hash ratios,
digest passes and private copies; never wall time), artifact upload. Counters
were identical across two local runs.

The runner checks the cached input bytes before starting each suite.
Derived ratios require the actual counters, and the gate evaluates the ratios
before display rounding. The gate tests cover a missing counter, a one-byte
regression, an unconfigured scenario, and a same-size change to decoded
FASTQ content under an unchanged checksum manifest.

The database-independent Criterion suite exercises 12 cases, including all
five correlation methods and in-memory import, residualization, top-k
selection, and module PCA. The stage benchmark runs file-backed import and
correlation. The analysis crate and its benchmark dependencies exclude
SQLite. The Criterion dev dependency was already in the lockfile. Adding it
to this crate changes the checksum used by scientific requests. The
benchmarks and the exact pipeline output test passed. Formatting, benchmark
Clippy, and the two benchmark gate tests passed.
[Criterion decision](../../docs/adr/0040-criterion-kernel-benchmarks.md)

The updated release gate passed locally on APFS. Quantification decoded
12 FASTQs in 12 opens, hashed 8,479,566 FASTQ bytes for 8,479,566 input bytes,
and wrote zero decoded scratch. Quantification and DE hashed zero index
bytes. DE copied zero HDF5 bytes and used 17 periodic ownership queries
within its budget of 20. All six abundance digests matched before and after
adding the benchmark dependency. This worktree's hosted Linux CI jobs
remain unverified.
[Release measurements](../../bench/baselines/2026-11-23-release-counter-gate.json)

Five fresh release projects passed both counter gates on Ubuntu 24.04
ARM64 with kernel 6.8.0-142 and ext4. The first run before the fixes
hashed the quantification index twice and made 17 periodic DE ownership
queries against a budget of 14. After the fixes, all five trials recorded
zero index hash bytes in quantification and DE. Each DE run made one
periodic ownership query against a budget of 12. Each quantification run
decoded 12 FASTQs in 12 opens, hashed exactly their 8,479,566 input bytes,
and reproduced the six macOS abundance digests. Hosted Linux CI and the
cross-platform scientific identity fixture remain separate qualification items.
[Linux measurements](../../bench/baselines/2026-11-23-linux-arm64-counter-gate.json)

### Qualify a portable beta backend for edge probabilities

The 2,610-case grid spans 1 to 65,534 degrees of freedom, with ordinary
coefficients, endpoint cases, and the three pairs with known differing
bits. Published Statrs differed in 90 cases between macOS ARM64 and each
of Ubuntu ARM64 and Linux x86-64 run under QEMU. The Statrs candidate
matched all 2,610 across those builds. Its largest probability change
from published Statrs on macOS was 1.66 × 10⁻¹². Both retained the
existing endpoint behavior and had the same largest absolute difference
from R 4.6.2, 3.04 × 10⁻⁶, at 65,534 degrees of freedom and near-zero
correlation.

On the 498-degree release probe, the cached Statrs candidate took 136 ns
per pair versus 165 ns for published Statrs. The `special` and
`rcompat-numeric` alternatives also matched all three builds. They took
4,671 ns and 1,105 ns per pair at that size. The upstream test run passed
786 library tests and the portable feature built without the default
features. This probe exercised the Statrs API in isolation.
[Candidate patch and rationale](../../docs/adr/0002-upstream-requests.md#statrs)
[Probability and timing measurements](../../bench/baselines/2026-11-25-portable-beta-qualification.json)

### Use portable edge probabilities in the RNAA pipeline

Correlation version 10 uses patched Statrs 0.19.1 and carries one prepared
beta normalization through the all-pair pass and the edge writer. The
correlation, endpoint, and Benjamini–Hochberg policies stay the same. The
output-identity harness now uses one exact digest per table on all platforms
and catches single-bit changes in raw or adjusted probabilities.

The macOS and native Ubuntu ARM64 builds matched all 45 tiny-pipeline tables
exactly. Of those tables, 43 match version 9 across both platforms. In each
of the two Pearson exports, 174 raw and 17 adjusted probabilities changed
on macOS. The changes were at most 6.94 × 10⁻¹⁷ for raw and 3.33 × 10⁻¹⁶
for adjusted probabilities. Gene pairs and coefficients matched version 9.

The six residualized Pearson and Spearman results at 192, 512, and 1,024
samples also matched exactly across native ARM64 platforms. Each exports
all 2,016 unordered pairs. Across the larger exports, the largest change
from version 9 was 5.55 × 10⁻¹⁶ for raw and 4.00 × 10⁻¹⁵ for adjusted
probabilities. R 4.6.2 `pt` and `p.adjust` independently reproduced the
probabilities within 8.47 × 10⁻¹¹ and 3.36 × 10⁻¹¹, respectively. All
12,096 raw and adjusted decisions at 0.05 agreed with R. Running R's
adjustment on the exported raw probabilities agreed to 3.34 × 10⁻¹⁶.
All 23 scientific reference tests passed on the candidate build. Both
native ARM64 builds passed the stricter exact-output tests. Formatting,
strict Clippy on the affected targets, and 21 packaging tests passed.
The current source snapshot includes the Statrs source and license.
[Pipeline and oracle measurements](../../bench/baselines/2026-11-25-portable-beta-pipeline.json)

### Replay exact outputs on Linux x86-64

The x86-64 Ubuntu build ran under Rosetta and passed both output-identity
tests against the shared baseline for all 45 tables. The larger replay
matched all four Pearson and Spearman exports at 192 and 1,024 samples.
All six requests matched the native ARM64 requests. The two 512-sample
exports differed even though the model design and sample metadata matched.

At 512 samples, Pearson differed in 1,688 coefficients by at most
6.94 × 10⁻¹⁷. Spearman differed in the 63 pairs involving `SYNG000053`.
Two samples for that gene have the same exact rational residual. The
largest absolute changes in Spearman's coefficient, raw probability, and
adjusted probability were 2.01 × 10⁻⁵, 3.47 × 10⁻⁴, and 9.03 × 10⁻⁴.
Both exports retained every pair and every raw and adjusted significance
decision at 0.05.

The 512-sample SVD probe differed in 2,560 basis values across Linux ARM64
and x86-64. Redirecting `hypot` to Rust `libm` made the basis, singular
values, and projected residuals identical in all three isolated designs.
The same diagnostic in the full x86-64 executable made both 512-sample
exports match native ARM64 byte for byte. At that point production used the
published nalgebra SVD. The difference started in its projection
basis, before the portable Student t calculation runs.

The 1,491 frozen source files matched before and after the runs. QEMU 8.2.2
crashed in its `/proc/self/maps` handler before the pipeline started. The
successful replay used Rosetta. [QEMU issue](https://gitlab.com/qemu-project/qemu/-/issues/2170)
[Replay and SVD evidence](../../bench/baselines/2026-11-25-edge-x86-64-replay.json)

### Use portable residualization in correlation

Correlation version 11 uses the portable 2-by-2 SVD operation for
residualization and its rank check. The patched nalgebra constructor
keeps the existing iteration, sorting, and convergence rules. The
correlation request version advances so earlier runs can be recomputed.

All six 192-, 512-, and 1,024-sample Pearson and Spearman runs matched
on macOS ARM64, native Ubuntu ARM64, and Ubuntu x86-64 under Rosetta.
The 12,096 edges match the previous ARM64 reference exactly. The revised
requests, adjusted HDF5 matrices, sample metadata, and frozen designs also
matched across the three platforms. The shared 45-table pipeline passed
on each platform. The new 512-sample regression reproduces five exact
residual values on macOS ARM64 and Linux x86-64 under Rosetta.

The earlier cleanup of machine-specific paths in the airway and GTEx
session logs left their checksums stale. Updating those two checksums
restored the reference integrity checks. All 23 scientific reference
tests, seven shared correlation tests, and 21 packaging tests passed,
along with formatting and strict Clippy on the affected targets.
[Three-platform replay](../../bench/baselines/2026-11-25-portable-svd-replay.json)

### Replay the November 26 worktree on macOS and Ubuntu ARM64

The local Ubuntu 24.04 ARM64 guest matched all 1,971 snapshot files before
and after testing. Formatting and strict Clippy passed for the five affected
crates. The current macOS and Ubuntu builds passed both exact identity
tests for the shared 45-table pipeline and all 23 scientific reference tests.
Ubuntu also passed the bit-exact 512-sample residual projection regression
and the focused export, quantification, and shared-result cases. The totals
were 25 focused Rust tests on macOS and 65 on Ubuntu. All 21 package
verification tests passed on each platform using Python 3.12.

The six-library `micro-ci` counter gate passed at 224 MiB with two mapper
threads on both platforms. All six abundance digests matched. Each run
opened twelve FASTQ decoders, hashed 8,479,566 FASTQ bytes, and recorded
zero index digest bytes and zero decoded scratch writes.

Automatic and forward strand modes each completed with a 176 MiB pool and
one decode per mate on both platforms. With early long FASTQ descriptions,
they sampled the same 170 fragments and matched their scientific requests,
abundance digests, orientation evidence, and FASTQ summaries. Hosted CI
verification remains open.
[Local platform and counter evidence](../../bench/baselines/2026-11-26-local-platform-qualification.json)

### Verify frozen source and the executable bundle's guides

On macOS ARM64, the packager's 1,994-file frozen source snapshot passed
`cargo +1.97.1 check --workspace --all-targets --all-features --locked`.
The snapshot had no Git checkout metadata. The subsequent changes affected
the bundle scripts, their tests, and the release guide. The compiler inputs
remained byte-identical.

The executable bundle now includes the roadmap, contributing guide,
benchmark guide, dataset receipts, and benchmark baselines. Packager and
verifier share the file selection rule. The extracted documentation matched
the source bytes and all 26 relative link targets in the root README,
roadmap, contributing and benchmark guides were present. The compressed
guide archive grew from 2.89 to 3.64 MB. All 21 packaging tests passed on
Python 3.12.14. The local debug executable also passed the offline example,
including initialization, reference preparation, reuse, status and doctor.

### Build and install the local macOS release candidate

The `local-hardening-check-20261126` candidate packages RNAA 0.3.1 for
`aarch64-apple-darwin` from a 1,994-file snapshot. Rust 1.99.0 built the
release executable with all features and the locked dependencies in
4 minutes 16 seconds. A fresh `cargo install` from the extracted source
took 3 minutes 2 seconds to compile. Both commands used four Cargo jobs
and the local dependency cache in offline mode.

The verifier matched the archive checksums, frozen source hashes and file
modes, bundled guides and dependency notices, and executable versions.
Both executables passed the explicit and automatic offline resource
workflows. The archived mincorr license matched the pinned checkout byte
for byte. The packager now collects notices before compilation and finds
mincorr's license through the same crate-root lookup as other packages.
All 22 packaging tests passed.

The frozen source digest is
`af2d4b223db681edf6bd7eb4b19b74f1a19ac38846964a33305dcad83fc9f483`.
The source archive SHA-256 is
`ac01c9ee8263eb1a15d74baba899a22261121fe012921bf599eff8fc072ed0e8`
and the executable archive SHA-256 is
`a2b46da8d5fea322a474b9df90f40ba32d5d09da3bbf8049d6736a662c675a82`.
The later contribution-guide wording and these verification notes are
outside the frozen snapshot. Hosted CI verification remains open.

### Audit hosted verification and the 0.4.0 tag

The push to `main` for commit `753b9da` passed CI. The `0.4.0` tag points to
the same commit. Its four Rust matrix jobs and benchmark counter gate passed,
and the three stable platform jobs uploaded verified candidate artifacts.
The tagged line-coverage job failed and GitHub skipped the publish job.
The public tag page lists two automatic source archives. The public release
API has no `0.4.0` release entry and the tag has no attached platform archives.
[Main CI](https://github.com/deminden/RNAA/actions/runs/45983411905) · [Tagged CI](https://github.com/deminden/RNAA/actions/runs/46044528337) · [Public assets](https://github.com/deminden/RNAA/releases/expanded_assets/0.4.0)

The worktree includes the local cleanup-test correction described in WP5.
The hosted evidence applies to the tagged commit. [Coverage test correction](WP5.md#wait-for-maintenance-access-before-checking-cleanup-results)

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

## Share benchmark fixture writing and registration

The reads and abundance-only generators share their reference, pathways,
and sample-sheet setup. Fixture hashing uses RNAA's file digest and
counting writer, removing the benchmark crate's direct hex and SHA-2
dependencies. Dataset setup registers runs and raw artifacts in one
transaction. Matrix and edge export probes share the output snapshot and
publication. The index probe creates exactly the number of index groups
it measures, so its reported load count no longer needs deduplication.

Fresh `micro-ci` and `matrix-ci` generations matched the previous build
at all 16 manifest entries each, including gzip files. The stable
`micro-ci` entries also matched the pinned manifest. The two build variants
registered the same 18 runs and 12 raw artifacts. The index probe produced
identical abundance digests with two workers in both modes and reported
one shared index load versus two independent loads. The matrix export
fixture and both retained edge fixtures matched by SHA-256.

The deterministic reads test and the 45-table exact scientific pipeline
passed. The batch removed 29 Rust lines.
