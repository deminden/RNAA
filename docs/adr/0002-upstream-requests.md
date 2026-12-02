# ADR 0002: Requests to the engines

Status: open. RNAA does not implement statistics that belong in its engines.

## rsdeseq2

1. **Outlier replacement** (DESeq2 `replaceOutliers`, `minReplicatesForReplace`):
   uses the rsdeseq2 0.6.0 analysis API for Wald and LRT replacement.
   The 52-sample GTEx reference checks both test types and contrast directions
   at R's default minimum of seven replicates per design cell.
2. **Fold-change shrinkage** uses the rsdeseq2 normal-mixture ashr workflow
   when requested. The airway reference checks both contrast directions
   against R `lfcShrink(type = "ashr")`.
3. **Paired design concordance**: compare Wald estimates and independent
   filtering with DESeq2 1.52.0 for `~ cell + condition` on the pinned
   airway fixture. Fold changes differed by up to 0.00753, nine genes per
   contrast differed in adjusted-p-value missingness, and one significance
   call differed at alpha 0.10. Normalization, VST, dispersion fit type and
   raw p-value missingness agreed. See `review/reports/WP3.md` and
   `validation/scientific/README.md` for the data and reproduction commands.
4. **Cox–Reid log determinant**. Release 0.6.2 forms the determinant before
   taking its logarithm. It rejects some full-rank designs when the raw
   determinant overflows or underflows even though the log determinant is
   finite. To reproduce, build a row-major design from two copies of each
   row of a 48-column identity matrix and call
   `cox_reid_adjustment(&design, &means, alpha.ln())` with constant means.
   The weighted crossproduct is diagonal with entries
   `2 * mean / (1 + alpha * mean)`. Its closed-form adjustment is
   `-24 * ln(2 * mean / (1 + alpha * mean))`. Mean `1e-10` and alpha `1`
   give 535.984889987532. Mean `1e10` and alpha `1e-20` give
   −569.255954649610. Both calls return the determinant error. The same
   low-mean case with 24 columns returns 267.992444993766.
   Compute the log determinant from the decomposition while retaining
   the check that the determinant's sign is positive. RNAA reproduced the
   error with 512 samples and both 49- and 65-coefficient designs. Both
   attempts released their resource claims and left the output unpublished.
   [Engine source](https://github.com/deminden/rsdeseq2/blob/v0.6.2/crates/rsdeseq2/src/dispersion/gene_est/implementation/cox_reid.rs)
   The version 0.7.0 candidate uses log-space accumulation when a pivot
   product leaves the normal range, including intermediate underflow that
   can affect a normal final product.
   [Candidate and regression results](../../review/reports/WP3.md#coxreid-determinant-range-in-wide-designs)

## kallistors

1. The threaded mapping APIs accept a `ReadSource` and `PackedSeqBatchSource`.
   `FastqReader<BufRead>` supplies both. RNAA starts with a conservative
   bound and can grow the run reservation before handing off a longer or
   shorter read. If the reservation cannot grow, RNAA can restart with a
   reservation for the observed read prefix. Public construction
   of a packed sequence batch from bounded records, or joint byte-limited
   batch reads for both mates, would let RNAA enforce that bound while
   preserving mate alignment. RNAA would validate the records and compare
   per-lane counts and ordered identifiers before sealing the result.
2. RNAA uses kallistors' public single-read and paired counting APIs with
   positional annotations to estimate library orientation and sample paired
   fragment lengths. The checked FASTQ stream replays the sampled bytes
   into bulk quantification. A future engine API could combine the two
   directional counts in one scan.
3. Kallistors 0.6.3 streams all gzip FASTA members. RNAA passes the
   protected generation copy directly to the builder. The single-CPU
   replay matched all five reference payload digests and used no decoded
   staging. The bulk quantification CLI accepts one single-end path or
   two mate paths. Its FASTQ reader decodes concatenated members, and RNAA
   handles registered lane groups.
   [Released builder](https://github.com/deminden/kallistors/blob/v0.6.3/crates/kallistors/src/index/builder.rs)
   [RNAA replay](../../review/reports/WP1.md#use-the-released-single-cpu-gzip-index-builder)
4. Add an ordered fragment-length sampling mode to `PseudoalignOptions`,
   such as `fragment_length_sampling: FragmentLengthSampling` with an
   `OrderedPrefix` variant. The serial and threaded paired mappers should
   use the same first `fragment_length_samples` eligible observations in
   input order. In kallistors 0.6.1, concurrent batches can each start with
   the same remaining quota. RNAA's `micro` fixture `SYN0001` measured
   10,000 observations at one thread and 30,000 at eight threads from the
   same 200,000 pairs. The histogram means were 249.9238 and 249.7770 bases.
   The total mapped and unique counts matched. The estimated abundances
   differed for 1,063 transcripts, by at most 0.010924 counts. RNAA could
   request ordered sampling through the existing checked stream and qualify
   the change against the reference outputs before revising the quantification
   algorithm version.
   [Calibration and exported values](../../bench/baselines/2026-11-25-quant-mapping-publication-phases.json)
   Kallistors 0.6.2 fixes timing-dependent sampling at a fixed thread count.
   Its default sample can still vary with the thread count, so the ordered
   prefix request remains open.
   [Kallistors 0.6.2 release](https://github.com/deminden/kallistors/releases/tag/v0.6.2)
5. Kallistors 0.6.3 and RNAA use the same hdf5-pure 0.48.0 dependency.
   RNAA replayed native quantification and checked the abundance schema
   and scientific tables against the existing reference outputs.
   [Released dependencies](https://github.com/deminden/kallistors/blob/v0.6.3/crates/kallistors/Cargo.toml)
   [Dependency evidence](../../validation/dependencies/README.md)
6. Expose bounded inspection of serialized index layout before the
   counting or positional loader allocates. A proposed entry point is
   `inspect_index_layout(reader: impl Read + Seek, options: IndexInspectionOptions,
   visitor: impl IndexInspectionVisitor) -> Result<IndexLayout, IndexError>`.
   Options should specify the loader, the admitted byte limit and a
   cancellation probe. Return graph, minimizer and position sizes,
   maximum payload sizes, transcript and equivalence-class counts and
   cardinalities. A visitor for transcript names and bounded class members
   would let RNAA check mapping IDs and estimate intersections without
   materializing the index. RNAA would keep its scheduler memory formula
   and replace its separate parser for the same index layout.
   [RNAA index inspection](../../crates/rnaa-ingest/src/quant/index_plan/mod.rs)

## mincorr

mincorr 0.4.0 fixes Hellcor's floating-point argument order when the two
maximum orders are equal, as they are in RNAA. The earlier regression
pair now returns `0.61403013751186009` in both directions on macOS ARM64.
RNAA's algorithm version 13 uses the symmetric square API for overlap
and lets mincorr order the arguments for each disjoint rectangle. The tests
compare exact values across square, disjoint, and overlapping tiles.
[Pinned engine source](https://github.com/deminden/min-rust-corr/blob/766f8d414e197d307f5039c500997ce39bd29e98/src/methods/hellcor/estimate.rs)

## rsfgsea

Put plot rendering and its image, text, and PNG dependencies behind a
`plot` Cargo feature. The candidate patch enables it by default and makes
both plotting commands require it. RNAA uses `fgsea`, `RankedList`,
`Pathway`, `ScoreType`, and `EnrichmentResult` for enrichment tables and
can select the library with default features disabled.

A local RNAA build against the patched 0.4.0 crate passed all 23 scientific
reference tests, including module rankings and enrichment against R. The
macOS ARM64 RNAA binary's normal and build dependency graph went from 362
distinct package versions to 295. The 67 removed packages include
`imageproc`, several image codecs, and FFT dependencies. The confirmed
patch applies to the published source layout. RNAA uses the registry
release and can disable plotting when the feature is published.
[Published 0.4.0 manifest](https://github.com/deminden/rsfgsea/blob/c422ddb205585bd88c23c5ee82644c5572aac2d4/crates/rsfgsea/Cargo.toml) ·
[Candidate patch](patches/rsfgsea-0.4.0-optional-plot.patch)

## statrs

Expose a portable backend for the regularized incomplete beta function when
`std` is enabled. Its computation currently combines host `ln` and `exp`
with an `ln_gamma` normalization. RNAA uses the same positive beta shapes
for all pair tests in a dataset, so an API that reuses the existing
normalization for fixed shapes would also avoid repeated gamma evaluations.

A statrs 0.19.1 prototype replaced just the elementary functions with
`libm` while keeping the existing arithmetic, continued fraction, and
endpoint handling. Stock statrs differed across macOS ARM64 and Ubuntu
ARM64 on four of 480 inputs, including the three undirected pairs behind
the six differing fixture rows. The prototype matched on all 480. Computing
the normalization once per shape gave the same bits on both platforms and
took about 60% of the stock scalar runtime on the macOS probe. RNAA still
uses the published statrs implementation.
[Probe results](../../bench/baselines/2026-11-24-portable-beta-probe.json)
[Upstream beta API](https://docs.rs/statrs/0.19.1/statrs/function/beta/fn.beta_reg.html)

Statrs 0.19.1 also supports a portable `no_std` build. In the RNAA workspace,
`rsfgsea` 0.4.0 enables the default statrs features for the same resolved
0.19.1 package. Cargo therefore selects `std` for both callers. The shared
`num-traits` dependency also selects its host implementation of `Float`
when any caller enables `std`. A portable beta API needs an explicit math
backend that works under this feature combination.
[Statrs feature documentation](https://docs.rs/crate/statrs/0.19.1)

A patch against Statrs 0.19.1 adds an opt-in `PortableBeta` for fixed
shapes. It reuses the stock continued fraction and endpoint behavior. The
prepared object caches the log normalization and uses Rust `libm` directly.
The standard Statrs API matched its original output on all 2,610 probe
inputs on both ARM64 platforms after the refactor. The opt-in API matched
all 2,610 across macOS ARM64, Ubuntu ARM64, and Linux x86-64 under QEMU.
Statrs passed 786 upstream library tests with the feature enabled and
built with default features disabled. RNAA now vendors release 0.19.1 with
this patch while the upstream request is open. Correlation version 10
prepares the beta normalization once per run and shares it across the
all-pair calculation and both edge-writing passes.
[Candidate patch](patches/statrs-0.19.1-portable-beta.patch)
[Qualification results](../../bench/baselines/2026-11-25-portable-beta-qualification.json)
[Integrated pipeline results](../../bench/baselines/2026-11-25-portable-beta-pipeline.json)

## nalgebra

Allow callers to select a portable `hypot` for the 2-by-2 step of the SVD.
The default can retain the current `RealField` implementation. RNAA can
then select Rust `libm` for residualization without changing other callers.
The same 512-sample batch design yielded different singular values and
basis vectors on Linux ARM64 and x86-64. Substituting `libm::hypot` made
the basis and residuals identical in a standalone probe. The substitution
in the full x86-64 binary reproduced both ARM64 edge exports exactly.
[Replay and SVD evidence](../../bench/baselines/2026-11-25-edge-x86-64-replay.json)

RNAA vendors nalgebra 0.35.0 with a sorted dynamic `f64` SVD constructor
that accepts this operation. Correlation version 11 selects `libm::hypot`
for residualization and design rank. Other nalgebra consumers use the
original constructor. All six residualized exports match across the three
tested platforms. [Patch](patches/nalgebra-0.35.0-portable-svd.patch)
[Integrated replay](../../bench/baselines/2026-11-25-portable-svd-replay.json)

## fasterp

1. An output API equivalent to `preprocess_to(reads, write1: impl Write + Send,
   write2: Option<impl Write + Send>, options) -> Result<Report>`. RNAA would
   send trimmed records through a bounded stream to quantification and add a
   compressed writer when retention calls for stored reads. The current path
   API already selects gzip from the output extension. Fresh RNAA producer
   generations use that option. See [ADR 0019](0019-gzip-trimmed-reads.md).
2. The vendored fasterp exposes `process_readers_with_options` for
   caller-owned `BufRead + Send` streams. RNAA validates and concatenates
   lanes as fasterp consumes them. The existing native worker window, trimming
   configuration and gzip output paths also serve the new API.
   `process_readers_with_window` lets the producer drain earlier batches
   while it retains its current batch and open input. RNAA retries growth
   of the same reservation with one live batch. If growth is refused, RNAA
   can restart in a compact window with an admitted prefix. An upstream reader API with
   bounded batch backpressure would let RNAA drop this vendor patch.
   The vendored native path accepts gzip sinks so RNAA can reserve disk
   before each encoded write. The size of the decoded input still guides
   memory admission.
3. A batch input API such as `process_batches_with_options(batches: impl
   Iterator<Item = Result<FastqBatch>> + Send, outputs, options) ->
   Result<NativeProcessResult>` would let RNAA pass normalized records and
   their offsets directly into the existing worker window. A batch can contain
   one mate or a validated pair and carries its decoded byte count. RNAA would
   check line and record limits, ordered mate IDs, and admission before handing
   off each batch. The vendored parallel reader now applies record limits
   in its batch parser. Direct batch input would also let it use the offsets
   RNAA has already checked.
