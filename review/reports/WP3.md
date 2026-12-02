# Phase 3 — scientific validation

The initial pass could not find R on the default path. The follow-up used
the existing isolated R 4.6.2 environment with DESeq2 1.52.0 and airway 1.32.0.

| WP | Status |
| --- | --- |
| 3.1 real-data and realistic-scale oracles | Done. The unpaired and cell-blocked airway fits, the 22-vs-30 GTEx Kidney Cortex comparison, and public yeast results have per-column concordance and frozen R missingness reasons. The C++ kallisto abundance fixture gates RNAA import against R tximport in all three count modes. Engine discrepancies are recorded below. |
| 3.2 seven-or-more replicates | done. DE revision 9 enables Cook's replacement for Wald and likelihood-ratio tests. The GTEx test checks 22 refits and both contrast directions. |
| 3.3 typed options and validation | Enumerated configuration and CLI settings are typed. Correlation output and gene-set specifications are parsed at load and retain their spelling in persisted requests. Config loading checks model source structure, the residualization offset policy, paired custom reference paths, and supported GENCODE presets and releases. Invalid model overrides fail before creating analysis attempts. rlog was removed under ADR 0001. ADR 0003 records canonical count-mode spelling and recomputation requirements. |
| 3.4 DE options | Independent-filtering alpha, four Wald fold-change threshold alternatives, likelihood-ratio tests against a reduced formula, and opt-in ashr fold-change shrinkage. The manifest records these settings and identifies the centred size-factor summary for models with length offsets. |
| 3.5 edge statistics | Done. Pearson and Spearman edges use t-test p-values and exact Benjamini–Hochberg q-values over all defined unordered pairs. The correlation manifest records residual degrees of freedom and the number of pairs. Module t-statistics use the same degrees of freedom. Correlation revision 9 replaces the histogram bound. |
| 3.6 modules | neighbour count configurable (`--module-neighbors`, default 20, omitted from requests at the default so digests are unchanged); largest component and genes in modules recorded; a warning when one component holds more than half of the genes. Over-representation (`module_ora.tsv`: hypergeometric upper tail, BH over all module-by-pathway tests, checked against exact rational sums and `p.adjust` cases) is now the primary enrichment table; `module_fgsea.tsv` gains `padj_global` and is documented as descriptive. For opt-in community detection, `--module-communities <RESOLUTION>` runs deterministic Louvain over the shared-nearest-neighbour (Jaccard) graph; validated against networkx 3.7 on a planted-partition fixture (ARI ≥ 0.95, modularity not lower) and on synthetic expression with planted programmes (ARI ≥ 0.9). Default requests, manifests and outputs are unchanged |
| 3.7 defaults | Network filesystems are detected at `init` and in `doctor`. `rnaa run --min-success-fraction` defaults to 0.9. `corr.model` names the nuisance model explicitly. The first resolved Ensembl release is pinned in `rnaa.lock.toml`. The user agent carries the package version. |
| 3.8 smart inputs | Done. Cohort QC runs on fresh normalisation and DE fits. The DE manifest records median sample-to-sample Pearson correlation, a robust outlier rule, condition and per-contrast study confounding, descriptive leading-PC associations with metadata outside the design, and marker expression for declared sex under human and mouse presets. The export report provides QC for the exported cohort. Quantification samples library orientation, records the evidence and applies it in `auto` mode. |
| 3.9 outputs | Done. Python and R reader snippets run against native RNAA files in Linux CI. AnnData, native counts, dense correlations and sparse edge tables and annotations use Deflate. Large native indexes use raw chunks. `rnaa report --project` writes a self-contained Markdown report from sealed analysis results and current run QC. The per-export report remains available. |

The CLI now carries typed export selections, lineage groups, and metadata
conflict policies into the command handlers. Seven focused integration tests
passed. A CLI smoke check verified all accepted spellings and rejected invalid
values before project access in four command forms. This removed 28 Rust lines.
See [ADR 0003](../../docs/adr/0003-typed-analysis-settings.md).

Project configuration also rejects malformed and duplicate resolver fields.
An explicit ENA field list must name the run accession and a study accession
field, which the row parser needs to construct a run.

Correlation rejects a zero top-k at config load and argument parsing, using
the same validation as the numerical stage. Module tuning flags require a GMT
path in the same invocation. The quant engine uses the CLI's enum parser.
Configuration loading also rejects transfer deadlines, reference line limits,
and trash retention that overflow their runtime bounds. All cleanup entry
points check the trash deadline before recovery or changes to stored files.

DE rejects duplicate contrast names and empty or identical levels before
starting recovery. The fitted design reports a non-estimable or ambiguous
contrast as invalid input before importing counts. The catalog changes its
active contrast list in the same transaction that publishes or reselects the
DE generation. The strict export fixture verifies that a rejected contrast
preserves the prior generation and its contrast list, and that selecting the
same valid result restores the matching list without a new fit.

DE, normalization, and correlation record their effective model settings
when selecting a generation. A rejected model leaves the prior model settings
available for strict export. Catalog changes during analysis fence publication,
and failed publication rolls back the model settings with the generation.

DE request preparation checks likelihood-ratio models on the filtered cohort
before capturing abundance digests or importing counts. It uses rsdeseq2's
fitting design and rank calculation to check that the reduced design has fewer
coefficients, is full rank, and is nested. Any offsets supplied in the reduced
formula must match the full model. The CLI regression rejected three invalid
design pairs with zero import phases and accepted a nested design with different
factor coding. The airway and GTEx R comparisons and the tiny pipeline's exact
output check passed.

### Configuration and request options

Finite configuration and CLI values use enums. Parameterized selectors
such as `genes:PATH` and `edges:topk=N` use typed parsers that preserve the
source spelling in saved requests. DE requests and shared manifest checks
carry the count mode, transform, and optional test settings as typed
values. Producer checks and reused metadata use the same settings
comparison. Correlation requests decode the saved adjustment, method, and
output into their typed options.

Configuration loading checks the correlation memory limit for both
adjustment modes and rejects NUL bytes in configured reference and
correlation paths. Validation that depends on sample values still takes
place during design preparation. The typed request round trip preserves
the digest and rejects an invalid stored output mode. All 95 focused tests
passed, including historical and cross-project reuse, the R references,
and exact pipeline output identity. Formatting and strict Clippy passed.
The change added 15 Rust lines, including the validation cases.

## Library orientation

Quantification uses kallistors transcript-strand filters on up to 2,000
fragments from a 1 MiB prefix per mate. The run holds the positional index
and sampling buffers under its resource claims and replays the prefix into
the mapper using the same decoder. The manifest records directional,
ambiguous and unmapped counts, fragment lengths for eligible pairs, and
the inferred and applied settings.

On public yeast data, SRR29550557 gave 16 forward-only and 1,386 reverse-only
votes, and SRR6357072 gave 26 forward-only and 1,496 reverse-only votes
with 768 paired fragment-length observations. Both used TruSeq Stranded
mRNA, whose first read is antisense. An explicit forward run emitted the
conflict warning for SRR29550557. [Single-end methods](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8352112), [paired-end methods](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2879620), [Illumina strand convention](https://knowledge.illumina.com/library-preparation/rna-library-prep/library-preparation-rna-library-prep-faq-list/000001233).

Unstranded SRR2927253 gave 153 forward-only and 113 reverse-only votes
with 215 length observations. SRR22278189 gave 913 and 924 votes,
respectively, with 1,314 length observations. Both selected unstranded
and produced the same abundance HDF5 digests as explicit unstranded
mapping. Lower-coverage runs fell back to unstranded when the sample
had insufficient evidence. All four validation commands recorded one
FASTQ decoder open per file. [GSE74642 methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5919752/), [GSM6730694 protocol](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6730694), [sample digests and measurements](../../validation/scientific/library_orientation.json).

Focused checks covered synthetic single and paired orientations, prefix
replay, shared index behavior, configuration, and the frozen output
identity test. Formatting and strict Clippy passed.

## Exact edge adjustment

Correlation revision 9 computes a p-value from each defined unordered
Pearson or Spearman coefficient. Bounded sorted runs and a descending merge
compute the exact Benjamini–Hochberg ranks. Ties retain their full
multiplicity. Only probabilities for written edges retain adjusted values.
The module and edge tests keep the established partial-correlation degrees
of freedom, `n - 1 - rank([1, X])` for an adjusted matrix.

On the 2,000-gene `matrix-ci` top-k case, all 39,760 edge identities,
coefficients and raw p-values matched byte for byte. Exact adjustment
changed 12,141 q-values. The largest decrease was 0.00014816015. Across
three interleaved release trials per build with two CPUs, median wall time
rose from 0.482 to 0.631 seconds. Median peak RSS fell from 81.3 to 45.5 MiB.
The pair sorter wrote 15,800,624 temporary bytes in each exact trial.
[Release trials](../../bench/baselines/2026-11-20-exact-edge-bh.json)

R 4.5.3 `p.adjust(method = "BH")` ran on all 32,640 unordered pairs from
the threshold-zero output of the same 256-gene selection. Comparing the full
threshold table and the 1,024 top-k rows gave maximum absolute q-value
differences of 3.34e-16 for Pearson and 2.22e-16 for Spearman. The unit
reference also checks exact ties, omitted pairs, zero degrees of freedom,
multi-pass spills, and removal of scratch files on cancellation.

Two tiny-pipeline digests changed, for the top-k edge table and its
annotated copy. All other 43 tables kept their exact and rounded digests.
Existing R coefficient and topology fixtures retain their tolerances.

## Airway concordance

The [concordance report](WP3-concordance.json) records per-column absolute and
relative errors, undefined-value differences, statistic ranks, and the genes
whose significance calls changed. The pinned R rerun reproduced the frozen
p-values and masks before classifying the missing results. In each unpaired
airway contrast, four genes had zero counts, 159 were independently filtered,
and Cook's cutoff withheld `ENSG00000229807`. RNAA has the same masks and
records one Cook's outlier. For the cell-blocked contrasts, R independently
filtered 208 genes per contrast and RNAA's adjusted-p-value mask differed at
nine genes. GTEx's four missing genes per contrast and yeast's ten missing
genes had all-zero counts. The yeast Wald rank correlation was 0.972603 and
significance calls agreed at both 0.10 and 0.05. On the C++ kallisto inputs,
the largest absolute tximport length-factor error was `8.88e-16`.

The fixture covers 516 real genes and eight human airway smooth-muscle samples
from four cell lines under untreated and dexamethasone-treated conditions.
The generator selects genes across the observed abundance range and includes
four all-zero rows. The same reads-derived counts feed both fits. RNAA and R
selected parametric dispersion in both designs. Both RNAA contrasts used the
same tolerances as the existing workflow gates wherever applied.

| Column | Unpaired max absolute | Unpaired max relative | Cell-blocked max absolute | Cell-blocked max relative |
| --- | ---: | ---: | ---: | ---: |
| baseMean | 2.91e-10 | 4.39e-15 | 2.91e-10 | 4.39e-15 |
| log2FoldChange | 1.06e-9 | 2.59e-9 | 0.00753 | 0.830 |
| lfcSE | 2.14e-13 | 3.83e-13 | 0.0339 | 0.0301 |
| stat | 3.28e-10 | 2.59e-9 | 0.1993 | 0.866 |
| pvalue | 9.10e-14 | 7.46e-11 | 0.0106 | 9.01 |
| padj | 2.66e-13 | 7.46e-11 | 0.0159 | 9.31 |

Both contrast directions had the same maxima. Relative error uses nonzero
R values. The Wald-statistic Spearman correlation was 0.999854 (unpaired)
and 0.999973 (cell-blocked). At alpha 0.05 both designs agreed on every
significance call. At 0.10, the unpaired design agreed on every call and the
cell-blocked design differed for one gene per contrast. Raw p-value
missingness matched in both designs. Cell blocking produced nine differences
per contrast in adjusted-p-value missingness, consistent with different
independent-filtering cutoffs. Normalized-count absolute error was at most
`4.95e-10` in either design. VST and size factor errors were at most
`5.87e-14` and `4.45e-15`, respectively.

Offline tests gate the unpaired fit against all R outputs. The cell-blocked
test gates normalization, dispersion fit type, VST, and raw p-value
missingness. The full Wald and independent-filtering discrepancy is open
(ADR 0002). See the scientific fixture guide for regeneration and per-column
diagnostics.

The unpaired `B − A` contrast also matches the pinned DESeq2 tables at
independent-filtering alpha 0.05 and 0.20, including the adjusted-p-value
missingness mask. The numbers of missing adjusted p-values at alpha 0.05,
0.10, and 0.20 are 154, 164, and 194. Counts, raw Wald statistics, and raw
p-values are unaffected by this option. The fitted design and the resolved
alpha are recorded in the exported provenance. Respecifying the default
0.10 uses the same request as leaving it unset.

At a log2 fold-change threshold of 0.5, all six requested result tables
match R DESeq2 within the Wald tolerance, including missingness. The comparison
covers `greater-abs`, `less-abs`, `greater`, and `less`, with both contrast
directions for the one-sided alternatives.

Likelihood-ratio tests use the same filtered cohort as the full model. An
independent comparison of the unpaired airway model with `~ 1` as the reduced
formula gave 511 defined p-values and 47 genes significant at 0.10 in both
engines. The maximum absolute differences were 1.54e-10 in the likelihood
ratio, 2.06e-12 in p-values, and 9.75e-13 in adjusted p-values. Missingness and
significance calls agreed. The workflow reference test passed both contrast
directions. The CLI smoke run exported an unlabelled LRT and an LRT with an
explicit contrast. Their statistics and p-values agreed for 1,988 genes.
Both passed the strict current-request check.

`--lfc-shrinkage ashr` compares RNAA posterior fold changes and standard
deviations against `DESeq2::lfcShrink(type = "ashr")` with ashr 2.2.63 on
the unpaired airway data in both contrast directions. The emitted p-values,
adjusted p-values and statistic remain those of the original test.

## Large-group GTEx concordance

The reference uses R 4.6.2 and DESeq2 1.52.0 on 1,028 public GTEx v8 Kidney
Cortex genes. Both engines selected a parametric dispersion trend and refit
22 genes when comparing 22 and 30 samples by age bin. The fixture checks
original-count normalization, VST and size factors as well as inference.

| Result field | Wald max absolute | Wald max relative | LRT max absolute | LRT max relative |
| --- | ---: | ---: | ---: | ---: |
| baseMean | 2.91e-10 | 5.12e-15 | 2.91e-10 | 5.12e-15 |
| log2FoldChange | 3.59e-10 | 4.25e-9 | 3.59e-10 | 4.25e-9 |
| lfcSE | 4.40e-9 | 1.80e-8 | 4.40e-9 | 1.80e-8 |
| stat | 7.68e-9 | 2.23e-8 | 5.64e-9 | 4.60e-8 |
| pvalue | 5.78e-9 | 7.91e-9 | 6.04e-9 | 8.32e-9 |
| padj | 2.65e-14 | 3.81e-14 | 3.67e-13 | 4.56e-13 |

The directions had the same maxima. All missing-value masks and significance
calls at adjusted p < 0.05 and < 0.10 matched. Statistic rank correlation
was 0.999980 for Wald and 1.000000 for LRT. The admission estimate allows
concurrent retention of the original and replacement fits. All four synthetic
DE calibration cases met the resource bound. The largest case reserved
8,145 MiB against 1,145 MiB peak RSS. A large dataset with active refits is
still needed to measure their high-water mark directly.

## Public yeast read panel

RNAA recovered all 1,600 independently verified exact assignments from 3,200
public yeast reads. Normalized counts agreed with R within 7.96e-13. All Wald
missingness masks and three significance calls at adjusted p < 0.05 matched.
Dense Spearman agreed within 5.56e-16 using RNAA's constant-row policy.

On the same input, C++ kallisto 0.52.0 assigned 1,477 reads, producing 23
differing count cells. All four C++ abundance tables are frozen as inputs to
a separate check. RNAA imported them through canonical HDF5, and all 152
rounded count cells matched R tximport 1.40.0 in each of `no`, `scaledTPM`
and `lengthScaledTPM`. The centered length offsets also agreed within the
declared tolerance in `no` mode.

RNAA and R both selected a local dispersion trend on the exact assignments.
Against R, RNAA's VST differed by up to 0.2195 and its Wald log2 fold changes
by up to 0.1212, with a maximum raw p-value difference of 0.3013. The fixture
retains both independent outputs. The exact-assignment test and the separate
airway and GTEx inference gates cover the behavior specified for each panel.

## rsdeseq2 0.6.0 qualification

RNAA uses the engine's `Analysis` API for Wald, LRT and Cook's replacement.
The engine chooses the local trend when its parametric fit fails. RNAA records
the selected trend and continues to apply its contrast-specific result policy.

All 23 scientific-reference tests and the public yeast workflow passed on
macOS ARM64. Airway, GTEx and yeast chose the same trends and had the same
significance-call differences from R as the earlier 0.5.0 qualification.
[Per-column concordance and missingness](WP3-concordance.json)

The old binary reproduced the frozen non-transcript table digests when
replaying the same tiny pipeline dataset. Across 150 genes, the largest
absolute change in DE log2 fold change was 3.60 × 10⁻¹². No adjusted
p-value crossed 0.05. All 1,200 directed top-k edges and the partition of
the 120 module genes were the same. The maximum top-k coefficient change
was 2.27 × 10⁻¹⁴. Dense Spearman values differed by more than 10⁻⁹ in
1,072 of 1,600 cells, with a maximum change of 0.05714. Nine of the
45 rounded digests and 26 exact digests changed. The updated fixture
passes on macOS ARM64. The numerical-policy decision and Linux verification
remain open.

The 0.6.1 refresh passed all 23 scientific-reference tests and the public
yeast workflow on macOS ARM64. The concordance report differs only in the
recorded engine version, and the exact check matched all 45 tiny-pipeline
tables on macOS. The follow-up Ubuntu checks reproduced all 45 rounded
digests and matched macOS exactly on the DE, VST, dense Spearman, and module
tables. [Cross-platform measurements](../../bench/baselines/2026-11-24-rsdeseq2-0.6.1-output-identity.json)

## rsdeseq2 0.7.0 qualification

RNAA uses the published rsdeseq2 0.7.0 and records DE algorithm version 10.
The engine replaces its ICU collation and moves to rcompat formula, numeric,
and shrinkage 0.2.0. The existing engine-version fields in the DE and
correlation requests invalidate reuse under earlier engine versions.
[Upstream release](https://github.com/deminden/rsdeseq2/releases/tag/v0.7.0)

On macOS ARM64, all 23 independent scientific-reference tests passed,
including Airway, GTEx, Wald, LRT, and ashr. The old 0.6.2 executable
reproduced the committed DE digest before comparison. In the 150-gene tiny
pipeline, one gene changed in four fields. The maximum absolute differences
were 3.33 × 10⁻¹⁶ for log2 fold change, 6.66 × 10⁻¹⁶ for its standard error,
1.67 × 10⁻¹⁶ for the statistic, and 1.11 × 10⁻¹⁶ for the raw p-value. All
adjusted p-values were identical. The fixture updates four exact digests for
the same two DE tables exported in the top-k and dense runs. All 45 rounded
digests and the other 41 exact digests matched.

The refreshed exact replay and the public yeast read test passed locally.
Three interleaved debug trials per version used fresh `matrix-ci` projects
with 12 samples, 8,000 transcripts, four CPUs and 4 GiB on the same Apple M5.
Median DE wall time fell from 686 to 629 ms, median fit time from 259.8 to
199.7 ms, and median peak RSS from 58.2 to 57.5 MiB. The trial wall times
were 683, 686, and 688 ms for 0.6.2 and 634, 625, and 629 ms for 0.7.0.
The dataset manifest SHA-256 was
`caa75308eaea06f2fec80d5df5d9ce78350346fcef54219d7ae999d2659c4b1f`.

### Cox–Reid determinant range in wide designs

The published 0.7.0 engine failed during normalization of a 200-library
synthetic cohort with 100 batch levels and two conditions. The model
`~ batch + condition` had 101 coefficients, full rank and positive
residual degrees of freedom. RNAA reports the actual imported dimensions and
preserves the prior selected generation on this failure.

The same error reproduced through the public rsdeseq2 Cox–Reid function.
With two samples in each batch and one sample per condition, the determinant
of the unweighted design crossproduct is `100 * 2^99`. With a constant working
weight `w = mean / (1 + dispersion * mean)`, the log determinant is
`ln(100) + 99 * ln(2) + 101 * ln(w)`. The published code first multiplies
the pivots to obtain the unlogged determinant. The two closed-form cases
had finite log determinants of 1003.461019 and −857.017738. Both raw
determinants were outside the representable range and both calls failed.
[Published Cox–Reid implementation](https://github.com/deminden/rsdeseq2/blob/v0.7.0/crates/rsdeseq2/src/dispersion/gene_est/implementation/cox_reid.rs#L137-L145)

The first candidate recovered logarithms when the LU product became zero
or infinite. Two more full-rank 101-coefficient cases exposed loss of
precision when the final product was subnormal and when an intermediate
product was subnormal before the final product returned to the normal
range. The paired-batch design gives a closed form using its diagonal
batch block and the scalar Schur complement for condition.

| Case | Closed-form penalty | First candidate |
| --- | ---: | ---: |
| Subnormal final product | 371.373168173543 | 371.415317004474 |
| Subnormal intermediate, normal final product | 349.053884300774 | 349.204135361603 |

The revised patch checks pivot products in determinant order and sums
logarithms after a range loss. Both new cases agree with the closed forms
within 10⁻¹⁰. All six earlier direct results, including the four ordinary
results, matched exactly. A zero-pivot design still fails. The 25 targeted
gene-estimation tests and strict library Clippy passed on the patched
published source.
[Patch against rsdeseq2 0.7.0](../../docs/adr/patches/rsdeseq2-0.7.0-cox-reid-logdet.patch)

From the rsdeseq2 `v0.7.0` checkout, apply the patch with `git apply` and
run `cargo test -p rsdeseq2 cox_reid`. The same patch applies to the
published crate source with `patch -p3`, verified with a dry run.
The local rsdeseq2 0.8.0 development snapshot at `76eda5b0` still computes
the raw determinant first. The revised patch also passed a dry run on
the current upstream `main` source. The registry still lists 0.7.0 as
the latest stable release. [Latest rsdeseq2 release](https://github.com/deminden/rsdeseq2/releases/tag/v0.7.0)

An isolated RNAA build with the first patch completed normalization and strict
export of the 100-level cohort. The exported count and VST matrices contained
98 genes by 200 samples and every numeric cell was finite. The same build
matched all eight exported scientific table digests from an independent stock
run on the 16-level control. Fifteen focused RNAA tests, formatting and strict
Clippy passed against the released dependency. RNAA continues to resolve
the published 0.7.0 package.

The reusable wide-design replay builds the same 384-transcript fixture and
fits the Wald B-versus-A contrast on 16 and 100 batch levels. It checks full
rank, residual degrees of freedom, sample order, finite matrix values and
strict export digests. The revised patch passed the 101-coefficient model
with 99 residual degrees of freedom. Its eight normalization table digests
matched the earlier candidate, and all ten tables on the 16-level control
matched the published 0.7.0 build. The published build still failed the wide
Wald fit with the 101-coefficient determinant diagnostic.
[Replay script](../../bench/qualify_wide_de.py) ·
[Wald qualification results](../../bench/baselines/2026-12-02-wide-de-wald-macos-arm64.json)

## rsdeseq2 0.8.0 integration

RNAA 0.5.0 uses the released engine and records DE algorithm revision 11.
DESeq2 1.54.0 independently reproduced the GLM fallback differences in the
synthetic and airway panels. All 23 scientific references passed at their
existing tolerances after regenerating those two panels. The largest
synthetic log2 fold-change movement between the two R versions was 0.00669
for the numeric-design extreme outlier. The comparable synthetic and
airway adjusted p-values stayed on the same side of both 0.05 and 0.10.
The tiny replay kept all 45 table names, changed 20 exact and 19 rounded
digests across DE, VST and downstream network tables, and preserved the
other digests. The 16-batch fit and strict export passed. The published
engine still returned a Cox–Reid determinant error at 101 coefficients.
[rsdeseq2 0.8.0 release](https://github.com/deminden/rsdeseq2/releases/tag/v0.8.0) ·
[Wide-fit replay](../../bench/baselines/2026-12-02-rsdeseq2-0.8.0-wide-de-macos-arm64.json)

## mincorr 0.4.0 qualification

RNAA pins the commit tagged mincorr 0.4.0 and uses its library without the
standalone CLI feature. `corr` adds `gaussian-rank`, `dcor`, and `xi`.
Gaussian-rank converts average ranks to normal scores and reports the
t-test p-value and Benjamini–Hochberg q-value in edge output. Xi reports
the maximum of the directional estimates for each unordered pair.

The public mincorr API computes bounded Kendall, HellCor, distance and Xi
tiles. The Kendall estimate covers the upstream pair-sign bitset cache.
New kernel tests compare tied inputs against mincorr and check exact tile
symmetry. CLI tests verify the published native edge formats for all three
new methods. The request-version test covers HellCor and the three new
methods at revision 13, with Spearman and Kendall at revision 11. All 23
R-reference tests and the exact tiny pipeline passed.
Six scaling probes covered the new methods and Kendall with 600 observations.
Each reservation fit at 1.67–2.80× measured RSS. Strict Clippy passed on the
affected crates.
[Scaling measurements](../../bench/baselines/2026-11-26-mincorr-0.4.0.json)
[mincorr 0.4.0 source](https://github.com/deminden/min-rust-corr/commit/766f8d414e197d307f5039c500997ce39bd29e98)

### Use mincorr's symmetric kernels

Kendall, HellCor, distance correlation and symmetric Chatterjee ξ share
one tile implementation. It evaluates the overlapping square through
mincorr's triangular path and uses rectangular calls for disjoint ranges.
mincorr itself orders the arguments where the floating-point order matters.

Eight sparse network probes at two tile widths reproduced their HDF5 edge
digests and tile statistics exactly. The memory claims fit at 2.52–2.84
times peak RSS. In the paired 128-gene HellCor debug probe, median kernel
time moved from 2.74 to 2.65 seconds. Thirteen focused tests and strict
Clippy passed. The request algorithm versions stayed the same.
[Tile comparison](../../bench/baselines/2026-11-26-mincorr-symmetric-tile-dispatch.json)

## Matrix readers

The documented Python and R snippets both read RNAA-generated count and
expression HDF5 matrices locally with the expected labels, values and
annotations. Linux CI installs the R reader as well as the Python packages and
requires both checks to execute.

AnnData exports Deflate-compress `X` in chunks of at most 8,192 cells. The
encoder writes directly to the bounded export sink. The h5py check now reads
both compressed exports and compares the transposed values and axes with
the native matrices. AnnData 0.13.4 independently loaded both datasets with
exact values, types and annotations. A wider count fixture verifies partial
chunks and the full uint32 range. Seventeen focused tests passed, including
scientific output identity, and both reader snippets, formatting and strict
Clippy passed.

The native reader accepts revision 2 matrices with a single Deflate filter.
It checks index geometry and size before enumerating chunks, rejects partial
streams or decoded lengths outside the chunk shape, and verifies the pinned
file even when it reuses a decoded chunk. The test covers a writer that
appends full chunks and a final tail. An independent h5py-generated matrix
also projected to AnnData with exact values and labels. All 31 focused
tests passed, including legacy matrix reuse and scientific output identity.

Export planning now authenticates dimensions and label offsets without
walking numerical chunk indexes. It reserves memory for the full reader
and derives per-output byte limits from decoded values and labels. The
dense regression produces TSV larger than the previous physical-size limit
and verifies that the new allowance covers it. Native count and dense
correlation writers now use Deflate on eligible indexes, while retaining
raw chunks for larger layouts. The header-only inspection keeps the export
capacity-wait check at write admission. Forty-seven focused tests passed,
including scientific output identity. Python and R read the compressed native
count fixture, and formatting and strict Clippy passed for the changed crates.

Sparse edge consumers now accept a native HDF5 layout with the TSV stream
stored in bounded Deflate chunks. Annotation and CSV/TSV projections preserve
field order, quoted identifiers and numeric text. The CLI regression exports
a sealed sparse HDF5 table whose decoded TSV exceeds the earlier physical-file
allowance. Correlation now streams top-k and threshold edges and their annotation
sidecars directly to the native format. Pair statistics reserve decoded scratch
space separately from the final archive. Local and shared reuse preserve the
filenames of historical TSV generations.
Verification covered 30 focused unit tests and 38 integration tests, including
scientific output identity and shared dense and sparse reuse. A dense fixture
exercised valid Deflate expansion beyond the original 1 KiB allowance. The
native readers and writers now use the same conservative compressed chunk bound.
Formatting and strict Clippy passed for the changed crates.

The project report uses the fitted cohort's recorded PCA and QC evidence and
reads the native size-factor, contrast and enrichment results. It shows current
run QC and uses the verified run-info artifact for each identified quantification
generation. The synthetic pipeline test verifies generation and software labels,
contrast and enrichment results, and preservation of the previous report after
source corruption. The public yeast fixture checks the displayed mapping rates
against all four quantification generations.
