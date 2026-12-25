# Independent scientific references

These expected values come from executing R package APIs. Mandatory offline Rust
tests compare actual RNAA workflows with the saved values; R is not a production
or test-runtime dependency. Missing fixtures, mismatched file/generator/input
hashes, missing numerical values and differences outside the declared tolerances
fail the tests. Expected values are never derived from RNAA output or refreshed
automatically in CI.

The reference families are:

| Family | Independent source | Coverage |
| --- | --- | --- |
| `deseq2` | Upstream R 4.6.1 / DESeq2 1.52.0 fixture at the exact revision in its provenance | Default four-gene fit, parametric failure/local fallback, normalized counts, size factors, Wald results |
| `tximport` | R 4.6.2, tximport 1.40.0, DESeq2 1.52.0 | All three import modes, fractional counts and half-to-even rounding, zero abundance, zero effective length without mass, unmapped mass, versioned GENCODE/PAR_Y IDs, gene lengths and complete offsets; single-run and split-lane native import routes |
| `de_workflows` | R 4.6.2, DESeq2 1.54.0 | Categorical/numeric designs, numeric and factor interactions, both contrast directions, three levels, all-zero/low-expression/outlier rows, Cook's filtering, independent filtering/BH, normalized counts, size factors and VST |
| `airway` | R 4.6.2, DESeq2 1.54.0, airway 1.32.0 ([GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778)) | 516 real genes from eight samples, unpaired and cell-blocked designs. The unpaired comparisons cover default Wald results, two independent-filtering alphas, four fold-change alternatives, and an intercept-only reduced design for the likelihood-ratio test. Cell-blocked normalization, VST, dispersion fit type and raw p-value missingness are gated. See the [concordance report](../../review/reports/WP3.md) for the cell-blocked Wald and filtering differences. |
| `gtex` | R 4.6.2, DESeq2 1.52.0, GTEx v8 Kidney Cortex | 1,028 genes and 52 samples in groups of 22 and 30. Wald and likelihood-ratio tests with default Cook's replacement, both contrast directions, original-count matrices and size factors. |
| `yeast_reads` | Exact sequence assignments, R 4.6.2 / DESeq2 1.52.0 / tximport 1.40.0, C++ kallisto 0.52.0 | Offline CLI test using 3,200 reads from four public yeast libraries. Gene counts, normalized counts, Wald base means and result masks, and dense Spearman output. A separate gate checks all three gene count modes with frozen kallisto abundance tables as inputs. |
| `correlation` | R 4.6.2 stats, WGCNA 1.74, HellCor 1.3 | All five methods; ties, outliers, zero MAD, constants, two/three samples, near-perfect pairs; dense values, directed top-2 and inclusive thresholds 0, 0.75 and 1 |
| `modules` | R 4.6.2 stats, WGCNA 1.74, fgsea 1.38.0 | Standardized PCA with unequal scales, zero average, tied leading space and three samples; full graph membership/connectivity, report limits, score/rank values and seeded simple-permutation enrichment |
| `module_enrichment` | R 4.6.2, fgsea 1.38.0 | Seeded multilevel enrichment of the module workflow, and of 2,000 ranked genes with pathways from p = 0.6 to the limit of 1e-50 |

Every family has a `provenance.json` with file hashes, versions, generator identity
and tolerances. `oracle_sources.json` records the source/runtime artifact URLs and
SHA-256 values. The original upstream DE fixture and its MIT attribution are
preserved byte-for-byte, including its session information and generator URL.
The larger workflow generator's input file is also hashed.

Continuous import, normalization, VST and correlation comparisons generally allow
absolute plus relative error of `1e-9` each; import lengths/offsets and size factors
use tighter checks. Larger iterative Wald fits allow `1e-7` absolute plus relative
error: independently computed coefficients agree very closely, while a few
interaction standard errors/statistics differ by roughly `2.3e-8`–`6.5e-8` between
the numerical solvers. The four-gene reference retains its tighter `1e-8` gate.
Count rounding, gene/sample/edge identity, ordering and missingness are exact.
Native DE TSV empty cells correspond to R `NA`.

Correlation `*_raw.tsv` files retain unadapted R estimates. The expected matrix
contract declares every pair involving a constant row undefined, uses a unit
diagonal for variable rows, and snaps coefficients within eight machine epsilons
of either endpoint to exactly -1 or 1. This prevents a floating-point representation
of a perfect relationship from changing top-k ties or threshold=1 decisions.
The same policy is applied independently in the R generator and native kernel;
near-perfect relationships outside that tolerance remain unchanged. HellCor's
raw scalar self-estimator is not necessarily one, and the raw files preserve that
distinction. WGCNA uses `maxPOutliers=1`, individual Pearson fallback and one thread;
HellCor uses Kmax=Lmax=20 and alpha=6 without permutation p-values.

To regenerate the owned references, install the exact pinned R packages in
separate development libraries and run from the repository root. Use the
DESeq2 1.54.0 library for `generate_de.R`, `generate_airway.R` and the airway
missingness replay. Use the 1.52.0 library for the import, GTEx and yeast
panels and their missingness replay. Run `generate_missingness.R` once in
each library before freezing the affected families. Remove local BLAS path
prefixes from the generated session records before sealing.

```sh
Rscript validation/scientific/generate_import.R validation/scientific/tximport
Rscript validation/scientific/generate_de.R validation/scientific/de_workflows fixtures/native_workflow_counts.tsv
Rscript validation/scientific/generate_airway.R validation/scientific/airway
Rscript validation/scientific/generate_gtex.R validation/scientific/gtex /path/to/gtex_v8_real_wald
Rscript validation/scientific/generate_correlation.R validation/scientific/correlation
Rscript validation/scientific/generate_modules.R validation/scientific/modules
Rscript validation/scientific/generate_module_enrichment.R validation/scientific/module_enrichment
Rscript validation/scientific/generate_missingness.R validation/scientific validation/scientific
python3 validation/scientific/freeze_references.py tximport
python3 validation/scientific/freeze_references.py de_workflows
python3 validation/scientific/freeze_references.py airway
python3 validation/scientific/freeze_references.py gtex
python3 validation/scientific/freeze_references.py correlation
python3 validation/scientific/freeze_references.py modules
python3 validation/scientific/freeze_references.py module_enrichment
cargo test -p rnaa-stages --test it scientific_reference
```

Run the 200-library regression against a built RNAA binary when qualifying a
new rsdeseq2 release. It fits the Wald B-versus-A contrast with 16 and 100
paired batch levels and verifies the strict exports. Pass `--control-rnaa`
with a second RNAA binary to compare all ten tables on the 16-level control.

```sh
cargo build --release --locked -p rnaa -p rnaa-bench
python3 bench/qualify_wide_de.py target/release/rnaa-bench target/release/rnaa
```

[Wide-design qualification](../../review/reports/WP3.md#coxreid-determinant-range-in-wide-designs)

To reproduce the [concordance report](../../review/reports/WP3-concordance.json)
from current RNAA outputs:

```sh
concordance_dir=$(mktemp -d)
RNAA_AIRWAY_ACTUAL="$concordance_dir/airway" RNAA_GTEX_ACTUAL="$concordance_dir/gtex" \
  RNAA_TXIMPORT_ACTUAL="$concordance_dir/tximport" cargo test -p rnaa-stages --test it -- \
  real_airway_counts_against_r_reference real_gtex_replacement_matches_r_for_wald_and_lrt \
  public_yeast_kallisto_abundances_match_r_tximport
RNAA_YEAST_ACTUAL="$concordance_dir/yeast" cargo test -p rnaa --test it \
  public_yeast_reads_match_exact_assignments_and_r
python3 validation/scientific/concordance.py --airway "$concordance_dir/airway" \
  --gtex "$concordance_dir/gtex" --yeast "$concordance_dir/yeast" \
  --tximport "$concordance_dir/tximport" > "$concordance_dir/report.json"
```

`generate_missingness.R` checks that pinned DESeq2 reproduces the frozen p-values
and adjusted p-values before writing diagnostic reasons. It reruns result extraction
with Cook's cutoff and independent filtering disabled to distinguish those policies
from all-zero counts and unavailable tests. The report lists the reference reasons
and the observed RNAA masks, along with per-column errors, test-statistic rank
correlation, and changed significance calls at 0.10 and 0.05.

The freezer is an explicit review step. Review scientific and missingness changes
before resealing. The GTEx generator verifies the SHA-256 digests of the two
source TSVs recorded in `oracle_sources.json`. Packages
used for the current generation were installed in an isolated temporary library
with official CRAN/Bioconductor artifacts; nothing was installed into RNAA or a
global R environment. Session files record platform and transitive R versions.

RNAA 0.5.0 uses rsdeseq2 0.8.0. All 23 scientific-reference tests passed on
macOS ARM64 at the existing tolerances. The updated DESeq2 oracle changes
the numeric-design extreme outlier's log2 fold change by 0.00669. The
regenerated synthetic and airway results had no adjusted p-value threshold
crossings at 0.05 or 0.10 among comparable results.

RNAA 0.6.0 uses rsdeseq2 0.9.3 with the same references and tolerances, and
the reference tests pass on macOS ARM64. Moving from 0.9.1 to 0.9.3 left every
exported table of four benchmark cohorts byte-identical.

RNAA 0.6.1 uses rsdeseq2 0.10.1. The reference tests pass at the same
tolerances, and the exported tables of the four cohorts match 0.6.0 exactly.

RNAA 0.6.3 uses rsdeseq2 0.11.0. The reference tests pass at the same
tolerances, and the exported tables of the four cohorts match 0.6.2 exactly.

RNAA 0.7.0 uses rsdeseq2 0.12.0, rsfgsea 0.5.0 and mincorr 0.5.0. The reference
tests pass at the same tolerances. The exported tables of the four cohorts and
the correlations of 1,000 genes with four methods match exactly.

RNAA fits with the scheduler's CPU budget. VST is the supported transform.
Additional offset formulas and near-singular designs require separate
qualification. [Module policies](../../docs/module-enrichment.md)

The DESeq2 reference session information has its original host-specific BLAS path
redacted. Its provenance records both the upstream hash and the redacted-file hash;
the numerical reference fixtures are unchanged.

## Public yeast read panel

The reference is a 38-transcript subset of Ensembl Fungi release 63. It uses the
transcripts with nonzero assignments in an initial C++ kallisto run over the
first 1,500 reads of each library. `transcripts.fa` and `annotation.gtf` retain the
original FASTA records and GTF transcript features. The original files, four
run accessions, and download hashes are pinned in the [public yeast smoke manifest](../real-data-smoke/manifest.json).

The staging script takes 400 reads per library whose matching 31-mers all
support one transcript, then clips each to its longest contiguous exact segment
of at least 46 bases. It also takes 400 reads per library with zero matching
31-mers. The four libraries each contribute 800 reads. The independent R
generator checks the complete retained sequences on both strands and obtains
400 unique assignments per library before fitting DESeq2 with length offsets.

```sh
python3 validation/scientific/stage_yeast_reads.py /path/to/full/ena/fastqs validation/scientific/yeast_reads
Rscript validation/scientific/generate_yeast_reads.R validation/scientific/yeast_reads /path/to/kallisto
Rscript validation/scientific/generate_missingness.R validation/scientific validation/scientific
python3 validation/scientific/freeze_references.py yeast_reads
cargo test -p rnaa --test it public_yeast_reads_match_exact_assignments_and_r
cargo test -p rnaa-stages --test it public_yeast_kallisto_abundances_match_r_tximport
```

The CLI test compares gene counts exactly, normalized counts and Wald base means
numerically, and Wald missingness, dispersion fit type, and significance at adjusted
p < 0.05 and < 0.10 exactly.
It also compares the dense Spearman matrix, including undefined values for
constant profiles. The separate `cpp_counts.tsv` and `vst.tsv` document the
differences described in the [validation report](../../review/reports/WP3.md#public-yeast-read-panel).
