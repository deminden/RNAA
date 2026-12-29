# Typed metadata and model designs

`rnaa deseq2 --independent-filter-alpha 0.05` or
`deseq2.independent_filter_alpha = 0.05` sets the target significance level used
when choosing the DESeq2 independent-filtering cutoff. The default is 0.10.
Changing the setting can change which genes receive adjusted p-values and the
adjusted values for retained genes. The DE manifest records the effective
setting. The fitted model and raw Wald p-values use the same inputs at each
alpha.

`rnaa deseq2 --lfc-threshold 0.5 --lfc-alternative greater-abs` tests whether
the absolute log2 fold change exceeds 0.5. Available alternatives are
`greater-abs` (the default), `less-abs` (absolute effect below the threshold),
`greater` (effect above the threshold), and `less` (effect below the negative
threshold). `greater` and `less` use the direction of the requested contrast.
Set `log2_fold_change` and `alternative` in `[deseq2.wald_threshold]` to apply the
same test to future DE runs. The setting changes the Wald statistic and
p-values. The model fit and reported log2 fold change use the original model.

`rnaa deseq2 --design '~ batch + condition' --reduced-design '~ batch'` runs
a likelihood-ratio test for the contribution of condition. The reduced
formula can also be set with `deseq2.reduced_design`. With an explicit
contrast, the table displays that contrast's log2 fold change and standard
error while testing the difference between the full and reduced models.
Without a contrast, the `de_lrt.h5` table displays the last full-model
coefficient. Wald thresholds apply only to Wald tests.

`rnaa deseq2 --lfc-shrinkage ashr` or `deseq2.lfc_shrinkage = "ashr"` applies
adaptive shrinkage to reported effects. The table's `log2FoldChange` and
`lfcSE` become the posterior mean and posterior standard deviation. The
original test supplies `stat`, `pvalue` and `padj`. Genes with undefined tests
can receive prior-based effect summaries while retaining undefined p-values.
The manifest records the method and any optimizer warnings by contrast.

RNAA uses the same typed model builder for DE and correlation adjustment.
It does not infer a continuous variable from numeric-looking strings.
`condition` and `batch` are factors by default. Declare other covariates in
`rnaa.toml` before using them in a design:

```toml
[metadata]
minimum_replicates = 2
missing_values = ["NA", "not collected"]

[metadata.columns.condition]
type = "factor"
levels = ["control", "treated"]
reference = "control"

[metadata.columns.age]
type = "numeric"

[metadata.columns.donor]
type = "factor"

[metadata.columns.source_url]
type = "ignore"
```

Use the level labels in your own samplesheet. Unknown configuration sections/keys,
unsupported project schema versions (only version 1 is supported), and invalid
type/level/reference combinations are errors. Model column names use ASCII letters,
digits and underscores, starting with a letter or underscore. Identifier/ignored
columns can retain other source column names, using quoted TOML keys when needed.

## Types and missing values

- `factor` preserves string categories, including distinct labels `01` and `1`.
  Declared levels define the allowed values and their order. Unobserved nonreference
  levels are omitted from the actual model; the full declaration stays in provenance.
  An explicit reference must be observed after selection, grouping and QC.
- `numeric` requires finite floating-point values. Invalid numbers and infinities
  fail. Equivalent forms such as `21` and `21.0` agree across technical runs.
- `identifier` and `ignore` exclude a column from modeling. Biological/run IDs and
  read paths cannot be reassigned as numeric/factor covariates. Study or donor
  covariates can be explicitly declared when scientifically appropriate.

Values are trimmed before model interpretation. Empty/whitespace-only values always
fail for a referenced variable. Additional missing markers are explicit, exact and
case sensitive. `NA` is not silently made missing unless configured that way.
Missing values are neither imputed nor dropped automatically.

If factor levels are omitted, the observed levels are sorted and frozen in the
request. If its reference is omitted, RNAA uses the first declared level, or the
first sorted observed level. Declare a reference to prevent a selected subset from
choosing another baseline. A missing declared reference fails instead of silently
switching it. Model/contrast values must agree within a biological sample's runs.

## Formula and preflight

Configuration loading checks formula structure and rejects offsets for active
correlation adjustment. Command-line model overrides undergo the same checks
before an analysis job starts.

The native engine validates its supported formula syntax, including main effects,
interactions, intercept control and supported transforms. RNAA's variable discovery
distinguishes function names, quoted labels and named arguments from covariates.
Dot formulas expand only declared factor/numeric columns present in the metadata;
identity and operational columns do not become predictors through `.`.

An intercept-only `~ 1` model preserves the biological sample dimension. DE requires
at least one coefficient. Both DE and adjustment require a full-rank matrix and
positive residual degrees of freedom. Confounding and saturated designs fail
before a replacement output generation or expression fitting is started.

Categorical contrasts are resolved against that actual model, its observed levels
and reference. Every contrasted level must contain at least
`metadata.minimum_replicates` biological samples, default two. Technical runs do
not increase this count. Contrasts against numeric covariates, absent levels,
duplicate/unsafe output names and non-estimable effects fail before fitting.
Automatically generated contrast filenames are sanitized without changing the
scientific level labels. Supported DE formula offsets are frozen in the contract;
linear residualization rejects offsets explicitly.

Formula-level releveling is resolved against the resulting coefficients, including
transformed factor names. A full-indicator model such as `~ 0 + condition` has no
treatment baseline; its contrast subtracts the two group coefficients. A request
with multiple estimable views of the same source factor is rejected as ambiguous.
Categorical Wald results retain the engine's two-group zero rule: expression only
in a third group does not turn a zero-versus-zero comparison into an apparent effect.

## Saved design and publication

`model_design.json` is a registered, sealed output of DE and residualization. It
records the formula, schema, sample order, typed values, observed levels, references,
coefficient names, row-major matrix, offsets, rank, residual degrees of freedom and
resolved contrast vectors with source/actual factor names and per-sample group
labels. Its typed model values are part of the scientific request.
DE request revision 6 and correlation revision 5 use a [scientific metadata
projection](scientific-cache.md) while retaining full schema/source observations.

Publication checks scientific settings against both the current project catalog
and the saved configuration. Schema/design changes during a fit cannot publish an
old model under new settings. Catalog guards run inside the publication transaction;
file checks run outside it. Thread-count changes do not invalidate this observation
guard. Default correlation also refuses a DE matrix whose reconstructed current
model/membership or DE settings differ from its recorded scientific contract.
It also revalidates current count dependencies. DE/correlation publication observes
upstream quantification settings and source metadata so a policy edit during fitting
cannot silently attach old native counts to the new requested context.

Preflight failures leave existing result generations and valid run counts intact,
record a failed attempt and mark the requested project stage failed. A valid
design can still fail during estimation. A fit error reports the gene, sample
and coefficient counts. Wide full-rank designs that exceeded the numeric range
of the Cox–Reid determinant fit since rsdeseq2 0.10.1.
[101-coefficient results](../bench/baselines/2026-12-23-rsdeseq2-0.10.1-wide-de-macos-arm64.json) · [Wide-design qualification](../review/reports/WP3.md#coxreid-determinant-range-in-wide-designs)

Editable model values survive [controlled metadata refresh](metadata-refresh.md),
with retained source witnesses and explicit conflict policies. Identity/selection
corrections use registered overrides and resolution. Unused operational fields are
excluded from scientific cache identity; independent scientific oracle fixtures
remain open.

## Designs with many groups

With many batches or more than two conditions, three things decide what can be tested:

- **Can the model be fitted?** Two factors can be told apart if samples connect all their levels. A batch with one condition is fine if
  that condition also occurs in another batch. A batch whose conditions occur nowhere else is not: its effect and theirs
  are the same column of the matrix. `rnaa resolve` names all such groups with their numbers of samples, and `rnaa run` stops there. Leave
  these runs out, or remove `batch` from the design if the batches are comparable.
- **Can a contrast be estimated?** In a model that can be fitted, every pair of levels can be compared. If no batch has
  both levels, the comparison is indirect: it goes through conditions that share a batch with each of them. The result is valid
  under the model, but its standard error is larger and it relies on batch effects that add up. RNAA prints a note for such a contrast, and
  writes `indirect` into the column `estimability` of its tables and into the manifest under `result_policies`. Prefer the control of the same batch.
- **What is the reference?** RNAA tests only the contrasts that you name, so nothing is compared with a level that sorting put first. Without a contrast it lists
  the levels. `reference` under `[metadata.columns.NAME]` sets the baseline of the coefficients, which matters for the model matrix and not for named contrasts.

`rnaa deseq2 --dry-run --contrast ...` checks all of this for the counted runs in seconds.

## Warnings about a fit

`rnaa deseq2` and `rnaa run` print a warning in three cases. DESeq2 1.54.2 gives
the same statistics without a warning.

| Warning | Meaning | What to do |
| --- | --- | --- |
| `unscaled_covariates` | A numeric covariate in raw units, such as age or minutes of ischemia, makes the design badly conditioned. | Scale it in the design, for example `~ scale(age) + condition`. The other coefficients keep their meaning. |
| `not_converged` | The fit of some genes did not converge. | Scale numeric covariates, and treat these genes with care. |
| `overshot_dispersions` | The dispersion search of some genes stopped at its lower bound, so their standard errors are too small. This happens with hundreds of samples. | Do not rely on the p-values of these genes alone. |

The result keeps its warnings under `fit_warnings` in `deseq2_manifest.json`, with
the first 1,000 affected genes. They are printed again when the result is reused,
and `rnaa report` repeats them. A fit that fails outright because of covariate
units gives the same advice in its error.
[Background and measurements](https://github.com/deminden/rsdeseq2/blob/v0.11.0/docs/reports/covariate-scaling-0.11.0.md)

## Outliers with seven or more replicates

RNAA follows DESeq2's default `minReplicatesForReplace = 7` for Wald and
likelihood-ratio tests. A design cell is a group of samples with identical
rows in the fitted model matrix. Counts flagged by Cook's distance in an
eligible cell are replaced for the affected gene's refit. The result table
applies Cook's filtering to the resulting diagnostics. The exported count,
normalized-count and VST matrices use the original observed counts.

The DE manifest records `outlier_policy` and `outlier_refitted_genes`. Both
contrast directions match the independent R results on the GTEx Kidney
Cortex panel. See the [scientific validation report](../review/reports/WP3.md#large-group-gtex-concordance).
