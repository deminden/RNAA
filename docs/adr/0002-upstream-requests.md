# ADR 0002: Requests to the engines

Status: open. RNAA does not implement statistics that belong in its engines.

## rsdeseq2

1. **Outlier replacement** (DESeq2 `replaceOutliers`, `minReplicatesForReplace`):
   an option on the builder that replaces counts with Cook's distance above the
   cutoff by trimmed-mean expectations and refits those genes, for levels with at
   least the given number of replicates. RNAA would enable it with R's default
   (7) and record it in the DE request. Until then RNAA reports
   `outlier_policy = cooks_cutoff_without_replacement`.
2. Already available and to be exposed once validated against R (needs an R
   installation to generate fixtures): independent-filtering alpha
   (`independent_filtering_alpha`), a log-fold-change threshold
   (`wald_lfc_threshold`), the likelihood-ratio test
   (`reduced_design`, `lrt_results_*`) and shrinkage (`shrinkage` module).

## kallistors

1. A streaming input API that accepts a `BufRead` per mate and reports decoded
   totals at the end, so that RNAA can validate FASTQ in the same pass instead of
   a preflight decode (WP1.3).
2. A sampling entry point (first N fragments) returning orientation counts for
   library-type inference (WP3.8).

## fasterp

1. Output to an arbitrary `Write` (or a record stream) so trimmed reads can flow
   into quantification without an uncompressed file (WP1.4); or, failing that,
   gzip output selected by option.
