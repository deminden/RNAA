# Phase 3 — scientific hardening

No R installation was available on the build machine (`Rscript` not found),
so no new R-generated reference could be produced. Work that needs an R oracle
was either not started or stopped at the decision the owner's rules imply.

| WP | Status |
| --- | --- |
| 3.1 real-data and realistic-scale oracles | not done: needs R (DESeq2, tximport) to generate references; the generators in `validation/scientific` are ready to extend |
| 3.2 seven-or-more replicates | behaviour pinned and documented: rsdeseq2 has no outlier replacement, so Cook's outliers keep NA p-values in large groups; the DE manifest records `outlier_policy = cooks_cutoff_without_replacement`; `docs/model-designs.md` explains it; upstream request in ADR 0002 |
| 3.3 typed options and validation | partly: `ProjectConfig::validate` now calls the download, reference and DE validators; `Deseq2Config::validate` checks design, count mode and transform; `CorrConfig::validate` checks method, adjustment, model, output spec and gene-set grammar (parser moved to core). rlog removed (ADR 0001, owner decision 6). Strings were not yet replaced by enums |
| 3.4 DE options | not exposed: rsdeseq2 already supports alpha, lfcThreshold, LRT and shrinkage, but each must be validated against R first (ADR 0002) |
| 3.5 edge statistics | done: Pearson/Spearman edge tables gain `p_value` (t distribution; `n - 2`, or `n - 1 - rank([1, X])` after residualisation — the partial-correlation degrees of freedom; the prompt's literal `n - rank - 2` would double-count the intercept) and `q_value` (BH over every evaluated pair, from a 2^20-bin histogram of all pairs: a conservative upper bound on exact BH, tested against exact `p.adjust` and for monotonicity). Module `t_value` uses the same degrees of freedom. Correlation algorithm revision 8, module revision 3. Coefficients are byte-identical to the previous release (checked against the identity fixture). Cost: scratch copy of the edge table and 24 MiB of histogram |
| 3.6 modules | neighbour count configurable (`--module-neighbors`, default 20, omitted from requests at the default so digests are unchanged); largest component and genes in modules recorded; a warning when one component holds more than half of the genes. Over-representation (`module_ora.tsv`: hypergeometric upper tail, BH over all module-by-pathway tests, checked against exact rational sums and `p.adjust` cases) is now the primary enrichment table; `module_fgsea.tsv` gains `padj_global` and is documented as descriptive. Community detection not done (needs an R/Python reference run for validation). Opt-in community detection added: `--module-communities <RESOLUTION>` runs deterministic Louvain over the shared-nearest-neighbour (Jaccard) graph; validated against networkx 3.7 on a planted-partition fixture (ARI ≥ 0.95, modularity not lower) and on synthetic expression with planted programmes (ARI ≥ 0.9). Default requests, manifests and outputs are unchanged |
| 3.7 defaults | decision 7: network filesystems detected at `init` and in `doctor`. Decision 8: `rnaa run --min-success-fraction` (default 0.9). Decision 5 (explicit nuisance model) and reference pinning not done; the user agent now carries the package version |
| 3.8 smart inputs | not done (needs an engine sampling API, ADR 0002) |
| 3.9 outputs | not done |

All changes kept the output-identity digests and the R-oracle suite unchanged.
