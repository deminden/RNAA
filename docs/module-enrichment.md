# Module scores and enrichment

`rnaa corr --module-gmt pathways.gmt` uses a mutual positive Spearman neighbour
graph. Each variable gene selects its strongest 20 positive neighbours (or fewer
when unavailable). Edges require mutual selection; components meeting
`--module-min-size` are the full modules. This is RNAA's graph algorithm and does
not claim to reproduce WGCNA clustering.

When configuring modules in TOML, set `neighbors` under `[corr.modules]`.

### Opt-in: community detection

`--module-communities <RESOLUTION>` (or `community_resolution` under
`[corr.modules]`) replaces connected components with Louvain communities of the
shared-nearest-neighbour graph. Each gene's neighbour list is the same top-`k`
positive Spearman list; two genes are joined when either lists the other, with
weight equal to the Jaccard index of their neighbourhoods (each including the
gene itself). Louvain maximises modularity at the given resolution (1 is
standard Newman modularity; larger values give smaller communities). It is
deterministic: genes are visited in input order, a gene moves only to a
strictly better community, ties go to the lowest community label, and there is
no random seed. Communities of at least `--module-min-size` genes are modules;
scores, rankings and enrichment are computed exactly as for components. Use it
when one component swallows most genes (the chaining warning). The setting is
recorded in the request and in the manifest as `module_detection`; without it
requests and manifests are unchanged.

Validation: on a planted-partition fixture (150 nodes, six blocks) the
partition agrees with networkx 3.7 `louvain_communities` (adjusted Rand index
at least 0.95, modularity no lower), and on synthetic expression with four
planted 40-gene programmes plus noise genes the detected modules recover the
programmes with adjusted Rand index at least 0.9 for every planted gene.

Module construction always uses Spearman. The ordinary network independently
honors `corr.method` or `--method`; enabling modules no longer silently overrides it.

Scores are the first principal component of **all genes in the module**, after
centering each gene and dividing by its sample standard deviation. Scores have
mean zero and sample variance one. Their sign aligns with standardized average
expression. If that direction has zero projection, the first maximal sample
coordinate within numerical roundoff is positive. A tied leading eigenspace uses
its first nonzero canonical sample-axis projection before alignment. Numerical
ties use the recorded 64-machine-epsilon/sample-count rule. PCA failures fail the
attempt; there is no arithmetic-mean fallback.

The score convention is checked against independent R `prcomp` and normalized
WGCNA module-eigengene outputs. See the [reference corpus](../validation/scientific/README.md)
and [R's PCA documentation](https://search.r-project.org/R/refmans/stats/html/prcomp.html).
Tied eigenspaces are deliberately canonicalized instead of treating an arbitrary
rotation within the leading space as a uniquely defined score.

`--module-top` limits reporting only: membership, connectivity and PCA use the full
component. Modules sort by full size, then first input gene. Connectivity sums
positive Spearman coefficients to every other component member. Report ordering
rounds connectivity to an absolute `1e-10` grid, then uses input gene order, so
roundoff in mathematical ties cannot shuffle reporting. Files retain the original
unrounded connectivity values.

| File | Contents |
| --- | --- |
| `module_membership.tsv` | All component members, full size, connectivity and report rank |
| `modules_top_genes.tsv` | At most `--module-top` members per module; size still means full size |
| `module_eigengenes.tsv` | Full-component PCA scores with biological sample columns |
| `module_t_values.tsv` | Gene/module Spearman coefficients and finite t-derived ranking scores |
| `module_ora.tsv` | Primary enrichment: hypergeometric over-representation of each pathway among module members, BH over all module-by-pathway tests |
| `module_fgsea.tsv` | Secondary, descriptive: multilevel preranked enrichment, BH per module (`padj`) and over all modules (`padj_global`) |
| `module_fgsea_manifest.json` | Policies, diagnostics, exclusions, resource estimates and hashes |

Constant genes have undefined module correlations and are omitted from the ranking
universe and pathway overlap. Other undefined correlations fail the attempt.
Ranking converts Spearman coefficients using `samples - 2` degrees of freedom
(after residualisation, the partial-correlation degrees of freedom described in
[edge statistics](correlation-resources.md#edge-statistics)),
capping absolute correlation at `0.9999999` first, including perfect relationships.
These are ranking scores, not separately reported correlation-test p-values.

## Which enrichment to read

`module_ora.tsv` is the primary table. For module `M` and pathway `P`, both
restricted to the nonconstant gene universe `U`, `p_value` is the upper
hypergeometric tail `P(X >= |M ∩ P|)` (R: `phyper(k - 1, |P|, |U| - |P|, |M|,
lower.tail = FALSE)`), and `padj` is Benjamini–Hochberg over every module-by-
pathway test. Only pairs with at least one shared gene are written; the others
have p = 1 and are still counted in the adjustment. `expected` is
`|P| |M| / |U|` and `fold_enrichment` is overlap over expected.

`module_fgsea.tsv` ranks every gene by its correlation with the module score.
Module members are top-ranked by construction and genes are not independent, so
its p-values are descriptive: use them to see which pathways follow the module
score beyond membership, not as a test of membership. `padj_global` adjusts its
p-values over all modules and pathways together.

The p-values come from fgsea's multilevel method. It first draws
`--fgsea-permutations` random gene sets for each pathway size, then resolves the
small p-values further, down to 1e-50. `log2err` is the expected error of the
base-2 logarithm of a p-value. A pathway whose p-value cannot be determined,
because almost no random set deviates in its direction, has `NaN` and is not
counted in the adjustment; more permutations help.

`--fgsea-simple` stops after the permutations. Its p-values cannot fall below about
`1 / permutations`, so many strong pathways share the same value. RNAA before
0.7.1 always did this. The manifest names the method (`preranked_test`). Do not
compare p-values of the two methods.

GMT requires unique nonempty pathway names, a description field (possibly empty)
and unique nonempty gene IDs matching the computational matrix exactly. Unknown
and constant genes are removed from overlap; unmatched entries and filtered
pathways are counted in the manifest. Ambiguous GMT or no remaining pathway within
the size bounds fails before graph fitting.

```sh
rnaa corr --adjust none --geneset topvar:5000 --out edges:topk=50 \
  --module-gmt pathways.gmt --module-min-size 25 --module-top 100 \
  --fgsea-permutations 1000 --fgsea-seed 42 --fgsea-min-size 10 --fgsea-max-size 500
```

When setting module or fgsea options on the command line, include
`--module-gmt` in the same command.

Minimum module size must be at least two, report size positive and permutations
at least 100. Pathway bounds must satisfy
`1 <= min_size <= max_size < nonconstant_gene_count`; omitting the maximum uses
universe size minus one. Values are validated as supplied rather than silently
clamped. Both methods are independently checked against R fgsea 1.38.0 with fixed
seeds and matching universes. If a random set can consist of genes with zero
scores only, fgsea's multilevel p-values are too large. RNAA is checked against
the exact p-values there.

The graph stores at most 20 neighbours per gene. Neighbours/connectivity use
prepared Spearman rows and bounded tiles; PCA uses a samples-by-samples Gram
matrix. Neither phase allocates a gene-by-gene matrix. Memory/output estimates
cover input copies, graph storage, PCA, ranking/permutation scratch and worst-case
tables. `corr.block_rows`, `max_memory_mb`, `max_output_mb` and resolved thread
allocation apply to module work. An owned local thread pool includes the linked
enrichment library's parallel work.

## Shared resources and cancellation

Fresh CLI requests plan the network and modules under one fixed-buffer inspection
claim. Both plans use the same adjusted matrix witness. Pathway inspection verifies
the GMT against its frozen request digest and records pathway counts and field
bounds. The inspection phase retains dimensions and record sizes for admission.

Module execution reserves the resolved CPU threads, estimated memory and output
disk space. It validates the matrix, pathway identities and effective overlap as
it loads the inputs for computation. It releases the claim before the network
acquires its own claim. Healthy current and historical reuse occurs before opening
the resource pool.

Input loading enforces the admitted matrix record/identifier and
dimension bounds, and GMT pathway/name/field bounds before delivering bytes to
allocating parsers. The exact consumed input bytes must match their witnesses.
A changed source fails before module output is created, even when its length and
shape are unchanged. All six module tables and the module manifest share one
streaming output-byte allowance. Excess output fails the attempt; CLI publication
keeps the previously committed correlation generation selected.

Memory estimates include a 64 MiB baseline, decoded input, identifier/container
storage, pathway fields, graph/PCA buffers and thread/permutation scratch.
These are cooperative estimates, not OS RSS ceilings. Final correlation publication
uses a separate [metadata/catalog claim](correlation-resources.md); larger-cohort
and supported-host qualification remain open. Library callers pass the
witnessed matrix and pathways to `preflight_module_gsea`, reserve capacity, and
call `run_module_gsea` to validate the input bytes and execute the plan.
Module annotation sidecars use their own
[bounded annotation phase](correlation-annotation.md).

The owned-job fence is checked during input hashing/reads and parsing, row
preparation, graph tiles and connectivity, PCA row accumulation, between modules,
around enrichment calls, and within bounded table/manifest writes. Cancellation
stops further publication and releases claims after owned workers finish.
An individual ranking kernel, PCA eigendecomposition or linked enrichment call
remains non-interruptible; prompt cancellation inside those native calls is still
roadmap work.

Tests cover shared-capacity waits, cancellation and changed pathways while waiting,
impossible module budgets, reservation release and reuse with an unavailable
pool. Parser tests cover quoted/long fields, shape growth and output caps. Pinned
R-reference comparisons cover membership, PCA, ranking and enrichment across
thread/block allocations.

Initial [process measurements](../validation/correlation-scale/README.md) include
graph, PCA, ranking and enrichment on deterministic synthetic input.

Module algorithm revision 2 is included in scientific requests. Previous module
requests recompute while their original generations remain available. Allocation
changes preserve identity; reporting/pathway/score parameters change it. The CLI
seals and registers both new tables with the generation, and failed admission
preserves the previous published result.
