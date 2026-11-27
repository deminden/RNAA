# Correlation annotation sidecars

Correlation adds gene symbols and biotypes to `edges_topk.tsv`,
`edges_threshold.tsv`, `modules_top_genes.tsv` and `module_t_values.tsv` when
the selected reference supplies gene annotation. Dense-only output does not
load an unused annotation map. These sidecars preserve row order and the original
numeric text; they do not rerun or change the scientific computation.

The annotation map retains only normalized gene IDs, symbols and biotypes. The
first annotation for a normalized ID wins, and missing IDs produce empty symbol
and biotype fields. TSV quoting preserves tabs, newlines and quotes in strings.
Module sidecars insert `gene_symbol` and `gene_biotype` after `gene`; edge sidecars
have the six gene columns followed by every remaining edge column. Pearson,
Spearman, and Gaussian-rank output includes `p_value` and `q_value` after `r`.

## Resource and input guarantees

After healthy result reuse and network/module computation, the CLI reserves one
CPU and 64 MiB for inspection. Fixed-size buffers scan the selected tables and
annotation without retaining whole records or identifiers. The plan records
SHA-256 input witnesses, row/column counts and decoded record/identifier bounds.

A separate `corr.annotate` reservation covers one CPU, estimated annotation-map
and parser memory, and future writes for all selected sidecars. Its memory estimate
includes a 64 MiB baseline, source string bytes, per-row map overhead, the largest
decoded record and column-buffer overhead. Its output allowance accounts for
every source row, the largest annotation fields, TSV quoting and headers.
This phase uses `[resources]`; the network's `corr.max_output_mb` promise covers
its primary table, rather than the combined annotated outputs.

Capacity waits retain the small plan and existing request snapshots, without a
decoded annotation map, table inventory or earlier CPU claim. Allocating parsers
receive bytes only after the admitted record, ID and dimension bounds pass.
Every consumed source must match its planned bytes, even when a rewrite preserves
the original length and shape. The map is loaded once and sidecars stream one
record at a time, borrowing annotation strings rather than cloning them per edge.

All sidecars share one enforced future-write allowance. Each file is staged and
atomically renamed only after source verification, successful output flushing and
a cancellation check. Failures before rename preserve an existing destination. Duplicate
destinations and outputs that would replace an input are rejected during planning.
Earlier completed sidecars can remain in an unpublished generation after a later
failure; only the existing complete-generation transaction selects a result.

The owned-job check runs within bounded hashing/reads and writes, and periodically
during row processing, including inside long quoted output fields. Failure or
cancellation releases the claim and preserves the previously selected correlation
generation. Resource changes preserve healthy current/historical reuse, which
does not open the pool.

## Scope and verification

These are cooperative estimates, not OS allocation ceilings. Larger annotation
collections and combined-workflow RSS/throughput still need qualification.
Earlier request/design construction remains outside complete shared admission.
[Adjustment](correlation-adjustment.md), including its model-design output,
[gene selection](correlation-selection.md) and final correlation sealing/catalog work use
their own [publication reservation](correlation-resources.md).
The annotation claim ends after sidecars and their source checks complete.

Direct library callers can build a `CorrelationAnnotationPlan` with
`preflight_correlation_annotations_checked`, reserve its memory and disk requests,
and retain their claim through `annotate_correlation_with_plan_checked`.
The library APIs do not open a pool automatically. Callers must use an unpublished
output area and manage publication of the complete multi-file result themselves.

Tests cover first-match annotations, missing IDs, original numeric text, quoted
and wide records, header-only tables, bounded shape growth, changed source bytes,
output refusal, aliases and cancellation during a large field. Native CLI tests
exercise capacity waits without CPU claims, cancellation, changed annotation while
waiting, impossible execution budgets, reservation release and healthy reuse with
an unavailable pool.
