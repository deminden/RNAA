# ADR 0020 — Exact all-pairs edge adjustment

Correlation algorithm revision 9 adjusts Pearson and Spearman p-values with
the Benjamini–Hochberg procedure over every defined unordered pair. The
histogram in revision 8 gave conservative upper bounds. Exact adjustment
uses the full rank of ties and includes pairs omitted by edge selection.

The edge table schema stays the same. Existing results retain their original
q-values, and the algorithm revision prevents their reuse for a new request.
Run `rnaa corr` again with the same inputs and options to obtain exact values.

The stage sorts up to 1,048,576 p-values in memory and uses bounded merges of
private temporary files for larger runs. Admission covers pair scratch and
the edge table. Dense output and methods without edge p-values keep their
existing calculation.

Rust callers can derive the new `CorrelationEstimate::pair_scratch_bytes`
field through `CorrelationLimits::preflight`.

The estimate now comes from the captured plan in
[ADR 0050](0050-execute-the-captured-correlation-plan.md).
The network reserves the fixed-width edge scratch described in
[ADR 0062](0062-budget-fixed-width-edge-scratch.md).
