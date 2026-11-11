# Correlation model expansion limits

A short formula can expand into many terms and columns before the native engine
can check rank. Correlation model preparation now checks a conservative expansion
estimate before invoking that builder. Fresh CLI request construction uses
`corr.max_memory_mb` as the estimate's byte allowance (MiB).

The guard checks formula source size (at most 64 KiB) and parenthesis nesting
(at most 64) before metadata preparation in the budgeted residualization API.
Quoted strings and backtick names do not contribute parenthesis depth. Structural
inspection counts terms and potential columns without materializing their products
or combinations. Checked arithmetic rejects overflow and growth beyond the budget.

The bound covers additive/subtracted terms, interactions, nesting, formula powers,
intercept changes, dot and supported numeric/factor transforms in the pinned
engine. Dot includes formula-derived frame columns, including transforms appearing
later in the source. Polynomial column counts respect the engine's supported
degree range. The native transform frame is included even when subtractions remove
its columns from the final model. Subtractions, duplicate terms, redundant coding and possible factor
levels are deliberately overcounted rather than simplified.

The resulting estimate includes decoded metadata/frame allowance, numerical design
and decomposition workspace, term strings and coefficient names. It counts encoded
metadata with a checked writer rather than allocating an encoded JSON document.
These are cooperative estimates, not allocator or process-RSS limits. Conservative
bounds may reject a model whose actual construction would fit: simplify redundant
expressions or raise `corr.max_memory_mb`. The fixed source/depth limits require
simplifying the source rather than raising the memory allowance.

The guard does not interpret the scientific model in place of the engine. Accepted
source is passed unchanged to the same native constructor, rank checks and
residualizer. There is no alternate fit or fallback. Scientific identities and
valid model/provenance encodings are unchanged. Operational limit changes preserve
reuse when the request can still be validated within its allowance; retained
generations are not rewritten when a new validation limit refuses a request.

Library callers can use `CorrelationModelLimits::preflight` to inspect a frozen
metadata frame and `PreparedDesign::correlation` or
`prepare_residualization_budgeted` to supply their allowance. Existing correlation
convenience constructors use a 1 GiB expansion allowance and the same source/depth
contract. Differential-expression model preparation does not use this guard;
the DE engine, parameters and numerical behavior are unchanged.

Tests compare predicted column bounds with both actual native standard and expanded
models for fixed cases and generated operator combinations, including transforms
with dot, quoted arguments, interactions and powers. They reject exponential
request construction, oversized/deep sources, arithmetic overflow and insufficient
allowances, exercise cancellation of inspection, and compare accepted correlation
model values with the unchanged DE constructor. Independent scientific reference
fixtures remain the numerical acceptance gate.
Malformed adjacent calls and quoted operator fragments are also exercised so
resource inspection returns a result/error rather than panicking on invalid syntax.

This is a prerequisite for complete admission of early request/model preparation,
not completion of that milestone. Raw sample-sheet/header decoding and producer
metadata preparation still need their own shared claims and consumed-shape guards.
The new guard runs after the frozen metadata frame exists; it does not bound that
earlier input allocation. Native construction and SVD still have coarse
cancellation boundaries. Larger-design memory qualification and reservation
lifetimes remain open in the [roadmap](improvement-roadmap.md).
