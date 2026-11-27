# 0007. Declare analysis output artifact kinds at production

Normalization, DE and correlation producers return `StageOutput` pairs of
`ArtifactKind` and `PathBuf`. The shared reuse paths use the same kinds for
copied data and declare the kinds of generated metadata. Publication uses
these roles directly for catalog registration. Scientific requests, manifest
schemas, published paths and catalog role names stay compatible.

Rust callers of `RustDeseq2Runner::deseq2`,
`BudgetedCorrelator::correlate`, `run_module_gsea`
and `annotate_correlation_with_plan_checked` receive typed pairs. Construct a
correlator with `BudgetedCorrelator::new(limits)` and pass a `CorrelationSpec`
and the owning fence to `correlate`. Use
`outputs.into_iter().map(|(_, path)| path)` when a caller only needs paths.

The correlation entry point moved to the captured plan in
[ADR 0050](0050-execute-the-captured-correlation-plan.md).
