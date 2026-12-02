# ADR 0030 — Fit the frozen DE request

`RustDeseq2Runner::deseq2` now consumes the same verified request that the
CLI uses to identify and publish the result. This removes the separate
runner path that rebuilt the model and accepted an independently supplied
formula, contrast list, and sample-sheet path.

Rust callers should capture a `MetadataInputPlan` and call
`deseq_request_with_plan_checked` before starting the fit. Pass the resulting
request and reference in `DeseqJob`. The runner checks sample membership
against the request and reconstructs the fitting engine's model frame from
the typed columns recorded in it. The CLI, request encoding, and published
model and table formats keep their existing contracts.

The current entry point is `DeseqJob::run`. See
[ADR 0060](0060-execute-the-de-job-directly.md).
