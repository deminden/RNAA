# 0017. Fence analysis sample metadata

DE and correlation share the job's fence through sample table inspection,
biological sample grouping, model table projection, formula sizing, and
contrast validation. The DE producer proof and shared-result metadata
reconstruction use that same fence. Native design expansion and rank
estimation check cancellation at their boundaries.

Filtered and grouped samplesheets write within their admitted limits and
verify current ownership immediately before replacement. Cancellation after
staging preserves the existing table and removes the temporary file.

Rust callers pass `&Fence` to the checked `MetadataInputPlan`, `SamplePlan`,
and `DeProducerDescriptor` APIs, `CorrelationModelLimits::preflight`,
`deseq_request_with_plan_checked`, and `write_reused_metadata_checked`.
Standalone callers can pass `&Fence::never()`. Metadata ordering, encodings,
and scientific request identities retain their existing contracts.
