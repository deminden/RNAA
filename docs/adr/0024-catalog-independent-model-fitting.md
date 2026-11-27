# ADR 0024 — Catalog-independent model fitting

`rnaa-analysis` owns the metadata schema, contrast definitions, model
construction and expansion bounds, DESeq2 fitting, and result policies.
These functions take in-memory input and use the pinned DESeq2 engine.
`rnaa-stages` continues to read project inputs, apply admission and
cancellation checks, and publish outputs.

Existing metadata, contrast and model types are re-exported at their former
crate paths. Rust callers now construct correlation model limits with
`CorrelationModelLimits::from_mebibytes(config.corr.max_memory_mb)`.
The CLI and versioned model and request encodings retain their existing
configuration fields and serialized values.
