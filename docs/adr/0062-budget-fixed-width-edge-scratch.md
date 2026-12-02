# ADR 0062 Budget fixed-width edge scratch

The correlation plan budgets the temporary edge table at 32 bytes per
possible emitted edge. The writer enforces that limit. The network disk
reservation adds the final HDF5 output and the all-pairs sort files.

Rust callers reserve `CorrelationEstimate::disk_bytes()` for the network
phase. `edge_scratch_bytes` identifies plans that write the temporary edge
table. `edge_tsv_bytes` describes the decoded edge output passed to
`EdgePlan::new`. The `edge_statistics_apply` function and
`EdgePlan::decoded_bytes` getter are retired.
