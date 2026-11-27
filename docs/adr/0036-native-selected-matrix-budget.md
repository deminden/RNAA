# ADR 0036 — Budget native gene selection for its actual format

`select_genes` requires an `.h5` destination. Rust callers that previously
requested a TSV destination should supply an `.h5` path. External TSV input
and the CLI's text exports remain supported.

The correlation CLI already writes its selected matrix in HDF5. Selection now
budgets output from the native writer's chunk and label bounds. Removing the
text writer removes the decimal expansion allowance from the disk reservation.
The consumed rows and scientific request stay identical.
