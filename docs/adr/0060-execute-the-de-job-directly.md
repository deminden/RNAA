# ADR 0060 Execute the DE job directly

`DeseqJob::run` fits the frozen request using the job's thread count. It
captures completed output receipts directly in the path-indexed collection
used by the common analysis manifest writer. An owned generation protects
those files before capture.

Rust callers replace `RustDeseq2Runner::deseq2` with `DeseqJob::run` and set
`DeseqJob::threads` explicitly. Use one thread for the former default. Data
receipts returned by a native fit use the published `ANALYSIS_OUTPUT` role.
Catalog roles still come from the typed output list.
