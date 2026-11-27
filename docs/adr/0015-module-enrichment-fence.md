# 0015. Share the module enrichment fence

Module planning, GMT and matrix reads, graph workers, PCA, ranking, pathway
testing, and table encoding use the correlation job's fence. The same fence
guards the numerical kernels shared with the correlation network. Calls into
FGSEA and the dense PCA eigensolver check cancellation at their boundaries.

The module phase stages all six tables and the manifest under its output
directory. It verifies current inputs and checks ownership before each
rename, installing the manifest last. The manifest records final table paths
and digests of their staged bytes. The CLI publishes the complete result
through its correlation generation transaction. Standalone callers get
atomic replacement of each file.

Rust callers pass `&Fence` to the checked module planning, validation and
execution APIs, `standardized_module_score_checked`, and correlation
`Prepared::new` and `Prepared::correlations_with`. Standalone callers can
supply `&Fence::never()` or use the existing convenience functions.
