# Retire obsolete catalog writers

RNAA 0.3.1 projected the six run-level DE and correlation labels to
`QUANT_DONE` and recorded their original values in `legacy_run_analysis_states`.
The catalog still rejects old writers that try to assign those labels to runs.
RNAA 0.4 uses project-stage records for analysis progress and removes the six
Rust run states, their diagnostic reader, and the legacy receipt lines from
`rnaa status`. The immutable receipts are available in the catalog.

The retained-representation writers were development-only. New projects and
upgrades record the reserved migration IDs `0024` and `0025` without creating
their tables, column, or triggers. Previously installed development tables and
their guards stay in place. Shared-store hold recovery and its verification
continue to protect current and historical shared data.
