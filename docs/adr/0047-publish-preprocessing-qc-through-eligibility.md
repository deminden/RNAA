# Publish preprocessing QC through eligibility

`rnaa-storage` removes `Database::record_preprocess_qc` and
`Database::get_preprocess_qc`. Both methods were used only by tests. Writing
QC through `Database::record_eligibility` keeps the QC snapshot, decision,
and dependent stage changes in one transaction. Reports read the QC fields
they need through `Database::report_runs`.

Rust callers can assess a run with `eligibility::assess` and record the
result with `Database::record_eligibility`. CLI users can keep their existing
projects and use the same QC commands. The SQLite schema stays the same.
