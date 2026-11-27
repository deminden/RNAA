# Use canonical catalog and module entry points

RNAA's workspace libraries remove alternate entry points used only by
fixtures. `Database::publish_resolved_cohort` now takes the callback used
to publish metadata in the same transaction. For a prepared metadata
publication, verify its sources and use `commit_catalog_preverified`.
Tests that simulate invalid retention receipts create them in their fixture
catalogs. Live workflows use the generation-aware retention path.

`Database::eligibility` and the batch readers continue to check the selected
decision. The removed history reader had no production callers. The
samplesheet renderer and row representation are private to storage. Rust
callers publish samplesheets through `PreparedPublication`.

`standardized_module_score` requires a `Fence` directly. Use `Fence::never()`
for calls that have no owning job. The numerical method and published formats
are the same. CLI users can keep their existing projects and commands.
