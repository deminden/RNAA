# ADR 0026 — Storage crate boundary

`rnaa-storage` owns the project catalog, schema migrations, generation
publication, shared store, leases and resource reservations. These operations
share transactions and project paths. The database implementation is private
to the crate. The CLI uses `Database::inspect_catalog` for its read-only
diagnostics. Tests can still open SQLite directly to set up crash and recovery
fixtures.

Rust callers use `rnaa_storage` for project storage APIs previously under
`rnaa_core`. The analysis sample plan is at `rnaa_stages::sample_plan`, and
the correlation workflow trait is at `rnaa_stages::corr::Correlator`.
`rnaa-analysis` uses in-memory inputs and has only `rnaa-runtime` as an
RNAA dependency.

The workspace lockfile digest changes with the package move, so scientific
requests that include it get new identifiers. Existing catalogs still use
the same SQL migrations and on-disk manifests.
