# Legacy inventory (WP4.7)

Status: **accepted 2026-11-18** — the owner needs no backward compatibility
(review/reports/DECISIONS.md). Rows are deleted one commit each; the
"Status" notes below track progress. Released versions: 0.3.0 (2026-10-31) and 0.3.1 (2026-11-05); the
default proposal is a **0.4 format epoch**: 0.4 reads what 0.3.1 and later
wrote; 0.3.1 stays available to export older projects.

The owner's standing answer to decision 1 ("are there pre-0.3.1 projects that
must keep opening?") is **no**. That answer supports dropping every row marked
"drop" below; each deletion still gets its own ADR and commit.

Line counts are Rust lines including module-local tests, measured at
`hardening/0.4`; "tests" are separate test files.

| Path | What it reads or converts | Produced by | Production / test lines | If removed, a user would | Proposal |
| --- | --- | --- | ---: | --- | --- |
| ~~`rnaa-core/src/generations/legacy/`~~ (deleted `1b266f8`-series) | sealed results that predate the producer-edge catalog; `storage generations import-lineage` | pre-0.3.0 development builds and early 0.3.0 projects | 2,042 / 266 (`legacy_lineage_integration`) | re-run the stage, or export with 0.3.1 first | drop |
| `rnaa-core/src/shared_store/legacy/` + `legacy_schema.sql` | shared stores created before the current catalog schema | 0.3.0 | 1,481 / 197 (`shared_legacy_import_integration`) | recreate the shared store (it is a cache) | drop |
| ~~`rnaa-stages/src/format_conversion*` + `rnaa/src/storage/format_migration*`~~ (deleted) | retained TSV-era numerical outputs converted to HDF5 (`storage migrate-formats`) | 0.3.0 TSV outputs | 2,908 / 1,356 (`format_migration`) | re-run normalisation/correlation on 0.4 | drop after one release that warns |
| ~~`rnaa/src/analysis/*/converted*`~~ (deleted) (matrix, adjustment, metadata, preparation, gene set) | analysis reading converted representations of retained TSV | follows from the row above | 2,267 / in module tests | as above | drop with the row above |
| `rnaa-core/src/generations/retained_views*` + `shared_store/retained.rs` | byte-preserving views onto retained results in the shared store | 0.3.1 and unreleased | 1,284 / 1,753 (`retained_views*`) | none if shared storage is kept; retained views are how sharing works | keep (decision 2: shared store single-user, no extensions) |
| ~~`generations/representations/` (all, incl. `readers/migration.rs`)~~ (deleted) | migration of retained representations between reader versions | unreleased | 335 / 504 | nothing released depends on it | drop (unreleased) |
| `rnaa-core/src/codec_scratch*` | recovery of scratch files left by interrupted codec writers of older builds | unreleased | 1,923 / in module tests | delete stray scratch by hand | simplify to a single startup sweep |
| ~~request revision projections (quant request revision 3 → 4)~~ (deleted) | reuse of results whose request was recorded by an older revision | 0.3.0, 0.3.1 | small, spread | recompute once | drop at the epoch |
| `rnaa-formats` HDF5 legacy readers (`hdf5_legacy_integration`) | kallisto-style abundance HDF5 without RNAA schema | 0.3.0 | small / 132 | re-quantify or import TSV | keep (cheap, user data) |
| ~~`vst.rds` and other R-era output kinds in `model.rs`/catalog~~ (deleted) | R-era artifact kinds recognised in old catalogs | pre-0.3.0 | small | none | drop |

Approximate removable production code if every "drop" row is accepted:
about 9,000 lines, plus about 3,000 test lines.

## Migration for users

Before upgrading, run `rnaa export --what all --format tsv` (and
`--what transcripts`) with 0.3.1 for any project whose results must be kept
without recomputation. 0.4 reports an explicit "created by an older RNAA;
re-run or export with 0.3.1" error for catalog content it no longer reads.

## Progress

- Deleted: legacy lineage import (`generations/legacy`, `storage generations import-lineage`).
- Kept for now: `shared_store/legacy` — besides importing 0.3.0 stores, its
  inventory is the only way to release a blob put on `legacy_hold` when bytes
  are found at a blob path without a catalog row (crash recovery). Removing it
  needs a replacement hold-resolution path first; the shared store stays a
  supported feature (decision 2).
- Deleted: `storage migrate-formats`, `rnaa-stages::format_conversion`, every
  converted-input read path (DE, correlation, gene selection, export), and the
  whole `rnaa-core::generations::representations` subsystem with its shared-store
  owner authority. SQL migrations 0024/0025 and shared schema 5 stay so existing
  catalogs open; their tables are inert, and a representation-authority owner row
  fails closed.
- Deleted: the quant request revision 3 → 4 projection, reading TSV-era quant
  payloads (`abundance.tsv` without `payload_format`) for analysis, and the
  R-era `VST_RDS` artifact kind.
- Remaining: `shared_store/legacy` (kept, see above); the `rnaa-formats` HDF5
  legacy readers (kept: cheap, user data).
