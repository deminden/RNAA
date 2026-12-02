# Legacy inventory (WP4.7)

The owner accepted the 0.4 format break on 2026-11-18. RNAA 0.3.0 was released
on 2026-10-31 and 0.3.1 on 2026-11-05. Earlier projects require their producing
versions for export. The current project catalog cutoff is recorded in
[ADR 0038](0038-initialize-the-current-project-catalog.md).

Line counts are Rust lines including module-local tests, measured at
`hardening/0.4`; "tests" are separate test files.

| Path | What it reads or converts | Produced by | Production / test lines | If removed, a user would | Proposal |
| --- | --- | --- | ---: | --- | --- |
| ~~`rnaa-core/src/generations/legacy/`~~ (deleted `1b266f8`-series) | sealed results that predate the producer-edge catalog; `storage generations import-lineage` | pre-0.3.0 development builds and early 0.3.0 projects | 2,042 / 266 (`legacy_lineage_integration`) | re-run the stage, or export with 0.3.1 first | drop |
| ~~`rnaa-storage/src/shared_store/legacy/`~~ and ~~`legacy_receipt.rs`~~ | imports ownership from an inventory and verifies the resulting receipts | shared-store schema 2, shipped in 0.3.1 | 1,481 / 197 at the inventory baseline | archive the old store and use current publication for new results | retire receipt interpretation and preserve the old catalog |
| ~~`rnaa-stages/src/format_conversion*` + `rnaa/src/storage/format_migration*`~~ (deleted) | retained TSV-era numerical outputs converted to HDF5 (`storage migrate-formats`) | 0.3.0 TSV outputs | 2,908 / 1,356 (`format_migration`) | re-run normalisation/correlation on 0.4 | drop after one release that warns |
| ~~`rnaa/src/analysis/*/converted*`~~ (deleted) (matrix, adjustment, metadata, preparation, gene set) | analysis reading converted representations of retained TSV | follows from the row above | 2,267 / in module tests | as above | drop with the row above |
| `rnaa-core/src/generations/retained_views*` + `shared_store/retained.rs` | byte-preserving views onto retained results in the shared store | 0.3.1 and unreleased | 1,284 / 1,753 (`retained_views*`) | none if shared storage is kept; retained views are how sharing works | keep (decision 2: shared store single-user, no extensions) |
| ~~`generations/representations/` (all, incl. `readers/migration.rs`)~~ (deleted) | migration of retained representations between reader versions | unreleased | 335 / 504 | nothing released depends on it | drop (unreleased) |
| ~~`rnaa-storage/src/codec_scratch*`~~ | recovery and classification for scratch from retired conversion writers | unreleased | 1,923 / in module tests at inventory baseline | inspect the files with ordinary storage reporting | retired |
| ~~`rnaa-storage/src/db/run_progress.rs` and legacy status rows~~ | diagnostic access to archived per-run DE and correlation labels | `0021_run_progress` in 0.3.1 | 24 Rust lines for the reader, plus status output and compatibility branches | inspect `legacy_run_analysis_states` in the catalog | drop runtime support and preserve receipts |
| ~~`Database::backfill_run_metadata` and the catalog-open probe~~ | rebuilds normalized run metadata from JSON for older development catalogs | predates 0.3.0, whose run writer updated both forms in one transaction | 118 Rust lines including the removed repair test and startup calls | use the earlier release to recover an incomplete older catalog, or resolve the study again | drop |
| ~~Run registration writes of separate URL, checksum and byte-count arrays~~ | duplicates the structured download records used by all supported readers | original catalog schema | three array builds and JSON encodes per run | read `remote_files_json` for catalog inspection | removed from the current catalog |
| ~~Run registration and fallback reads using `runs.metadata_json`~~ | duplicates metadata already saved in `run_metadata` | 0.3.0 and 0.3.1 | JSON encode and decode per run, plus a raw row adapter | query `run_metadata` for catalog inspection and resolve old JSON-only runs again | drop duplicate metadata |
| ~~MD5-only local input cleanup registration~~ | re-derived SHA-256 from a catalog input registered with MD5 | fallback for MD5-only catalog rows | 18 Rust lines in cleanup preparation and receipt validation | re-register the verified input with SHA-256 before cleanup | dropped. Download and reference acquisition still check publisher MD5 where supplied |
| ~~Project `shared_blobs` and `shared_blob_refs` writers~~ | duplicate project artifact links and store-wide ownership records | projects created before this change | registration hooks and SQL writes for each shared artifact | query artifact links or retained associations for project inspection | retired in [ADR 0045](0045-retire-the-project-blob-mirror.md) |
| ~~request revision projections (quant request revision 3 → 4)~~ (deleted) | reuse of results whose request was recorded by an older revision | 0.3.0, 0.3.1 | small, spread | recompute once | drop at the epoch |
| ~~Unsealed native count-directory reconciliation~~ | reused a manifest read directly from a count directory without a selected generation witness | direct or interrupted development output | unverified manifest reader and an extra decode on current uses | rerun quantification to publish a sealed count generation | drop |
| ~~Unsealed preprocessing-directory reconciliation~~ | reused a local preprocessing manifest and registered its files without sealed ownership | standalone or pre-generation preprocessing output | standalone cache reader and duplicate CLI adoption path | rerun preprocessing to publish a sealed generation | drop |
| ~~Sealed download reuse with incomplete HTTP receipts~~ | rehashed the publisher MD5 to recover a missing or mismatched transfer receipt | earlier development downloads | fallback and a separate receipt decoder | select a generation with a complete receipt or acquire the source again | dropped |
| ~~Download-state inference from artifact registrations~~ | promoted runs when status or quantification startup found a registered FASTQ or SRA file | fallback carried into the version 2 catalog | removed with its dedicated regression fixture | retry using `rnaa download` | [dropped](0064-use-recorded-download-outcomes.md) |
| ~~Standalone SRA extraction adapter and example mode~~ | decoded an archive outside the project catalog with separate phase reservations | earlier adapter qualification builds | 289 Rust lines removed including test consolidation | use the project-backed CLI or owned qualification example | drop |
| ~~Unowned native quantification and index loading~~ | produced counts without an attempt, a bound request or resource reservations | earlier index-scale probe and unit fixtures | 63 Rust lines removed including probe and test migration | use the admitted CLI path or updated index-scale probe | drop |
| `rnaa-formats` canonical HDF5 reader fixtures (`hdf5_legacy_integration`) | RNAA schema-1 files written by the pinned HDF5 0.47 producer | earlier native HDF5 producers | 0 compatibility branches / 132 test lines | preserve the current reader across HDF5 library updates | keep the independent fixtures |
| ~~`vst.rds` and other R-era output kinds in `model.rs`/catalog~~ (deleted) | R-era artifact kinds recognised in old catalogs | pre-0.3.0 | small | none | drop |
| ~~`KALLISTO_DIR`, `ABUNDANCE_TSV`, and `TRASH` catalog kinds~~ | old quantification and cleanup registrations | earlier project catalogs | small | export native counts from the producing release or rerun quantification | removed. External TSV abundance still uses an explicit import declaration |

Approximate removable production code if every "drop" row is accepted:
about 9,000 lines, plus about 3,000 test lines.

## Migration for users

Open an earlier catalog with its producing version. For results that must be
kept without recomputation, export them with that version using
`rnaa export --what all --format tsv` and `--what transcripts`. Use a fresh
project to rerun the workflow. RNAA 0.4.0 uses `RNAP` catalog version 1 and
shared-store schema 6. The development branch uses catalog version 2.
[Project catalog cutoff](0038-initialize-the-current-project-catalog.md)
[Shared catalog cutoff](0039-initialize-the-current-shared-catalog.md)

Retained project generations need a
native version-1 lineage seal. Earlier lineage imports did not change the
original seal, so their payloads need exporting with the earlier release or
recomputation in a current project. Refusal preserves the older catalog and
its payloads.

## Progress

- Deleted: legacy lineage import (`generations/legacy`, `storage generations import-lineage`).
- New catalogs omit both tables used by the retired lineage importer.
  Unpublished cleanup protects current registered paths and unresolved
  retained-input receipts.
- Retired: `storage import-legacy`, its catalog writer, and the verifier of
  imported receipts. Schema 6 registers native owners during publication.
  Earlier catalogs retain their import receipts. [Shared catalog cutoff](0039-initialize-the-current-shared-catalog.md)
- The pre-0021 writable run-progress upgrade and its temporary job lock are
  gone. The catalog preserves immutable run-progress receipts and rejects old
  writer labels. [ADR 0029](0029-retire-obsolete-catalog-writers.md)
- Recovery of running states from before migration `0007_jobs` is retired.
  Recovery uses a recorded attempt and expired lease, and checks writer
  exclusion before changing state. Use the matching older release to recover
  an older catalog before upgrading.
- Deleted: `storage migrate-formats`, `rnaa-stages::format_conversion`, every
  converted-input read path (DE, correlation, gene selection, export), and the
  whole `rnaa-core::generations::representations` subsystem with its shared-store
  owner authority. Project catalogs reserve migration IDs `0024` and `0025`
  without creating the retired schema objects. Shared schema 6 omits the
  retired ownership type and refuses the earlier schema before writing.
- Deleted: the quant request revision 3 → 4 projection, reading TSV-era quant
  payloads (`abundance.tsv` without `payload_format`) for analysis, and the
  R-era `VST_RDS` artifact kind.
- Typed DE and correlation request readers require explicit input and output
  contract versions. Omitted versions no longer decode as zero. Current
  requests keep the same serialized fields and digests.
- Numerical export uses native HDF5 and rejects TSV-era numerical payloads.
  Shared correlation reuse requires typed selected-matrix ownership.
- Preprocessing reuse selects a sealed generation through the catalog. The
  native engine requires a fresh destination, and the CLI leaves files in an
  unsealed standalone directory in place while publishing a new generation.
- Sealed output selection retires artifact registrations from the previous
  selected generation. The registry no longer scans old output directories
  or guesses registrations from manifest filenames. A first download can
  still supersede raw FASTQ and SRA registrations for that run.
- Retired the codec scratch writer, maintenance commands, startup recovery,
  and dedicated input checks. Existing scratch remains visible as unindexed
  storage. [ADR 0027](0027-retire-codec-scratch-recovery.md)
- Explicitly declared external abundance TSV remains a supported analysis input.
- The single-choice resolver, download, quantification, and transform settings
  are retired. ENA, reqwest, kallistors, and VST remain the fixed implementations.
  Current scientific requests and manifests still record their applicable engine
  and transform identities. [Configuration](../operations.md#configuration)
- Retired QC admission from standalone preprocessing reports, the report
  fallback for DE results without cohort QC, and hidden CLI aliases.
  [ADR 0055](0055-require-current-qc-evidence.md)
- Removed the unused `NEW` run state and the implicit lineage version for
  old seals. Project creation omits unused directories from retired writers.
  [ADR 0056](0056-require-current-run-states-and-lineage.md)
- Local and shared analysis reuse require matching request records and input
  witnesses. Shared reuse no longer accepts a differently ordered request.
  [ADR 0057](0057-require-exact-analysis-reuse-evidence.md)
- The external abundance reader requires the physical length column already
  required by declarations. Directory aliases resolve to the same declared
  run. [ADR 0058](0058-bind-external-counts-to-the-run-directory.md)
- Native quantification requests require an explicit `payload_format`.
  The CLI uses the engine identities in `rnaa-storage` directly. Analysis
  callers use the design and probability types and functions in
  `rnaa-analysis` directly.
- Sparse edge annotation uses the native HDF5 input and output. TSV and CSV
  remain export formats. Module annotations still use TSV because the
  current module producer writes TSV.
- Module configuration requires an explicit `corr.modules.neighbors` value
  when the table is present. The CLI sets it when enabling module analysis.
- Project reports open sealed DE result and size-factor tables as native
  HDF5. Reports from portable exports still read TSV and CSV.
