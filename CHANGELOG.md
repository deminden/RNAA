# Changelog

## Unreleased

## 0.5.0

- Differential expression algorithm version 11 uses rsdeseq2 0.8.0 and its
  Compatible fitting mode. Changes in GLM fallback can affect fitted
  statistics, VST and downstream correlation and module outputs. The
  synthetic and airway oracles use DESeq2 1.54.0.
  [Upstream release](https://github.com/deminden/rsdeseq2/releases/tag/v0.8.0) ·
  [Scientific validation](validation/scientific/README.md)
- The Cox–Reid determinant can exceed the numeric range in wide full-rank
  designs. The 101-coefficient qualification fixture still reproduces that
  limit in rsdeseq2 0.8.0. [Design diagnostics](docs/model-designs.md)
- Project catalogs use RNAP version 2. Archive downloads advance directly to
  `EXTRACT_PENDING`, FASTQ downloads advance to `VERIFIED`, and failed
  download verification records `DOWNLOAD_FAILED`. Quantified runs retain
  `QUANT_DONE` after input cleanup. Start a fresh project for version 2.
- Removed the unused standalone resource-pool recovery API and airway-only
  concordance command. [Current entry points](docs/adr/0063-remove-unused-recovery-and-concordance-entry-points.md)
- Status and quantification startup preserve failed download states and
  their diagnostics when the only evidence is an older input registration.
  Retry those downloads with `rnaa download`. [Download state ownership](docs/adr/0064-use-recorded-download-outcomes.md)
- Kallistors 0.6.4 shares hdf5-pure 0.48.0 with RNAA. Quantification
  continues to share one prepared index across compatible samples.
  [Index sharing](docs/quant-index-sharing.md)
- Fresh journaled HFS+ archive downloads can authenticate the installed
  file with one SHA-256 pass. The installed-file digest remains the fallback
  for resumed transfers and unavailable write proofs.
  [Archive verification](review/reports/WP1.md#qualify-journaled-hfs-archive-verification-in-the-download-cli)
- Preprocessing buffers compressed FASTQ output under its disk and memory
  reservations. The pinned 200-library workflow reduced median preprocessing
  and quantification time from 44.23 to 40.00 seconds against the 0.4.0
  archive. [Workflow measurements](review/reports/WP6.md#qualify-buffered-workflows-on-both-pinned-cohorts)

## 0.4.0

### Upgrade

- Start a fresh 0.4.0 project and rerun the stages you need. Project catalogs
  use the RNAP format at version 1, and shared stores use schema 6. Use the
  producing RNAA version to export older results before switching. Preserve
  the old catalog and payloads together. [Upgrade guide](docs/releasing.md#upgrade-from-an-earlier-release)
- Numerical stages and export use native HDF5. The retained TSV conversion
  and legacy ownership import commands were retired. Export current results
  to TSV, CSV, or AnnData as supported by the selected artifact.
  [Export guide](docs/export.md)
- QC eligibility requires a sealed preprocessing report. DE reports require
  the cohort QC record emitted by the current producer. Use the canonical CLI
  spellings shown in help. [QC evidence requirements](docs/adr/0055-require-current-qc-evidence.md)

### Scientific analyses

- Differential expression algorithm version 10 uses rsdeseq2 0.7.0. The
  150-gene replay saw changes at floating-point precision for one gene and
  identical adjusted p-values. Independent R fixtures cover real airway
  and GTEx counts, including outlier replacement in a 22-vs-30 comparison.
  [R-reference validation](validation/scientific/README.md)
- DE supports alternate contrasts, Wald fold-change thresholds,
  configurable independent filtering, likelihood-ratio tests and ashr
  shrinkage. Normalization emits cohort QC with sample correlations,
  PCA and diagnostics for potential confounding.
  [Model designs](docs/model-designs.md)
- Correlation uses mincorr 0.4.0 with Gaussian-rank, distance correlation,
  symmetric Chatterjee ξ, Pearson, Spearman, Kendall, bicor and hellcor.
  Pearson and Spearman edges support p-values and exact Benjamini–Hochberg
  adjustment over defined unordered pairs. Covariate adjustment uses
  portable residualization and design rank calculations.
  [Correlation methods](docs/correlation-resources.md)
- Correlation algorithm revision 14 makes constant expression rows exactly
  zero when the adjustment model spans the constant vector. Pairs involving
  those rows are excluded from edge output and multiple-testing adjustment.
  Rerun correlation to produce revision 14 results.
  [Correlation adjustment](docs/correlation-adjustment.md)
- Module analysis supports a configurable neighbour count, community
  resolution, eigengenes, over-representation and optional ranked
  enrichment. [Module analysis](docs/module-enrichment.md)
- Kallistors 0.6.3 shares hdf5-pure 0.48.0 with RNAA and indexes concatenated
  gzip references on one CPU. Paired fragment-length sampling is repeatable
  at a fixed effective mapping thread count. Reusing a paired result requires
  the same effective mapping thread count. Abundance and effective lengths
  can differ from 0.6.1. [Quantification resources](docs/quant-index-resources.md)

### Performance and operations

- Streaming preprocessing uses fasterp 0.4.0+rnaa.1. Quantification checks
  the bytes read while decoding FASTQ and reuses verified reference
  digests. The measured six-library counter gate sees one decode pass per
  FASTQ and zero private HDF5 copy bytes.
  [Performance evidence](review/reports/SUMMARY.md#headline-numbers-same-machine-apple-m5)
- Resource reservations cover the principal ingest, model, matrix and
  publication phases. Commands accept metrics flags for timings, I/O and
  typed failure conditions. Local catalog and pool files need a filesystem
  that supports locking and atomic renames. [Operations guide](docs/operations.md)
- Commands preserve user-owned `rnaa.toml`. CLI overrides apply to one
  invocation, and automatically resolved reference releases are recorded in
  `rnaa.lock.toml`. [Configuration precedence](docs/adr/0023-user-owned-configuration.md)
- Export records provenance and can validate current cohort membership,
  admission, design or reconstructed scientific requests. `rnaa report`
  writes one Markdown summary per export. [Export guide](docs/export.md)
- Current project generations and shared views use verified, immutable
  payloads. Cleanup and reuse preserve ownership across interrupted
  operations. [Shared store](docs/shared-storage.md)

## 0.3.1 — 2026-11-05

- Update `rsdeseq2` from 0.3.1 to 0.4.0, including upstream model and numerical
  corrections. Independent pinned R-reference tests remain the acceptance gate.
- Integrate `fasterp` GitHub main revision `dcca6ad25e238ecfb4c2372ae5d4c83b6cc68281`
  (upstream package version 0.2.1), preserving RNAA's bounded native API. RNAA
  continues to use its bounded native path; upstream's newer compatibility engine
  is available in the vendor library but is not silently substituted for it.
- Bump preprocessing request and processing identity to revision 4. Earlier
  preprocessing results cannot be mistaken for outputs from the updated engine.
  Reprocessing may require recoverable original inputs; retained historical
  results are preserved. Dependency lock changes also affect cache identities.
- Update direct registry dependencies and compatible lockfile selections; see the
  [dependency audit](validation/dependencies/2026-11-04-0.3.1.json).
- Add upstream compatibility and WebAssembly checks to CI, alongside independent
  scientific references and bounded processing regression tests.

## 0.3.0 — 2026-10-31

This release consolidated the development work since 0.2.1, including incompatible
catalog and CLI changes. See the gates in [the release guide](docs/releasing.md).

### Added

- Durable attempts, leases, cancellation and fenced publication of complete output
  generations, with recovery and retained producer history.
- Cohort membership, biological-sample pooling, typed designs, controlled metadata
  refresh, retained QC decisions and separate ingest/analysis progress.
- Content-addressed shared storage, dependency lineage and reversible cleanup of
  eligible inputs, generations and tracked unpublished work.
- Independent, pinned scientific fixtures for import, normalization, differential
  expression, five correlation methods, PCA and module enrichment.
- A common local resource pool for downloads, reference preparation, preprocessing
  and quantification, plus bounded input/index preflight and shared resident indexes.
  Correlation adjustment and network computation also reserve estimated resources;
  other analysis phases are not yet fully admitted.
- Operator guides, dependency audits, scale probes and source-bound check evidence.
- Native Ubuntu ARM64 qualification and a CI matrix covering Linux x86-64/ARM64,
  macOS ARM64 and the declared minimum Rust compiler.
- Candidate archive/source-install verification, automatic-resource smoke checks
  and refusal to package an executable with the wrong workspace version.

### Changed

- Doctor provides read-only catalog/configuration checks and a JSON report. The
  vendored S3 client is updated to 1.157.0. Its lockfile change alters the recorded
  dependency fingerprint, so previously cached references, preprocessing,
  quantification and analysis may need recomputation; retained history is preserved.
- `status --json` reports structured active-cohort progress, stage outcomes,
  reference selection, storage, generation heads and diagnostic errors. A stale
  cohort produces an explicit reason and null active progress.
- `export` writes TSV or CSV tables from verified sealed analysis generations,
  verifies the bytes actually consumed, and records provenance and output hashes
  with bounded, cancellable manifests and atomic no-replacement publication. Exported
  generations are frozen snapshots and are not revalidated against current settings.
- `survey` combines compatible frozen analysis and correlation generations with
  sample metadata summaries, provenance and checks on sample and gene identities.
- Interrupted tracked exports and surveys are reconciled on the next export or
  survey after the prior lease expires, preserving staging for inspection.
- Export and survey can optionally require current active-cohort membership;
  other scientific inputs and settings are not revalidated by this check.
- An additional admission check compares QC eligibility, quantified abundances
  and the selected reference without refreshing QC decisions.
- An optional design check reconstructs the recorded model from current used
  sample metadata; other scientific settings remain outside its scope.
- `--require-current` reconstructs supported current scientific requests and
  checks saved module options, pathway contents and selected external matrices;
  it fails closed when the relevant current inputs cannot be established.
- Correlation computes tiled outputs with bounded top-k state; module scores use
  standardized first principal components with deterministic signs. Gene selection
  and matrix adjustment process rows incrementally; adjustment and primary network
  output enforce their reserved byte limits, and network work checks cancellation
  between groups of tiles.
- Reference preparation consumes every gzip member, plans decoded input and graph
  shape before building, and keeps temporary work inside recoverable generations.
- Reference requests use algorithm revision 2. Older references may rebuild once;
  retained generations remain available. Resource-only changes preserve valid reuse.
- Large workflow files are split around ownership, input planning, publication,
  resource guards and recovery responsibilities.
- Direct registry dependencies use the audited stable releases. `mincorr` remains
  pinned to a Git revision; vendored `fasterp` retains documented RNAA patches.

### Upgrade notes

- Back up an idle project, including its SQLite catalog, configuration, generations
  and any shared store, before opening it with this release. Schema upgrades run
  when the catalog opens. Downgrading an upgraded catalog is not supported; restore
  the backup with its matching executable instead.
- All commands sharing a resource pool must use the same pool configuration.
  Analysis and some publication paths still fall outside this pool.
- Consult [FASTQ limits](docs/fastq-preparation.md) and
  [reference/resource limits](docs/resource-reservations.md) before large jobs.
- DESeq2 replacement is deferred. Production continues to use `rsdeseq2 0.3.1`;
  this release does not claim to fix the separately tracked engine issues.

### Known limits

SRA extraction is incomplete. Export and survey use frozen results; current-settings validation is optional
and limited to supported inputs. Cross-project
semantic result reuse, some cleanup/recovery classes, prompt cancellation inside
native computations and supported-host production qualification remain open.
The release inventory retains dependency licenses; mincorr licensing review is
deferred by user instruction. Production-scale qualification remains incomplete.
