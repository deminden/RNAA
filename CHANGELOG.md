# Changelog

## Unreleased

- `refs.ensembl = "latest"` is pinned to the release it first resolves to, in
  a new machine-owned `rnaa.lock.toml`; a later different resolution stops with
  a message instead of silently changing the annotation.

- `rnaa corr` states the nuisance model it removes (`corr.model`, default
  `~ batch + condition`, which also removes the condition effect); the setting
  is documented as separate from `deseq2.design`.

- Removed `rnaa storage generations import-lineage` (no backward
  compatibility with projects from before 0.3.1; owner decision).

- Removed `rnaa storage migrate-formats` and all reading of converted
  representations of retained TSV-era outputs. Re-run the stage, or export
  with 0.3.1 before upgrading.

- TSV-era quantification payloads and requests recorded by quant request
  revision 3 are no longer reused or read; such runs are re-quantified. The
  R-era `VST_RDS` artifact kind is gone.

- `corr.block_rows` now defaults to 256 (was 64): top-k correlation is about
  20% faster with the blocked-product tiles.

- The DE stage reserves memory and disk calibrated against measured runs
  (about four times the peak instead of up to 29 times); a 200-sample,
  200,000-transcript cohort now fits a 32 GB machine.

- Reference index builds reserve memory and index disk calibrated against
  measured kallistors builds: a 93 MB transcriptome now reserves 6 GB instead
  of 54 GB, so ordinary transcriptomes fit the default resource pool.

- `rnaa export --format h5ad` writes counts, normalized or vst matrices as
  AnnData files (samples x genes, gene symbols and biotypes in `var`).
  Reader snippets for Python and R are in `docs/snippets/`.

- Add opt-in module detection by deterministic Louvain communities of the
  shared-nearest-neighbour graph (`--module-communities <RESOLUTION>`,
  `corr.modules.community_resolution`). Default modules are unchanged.

- Add `rnaa report`, a single Markdown summary of an export (samples, size
  factors, sample PCA, contrasts with significant-gene counts, correlation edges,
  modules and top enrichments).

- Add `module_ora.tsv`, a hypergeometric over-representation test of module
  membership against the nonconstant gene universe with Benjamini–Hochberg over
  every module-by-pathway test, as the primary module enrichment table (module
  algorithm revision 3). `module_fgsea.tsv` gains `padj_global` (BH over all
  modules and pathways); its p-values are documented as descriptive.

- Add `p_value` and `q_value` columns to Pearson and Spearman edge tables
  (correlation algorithm revision 8). P-values use the t distribution with
  `n - 2` degrees of freedom, or the partial-correlation degrees of freedom after
  residualisation; q-values are Benjamini–Hochberg over every evaluated pair, not
  only the written edges (a conservative histogram bound; see
  docs/correlation-resources.md). Module `t_value` uses the same degrees of
  freedom, so residualised module rankings and enrichment change. Edge
  annotation sidecars carry the new columns. Coefficients are unchanged.

- Qualify input sharing and retained migration with optimized macOS/Linux ARM64
  executables. Compare exact private/shared requests and read/HDF5 bytes; check
  every real single/paired SRA sequence and quality against pinned ENA reads.
  Exercise one-CPU trimming/count publication, actual download SIGKILL with a
  lawful lease retry, and exact owner release after verified input purge.
  Separately migrate raw/trimmed FASTQ from authentic published 0.3.1 projects and
  current-producer real SRA archive/extracted/trimmed files, preserving scientific
  records and seals. Include rerunnable helpers and a path-free
  [qualification record](validation/retained-views/input-views.md).

- Preserve destination-change context and the underlying filesystem error when a
  conversion directory or alias disappears during replacement. Refuse the missing
  path and its replacement before writing, with a deterministic regression check.

- Publish fresh downloaded FASTQ/SRA, extracted FASTQ and trimmed FASTQ through
  the shared payload publisher used by references. Keep independent read-only
  inodes and per-path owners, leave manifests/QC reports private, and preserve
  scientific keys, numerical outputs and QC rejection/bypass behavior. End
  producer work before final capacity/blob waits, retain measured zero-CPU
  control and admit source reinspection with final work to support one-CPU
  consumers. Keep all blob guards through atomic registration; verify individual
  purge ownership with unchanged count-backed evidence. Split publication and
  retention tests by responsibility. Complete source-independent authority,
  larger-workload and power-loss qualification remain open; the small optimized
  native/historical input-view scope is recorded separately above.

- Extend retained-view migration to registered downloaded FASTQ/SRA, extracted
  FASTQ and trimmed FASTQ. Preserve original roles, bytes, requests and seals;
  leave manifests, reports and unregistered files private. Report retained/purged
  inputs explicitly, preserve owners through trash/restore, and release individual
  owners only against verified count-backed purge receipts and filesystem absence.
  Keep nested ownership readers on one read-only snapshot. Source-independent
  authority/pruning and full scale/power-loss qualification remain open.

- Publish fresh reference FASTA/GTF/index/mapping/annotation payloads as verified
  read-only independent-inode shared views, with complete final publication
  admission and separate owners. Release native work before capacity/blob waits,
  retain bounded zero-CPU control and revalidate after readmission. Acquire all
  blob exclusions before any copy or replacement. Extend explicit retained-view
  migration to the same five typed reference roles while preserving original
  seals, requests, registries and unsupported metadata. Healthy reference reuse
  still precedes pool/store access; source-independent authority and pruning remain open.

- Update to stable `rusqlite 0.43.0` and `rand 0.10.4`, and refresh compatible
  `brotli 9.1.3`, `brotli-decompressor 6.3.2` and `voracious_radix_sort 1.2.1`
  dependencies. Preserve the published
  `rsdeseq2 0.5.0` and bounded `fasterp 0.3.0` integration; no vendored engine
  refactoring accompanies these manifest/lockfile updates.

- Record durable ownership of temporary retained-conversion HDF5 output before
  its first header byte. Add `storage scratch` preview, reversible trash/restore
  and explicit expired purge with live-writer exclusion, exact inode/checksum
  checks and recoverable filesystem intents. Preserve unknown or altered data;
  restored scratch never becomes a scientific result. Admit cleanup/report work,
  retain only a thin zero-CPU frame through capacity waits and revalidate afterward.
  Account live scratch and metadata separately from diagnostic trash. Original
  scientific files, requests, seals, engines and vendored sources stay unchanged.

- Read verified local/shared converted abundances in normal normalization and DE,
  preserving original run identities, numerical import rules and scientific keys.
  Admit all source views, decoder/private copies, pooling and native work together;
  rebuild plans after waits and retain bounded control admission through retries.
  Refuse disappeared/replaced mandatory conversions in matrix and abundance
  readers, with one cumulative capacity/blob deadline. Authenticate consumed
  transcript mappings and check cancellation within long records.
  Keep compatible legacy TSV data readable for analysis/current-result export
  with its original provenance; quantifier cache reuse still requires the current
  producer contract. Qualify 15 native calculations per macOS/Linux ARM64 platform
  on independent actual published-0.3.1 projects: exact original/local/shared
  science keys and HDF bytes across import modes, DE and pooling, preserved old
  scientific records and payloads, repeat reuse and strict export.
  See the [qualification record](validation/retained-views/abundance-input-qualification.json).

- Read verified converted matrices during correlation header/model preparation
  and gene selection, including annotated inputs and extensionless shared HDF5.
  Preserve original scientific identities, model contracts, selection ranking and
  explicit annotation precedence. Reuse bounded query-only ownership-check
  sessions while reading current cancellation, owner and lease state on every
  callback; release phase-local sessions before readmission. Rebuild bounded plans and reacquire read
  authority after capacity/blob waits; share one cumulative wait budget and keep
  returned models/cohort metadata admitted for their lifetime. Preserve early
  healthy-cache reuse before opening the compute pool and recheck interpreted
  header metadata before fitting. Cover actual command routing, all selection
  policies, exact original/converted output parity, cancellation and late changes.
  Qualify sixteen fresh correlations per macOS/Linux ARM64 platform on authentic
  published-0.3.1 history: exact selected/adjusted HDF5 and model parity, all three
  converted preparation/selection phases authenticated, all-gene converted
  adjustment verified separately, and original data preserved.
  Other scientific consumers and source-independent authority remain open.

- Consume verified local/shared converted matrices during normal correlation
  adjustment. Keep original scientific input identities and exact values, read
  extensionless HDF5 through genuine authority, and record conversion provenance
  separately. Admit decoder, frozen model, private copy and output together;
  release full claims before capacity/blob waits and revalidate before execution.
  Reject damaged required conversions instead of silently reading the original.
  Qualify six fresh correlations per macOS/Linux ARM64 platform on authentic
  published-0.3.1 history, with exact matrix/model parity and original data preserved.
  Other scientific input phases and source-independent authority remain open.

- Isolate the unpublished-trash restore test from parallel fork/exec lock
  inheritance, keeping its immediate restoration and original data checks intact.

- Add `storage migrate-formats` with read-only preview, exact generation filters,
  local apply and optional separate shared publication. Preserve original science
  and metadata; upgrade only known operational catalogs under exclusive authority.
  Verify parsed original values before reusing existing HDF5, retain exact operation
  identities on repeat runs, fence competing publication and preserve incompatible
  pending encoders. Admit report/codec/copy phases and release full work before waits.
  Report unsupported files and partial failures; support cooperative signal cancellation.
  Bind destinations to captured filesystem identities across waits, validate created
  files before writing and preserve substituted staging directories. Read only
  operational settings, retain saved pool policy when TOML is missing, and diagnose
  incompatible pending encoders in preview before attempting conversion.
  Create private staging directories and secure authenticated output descriptors
  before header bytes; reject broadened staging permissions during IO.
  Qualify native conversion, partial-write recovery, sharing and exports on
  macOS/Linux ARM64 with original scientific bytes and attribution unchanged;
  see the [qualification record](validation/retained-views/format-migration-qualification.json).

- Read committed local and shared conversions in sealed exports and surveys.
  Preserve original logical filenames, roles, checksums and annotation layouts;
  record separate conversion provenance and verify canonical values before writing.
  Keep genuine read pins through decoding, reject damaged required authority, and
  release full work before contended blob waits. Admit decoder/private-copy/output
  footprints and revalidate selected representations after capacity waits. Use an
  admitted query-only connection during writing while checking current job ownership,
  lease and cancellation on every callback; release it before blob waits. The
  remaining scientific reader routing and source-independent
  complete authority remain open.

- Add admitted library sharing for durable converted numerical representations.
  Separate project sharing intents and explicitly typed global owners preserve
  original scientific authority. Resume owned copies after interruption, release
  project exclusion and CPU before blob waits, and retain ownership through verified
  retirement/purge. Reject substituted local files and unsupported catalogs before
  journal changes. Remaining scientific reader routing and source-independent
  complete scientific authority remain open.

- Make shared blob copies recoverable across process death. Persist staging
  identities from created files before payload writes, check opened files before
  modification and recheck identity after hashing. Resume authenticated prefixes
  on the same inode, install without overwriting files, and retain unfinished or
  unknown copies during collection. Account for pending copy bytes without treating
  accounting labels as deletion authority. Converted representations use the
  separate sharing protocol above; remaining CLI/reader integration stays open.

- Add durable local retained-format publication to the library in project schema
  24. Authenticate original generation/producer/request evidence, keep original
  scientific bytes and identities unchanged, and record separate conversion/build
  provenance. Reserve complete codec/copy/metadata capacity, resume only known
  authenticated prefixes, preserve unexpected evidence and install read-only
  independent output without overwriting files. Pending intents protect source
  ancestry; completed representations retire/restore/purge with verified catalog
  snapshots. Test real HDF5 re-opening and six killed-process handoffs. CLI format
  migration, automatic reader selection, global representation views and complete
  source-independent authority remain open.

- Refresh both maintained dependency lockfiles to `cc 1.11.2`, `mio 1.2.5`
  and `bumpalo 3.20.4`. Keep the published
  `rsdeseq2 0.5.0` integration and current stable direct crate requirements.

- Fix intermittent count publication failures when sibling workers change the
  project catalog during resource admission. Replan capacity without discarding
  healthy workers; retain exact output and configuration checks, release claims
  before further waits, and cover concurrent growth and same-size configuration
  changes with regression checks.

- Add library groundwork for retained TSV-to-HDF5 conversion: authenticate original
  bytes before decoding, plan bounded phases, preserve exact parsed values/validity
  and labels, and independently verify private HDF5 staging. Record a distinct
  conversion receipt and keep originals unchanged. Publication, CLI selection and
  retained-generation ownership/recovery remain open. Report permanently purged
  generations accurately instead of suggesting they can be restored.

- Add explicit preview/apply migration of current and retained sealed numerical
  files into verified read-only shared views. Preserve original numerical bytes,
  formats, scientific registries, seals, lineage and heads; record operational
  associations separately in project schema 23. Keep per-file global owners,
  original private permissions and independent inodes. Reserve full fallback and
  metadata capacity, reject changed plans after waits, resume interrupted handoffs
  and preserve ambiguous or corrupted evidence. Repeated apply keeps intact views.
  Existing verified retirement/restore/purge governs historical ownership.
  Retained format conversion and complete source-independent result authority
  remain open.

- Materialize fresh native/shared correlation numerical outputs as verified
  read-only global-blob views: adjusted/selected matrices, dense or sparse networks,
  annotations and optional module tables. Reserve complete local fallbacks, global
  payload/owner writes and producer-metadata decoding in final publication. Keep
  per-file ownership and ordered duplicate-content exclusion through commit.
  Capture selection/annotation receipts within their producing allowances and
  preserve network/module witnesses across waits and resealing. Register selected
  matrices with a distinct role while accepting the authenticated older private
  form; reject unrelated extras and incorrect roles without modifying sources.
  Retained-project migration, remaining input/reference payload views and complete
  source-independent result authority remain open.

- Publish fresh native and cross-project-reused normalization/DE HDF5 outputs as
  verified read-only project views over global blobs. Reserve complete local copy
  fallbacks, shared payload/owner writes and final metadata separately from fitting;
  freeze the relocated request and release decoded design/source claims before
  publication waits. Recheck payload/catalog plans after waiting and keep source,
  work and blob guards through atomic registration. Publish identical payloads
  without waiting on a self-owned blob lock; retain separate durable file owners.
  Refuse producer HDF5 rewrites before resealing their witnesses, and record
  authenticated correlation output hashes under its execution allowance. Preserve deliberate
  private-corruption, rollback and changed-source coverage. Correlation views,
  retained migration and source-independent complete results remain open.

- Upgrade to the published `rsdeseq2 0.5.0` and `fasterp 0.3.0`, retaining RNAA's
  bounded preprocessing integration as `0.3.0+rnaa.1`. Audit all direct stable crate
  requirements and update both lockfiles, including HDF5 0.48, SQLite bindings
  0.42, compression/network dependencies and compatible transitive releases.
  Adapt the checked HDF5 metadata API while preserving strict type/filter/chunk
  validation. Add checksummed payloads and exports from the old 0.47 producer to
  verify retained data compatibility. Keep independent scientific tolerances
  unchanged and keep historical release evidence tied to its original engines.
  Qualification inventories now handle tracked source deletions while explicit
  frozen source lists continue to reject missing inputs. Qualify the new release
  binaries on macOS/Linux ARM64 through a fresh public SRA run with preprocessing,
  native analysis, strict export/survey and reuse of all 19 selected heads; retain
  actual producer/read/view evidence and descriptive cross-platform differences.

- Materialize fresh owned native/shared count HDF5 outputs as read-only private
  project views over verified global blobs. Prefer macOS/Linux reflinks, fall
  back to bounded checksummed copies, and record the actual method. Reject unknown
  hardlink aliases without changing their permissions. Admit final publication,
  fallback disk and source verification together; retain the allowance through
  sealing and commit. Preserve the shared index across worker waves; evict idle
  state only after an actual memory wait. Bound final config/manifest reads and
  authenticate payloads against recorded producer hashes before sharing. Preserve
  corruption, cancellation and failed-publication checks. Retained migration and views for other payload types remain open.

- Discover public full-quality SRA archives through official ENA source columns
  and conditional NCBI Data Locator lookup for SRA preference or incomplete FASTQ.
  Validate source identity/checksums, admit and bound metadata work, handle retries
  and cancellation, and preserve prior cohorts on failure. Complete FASTQ groups
  remain independent of NCBI lookup; incomplete pairs can fall back to archives.
  Qualify a fresh public four-sample SRA pipeline on macOS/Linux ARM64 through
  native analysis, strict export/survey and unchanged reuse of all 15 heads.
  Fix qualification source inventories to exclude generated vendor outputs while
  retaining actual sources, fixtures and compiler configuration.

- Release decoded foreign source metadata before shared-result header, copy and
  publication capacity waits. Atomically readmit complete source/work bundles for
  count, normalization/DE and correlation reuse, preserving read-only maintenance
  pins and rechecking canonical scientific requests and complete producer evidence.
  Include current SRA source verification in shared count publication so one-CPU
  consumers avoid nested waits. Reject invalid resume ownership/allowances and
  same-size scientific-catalog corruption without changing numerical engines.

- Reuse complete correlation results across projects, including dense/top-k/
  threshold networks, selected/adjusted matrices and optional module tables.
  Rebuild current model/schema and local network/module provenance without
  recomputing numerical outputs. Preserve sealed producer receipts, validate
  complete read-only sources, serialize matching producers and reject impossible
  retained-source/publication memory combinations before waiting. Cover source
  loss, consumer-to-consumer reuse, corrupt private files, cancellation and failed
  publication. Keep the native calculation path isolated and engines unchanged.

- Reuse complete normalization/DE results across projects sharing a store. Copy
  all numerical matrices, size factors and contrast tables with consumed-byte
  verification; rebuild current metadata/schema and publish current local lineage
  with sealed producer provenance. Freeze bounded requests before producer waits,
  serialize identical fitting, and preserve previous heads on cancellation or
  failed publication. Skip corrupt candidates and recompute when science changes.
  Immutable shared views/migration and larger combined resource
  and crash qualification remain open; numerical engines are unchanged.

- Add `corr --geneset biotype:TYPE` with exact biotype matching, witnessed
  reference annotations and identical selection semantics for native/external
  matrices. Keep original identifiers, row/sample order and numerical values.
  Explicit annotations take precedence over embedded native biotypes; direct
  library callers can use embedded metadata. Admit annotation decoding, reject
  changed sources across waits/publication, preserve prior outputs on failure and
  invalidate current requests/strict exports when reference annotations change.

- Record owned download cancellation before releasing shutdown waiters, including
  timeout/spurious wakeups and overlapping stop calls. Keep queue stopping prompt,
  join workers, preserve foreign producers and retain existing deadlines.

- Persist native raw/normalized counts, VST/rlog transforms, adjusted matrices
  and dense correlations in data-only HDF5; stream selected/adjusted values and
  dense stripes without a second full numerical output matrix. Integrate native
  reads through correlation models, selection, adjustment and module analysis,
  and generate plain/annotated TSV/CSV at export. Admit authenticated input copies,
  bound native index parsing and future file growth, and reject same-size numerical
  rewrites across network waits. DE output-contract 2 and correlation output-contract
  1 require fresh current results; frozen historical exports and scientific engines
  remain unchanged. The public adjustment adapter uses that same native path,
  including single-gene library inputs. Share bounded row/byte cancellation
  checkpoints and reuse a query-only ownership connection without caching liveness
  decisions. Matrix platform/scale qualification is in progress.

- Store new DE result tables and size factors in data-only RNAA HDF5 schema 1.
  Keep exact f64 values, explicit missing-value masks and result annotations in
  one canonical file per table. Generate plain/annotated TSV or CSV during
  export, with authenticated private input copies, bounded reads and reserved
  output/scratch space. Preserve scientific engines and historical frozen TSV
  export; output-contract revision 1 requires fresh normalization/DE requests.
  Expression/adjusted/dense matrices and retained-project migration remain open.

- Continue owned process-group shutdown after root exit until both inherited
  pipes close. Keep the unreaped root PID reserved while sending stop signals,
  so a late pipe writer cannot outlive the first signal. Add a controlled
  late-member regression without extending shutdown or cancellation deadlines.

- Persist new native counts as RNAA schema-1 HDF5 with exact TPM, fractional
  counts and lengths; remove steady-state transcript TSV. Read HDF5 directly in
  normalization/DE with consumed-byte authenticated private copies, bounded
  metadata/row windows and shape-aware resource admission. Preserve auxiliary
  fragment/bias observations in run statistics and keep operational provenance
  outside the downstream abundance science key. Generate transcript TSV/CSV with
  `export --what transcripts`; integrate the new complete payload with QC,
  retention and cross-project count reuse. Preserve numerical engines and frozen
  legacy/external TSV contracts. New payload/DE input contracts recompute older
  requests once; HDF5 analysis matrices and retained-project migration remain open.

- Reuse complete native count results across projects sharing a store. Verify
  current scientific identity, the source's complete sealed generation and all
  output roles; copy HDF5/statistics with current local lineage and an
  origin receipt. Serialize competing producers per request without retaining
  CPU capacity, preserve old results on failed publication/cancellation and keep
  source inspection read-only. Shared schema 3 adds discovery pointers; older
  schema-2 binaries cannot open the upgraded store. Cross-project analysis matrix
  reuse and larger combined/history/power-loss qualification remain open.
- Make the HTTP process-kill test accept valid time-based checkpoints before
  8 MiB. Require the resumed range to equal the exact persisted prefix and corrupt
  the uncheckpointed tail to prove it is discarded. Keep production transfer and
  cancellation timeouts unchanged.

- Resolve a fresh `run` cohort before ingest reconciliation requires it. Retry
  truncated ENA JSON, transport failures, HTTP 429 and server errors up to three
  attempts with cancellation-aware backoff; complete invalid reports and permanent
  client errors fail immediately. Keep the existing native scientific engines.
- Qualify release-built normal CLI SRA extraction/counts/recovery and a fresh
  four-sample public yeast `run` on macOS/Linux ARM64. The yeast check includes
  native fitting/correlation, explicit contrast, strict export/survey and reuse
  of all 11 selected generations. Record exact source/binary/input identities;
  full SRA analysis, larger combined workflows and power-loss gates remain open.

- Keep `run`'s finite background downloader owned until it is joined. On pipeline
  errors, stop its queue, cancel its exact active attempts and join its workers
  before cleanup/return; leave foreign producers and newer attempts alone. Wait
  for the service thread on normal completion as well as catalog progress. Join
  sibling downloads after a panic or partial batch startup failure, and wake idle
  retry waits on shutdown. Network calls still honor configured HTTP timeouts.

- Route selected SRA-only downloads through owned CLI extraction before native
  preprocessing/counts. Keep archives and reads in separate sealed generations;
  validate current source/tool identity, recover retained or purged dependencies,
  apply count-backed retention and report extraction progress. Check the optional
  tool in doctor without executing it. Cover single/paired inputs, source changes,
  cancellation and restart across the real lease with whole-command tests.
- Reuse unchanged counts after a byte-identical archive rename even when extracted
  FASTQs were lawfully pruned. Select source evidence under a separate owned
  attempt, verify pruning receipts and bind the current archive without decoding.
  Changed scientific requests still require physical reads. Preserve exact observed
  cancellation across reconciliation/scheduling and newer owners; cancel and join
  all scheduler worker queues on driver errors. Large-history and public
  release-profile/full-run SRA qualification remain open.

- Run xsra under a guardian with private session/data/control channels, bounded
  RSS/exit-race retry and parent/deadline checks. Retain resource and maintenance
  locks across inherited native ownership instead of reclaiming them on parent
  death. Qualify real parent SIGKILL and native-only lock retention on macOS/Linux;
  cover delayed startup/shutdown, stopped events, concurrent fork copies,
  cancellation and backpressure.

- Add an admitted xsra 0.2.29 library adapter with frozen source/tool witnesses,
  complete biological spot/mate validation, canonical read IDs, supervised bounded
  pipes, cancellation/deadlines, sampled RSS refusal and incremental output-write
  promises. Compare real single/paired archives against publisher-checked ENA
  FASTQ. The owned CLI integration builds on this adapter. Default FASTQ and
  numerical engines are unchanged.

- Bound each owned fresh download's active-storage wait by `resources.wait_seconds`,
  including inspection admission and traversal. Fail with observed usage and cleanup/
  retry guidance instead of waiting forever; preserve old heads and retained files.
  Release scan claims between observations, honor cancellation, recheck source
  selection after waits, and apply the gate to pruned quantification input recovery.
  Keep verified no-copy reuse and empty queues available above the limit. Forever
  services retry failed attempts on their existing 30-second cadence.

- Validate complete `quant`, `run` and `download` option sets before saving policy,
  recovering interrupted work or running automatic cleanup. Invalid combinations
  preserve the prior settings, catalog and retained reads. Save accepted quant/run
  overrides together, and honor `run --storage-limit`. Preserve download's existing
  invocation override behavior and keep scientific engines unchanged.

- Continue pruned-input recovery in the same restarted `quant` command after a
  killed download producer's real lease expires. Replan the exact interrupted
  dependency under normal analysis/run exclusion; retain old counts and respect
  live owners. Retry it once, without restarting cancelled or failed producers.
  Whole-command kill tests cover count replacement, QC-only reconstruction,
  failure/cancellation, freed reservations and progress of unrelated ready work.

- Record release-profile synthetic scale evidence on macOS/Linux ARM64: top-k at
  20,000 genes and 64 samples stayed below predeclared 256 MiB process-RSS limits,
  with no dense output stripe. Module probes at 10,000 genes passed their 512 MiB
  gate. Preserve exact source/binary hashes and measurements; consolidate older
  development-only network/module reports. Whole-CLI and biological qualification
  remain separate, as does the conservative worst-case module disk reservation.
- Admit larger correlation producer/custom-matrix metadata preparation before table
  decoding, with measured input/header bounds, scoped catalog/descriptor reads,
  source and plan revalidation after waits, and capped atomic metadata writes.
  Authenticate the producer's frozen DE model against its sealed bytes and compare
  current normalized model columns/membership and replication rules without a new
  native fit. Preserve numerical engines and accepted scientific identities.
  Small metadata uses an explicit bounded startup envelope; initial configuration,
  retained startup objects and nested producer-validation readers still need their
  remaining admission/qualification work.
- Admit correlation input planning and native model construction before their
  allocations. Release decoded planning tables before fitting waits. Freeze the
  request in owned unpublished work, reload it only under adjustment/publication
  claims, and remove the work file before sealing. JSON float round-trip precision
  preserves fitted values exactly. Verify cached models against sealed descriptor
  bytes and exact consumed sources; larger cache proofs receive their own claims
  without refitting. Upstream metadata now has its separate bounds/claims; bounded
  startup/cache baselines remain outside complete shared admission.
- Confirm newly captured artifact digests in a second bounded, cancellable pass.
  Reject torn snapshots from same-size rewrites even when filesystem timestamps
  collide. Streaming inspection still visits each source chunk once; validation
  against an existing SHA-256 witness retains its single-pass behavior.
- Bound correlation coefficient-name memory from frame names, factor labels and
  formula transforms, instead of charging every coefficient for all sample
  metadata. Keep metadata and numerical workspace estimates separate. Preserve
  fitted models and request identities; large-cohort RSS qualification remains
  open.
- Capture correlation model input digests and decoded bounds before allocation,
  verify consumed bytes and reject metadata header ambiguity. Check input memory
  before decoding, share the remaining allowance with native expansion, and reuse
  one captured request for cache lookup and fresh execution. Bind unfiltered
  adjustment to that request's matrix witness. Input-contract revision 1 requires
  one correlation recomputation; previous generations remain inspectable.
- Check correlation formula expansion before native model construction, using
  `corr.max_memory_mb` for a conservative metadata/term/design workspace estimate.
  Bound source size/depth and combinatorial growth, including transformed dot
  frames. Preserve accepted model values and leave DE unchanged. Upstream
  metadata now has its own guards; initial catalog/configuration admission remains open.
- Admit correlation adjustment through separate fixed-buffer inspection and
  execution claims. Reuse the frozen analysis model, verify consumed matrix
  shapes/digests and reserve/cap both the matrix and model-design JSON output.
  Preserve numerical and provenance bytes and release identifiers before the
  next phase waits. Request preparation and model reloads now have their own claims.
- Admit filtered gene selection through independent inspection/execution claims,
  bound decoded TSV shapes and selected-row rereads, and cap atomic output.
  Selection revision 1 preserves data-row BOM identifiers and consistently trims
  gene-list whitespace; earlier filtered requests recompute once while retained
  results remain available. Selection revision itself preserves unfiltered request
  identities; the input-contract revision above applies separately.
- Admit final correlation sealing/catalog publication with separate inspection
  and execution claims, bounded metadata reads and revalidation after waits.
  Retain the claim through sealing and commit, and check cancellation during
  publication hashing and streamed JSON writes.
- Admit correlation annotation through separate fixed-buffer inspection and
  execution claims. Verify bounded consumed TSV shapes and hashes, stream sidecars
  with one shared output allowance, and check cancellation inside long fields.
  Preserve row order, numeric text, quoting, first-match annotations and previous
  complete results on failure. Final publication uses its own resource claims.
- Admit CLI module inspection, validation and graph/PCA/enrichment through the
  shared resource pool. Plan with fixed-size TSV/GMT buffers, enforce decoded
  shape bounds and consumed-byte witnesses, and share one output cap across all
  module tables and their manifest. Check cancellation through RNAA-owned work
  and preserve prior results on refusal, cancellation or changed inputs.
- Use the already locked stable `csv-core 0.1.13` directly for fixed-buffer
  shape parsing. This changes the dependency fingerprint and can invalidate
  earlier cached requests; retained historical generations remain available.
- Admit CLI legacy ancestry import through separate catalog-planning and execution
  resource claims. Recheck bounds after waits without retaining maintenance locks
  or inventories, cap receipt output and retain report memory through JSON
  formatting. Preserve immutable seals and atomic ancestry publication; verify
  contention, cancellation, catalog changes and rollback behavior.
- Budget strict-export configuration reloads and reachable legacy receipt/producer
  documents before decoding. Bound legacy witness and catalog reads, stop owner
  lookup after ambiguity is established, and retain lineage integrity checks.
- Load active-cohort runs directly rather than decoding all retained history.
  Include cohort metadata in strict-export inspection claims and enforce catalog
  byte/row budgets before allocating strings and maps. Bound and verify consumed
  sample-sheet bytes during design reconstruction, with cancellable parsing.
- Size export/survey inspection claims from selected catalog metadata before
  decoding it. Enforce scoped byte limits on generation/request JSON and seal
  witnesses, and verify payload trees incrementally with entry/depth limits and
  cancellable hashing. Preserve complete artifact and pruning verification.
- Release export/survey inspection state before waiting for write capacity and
  rebuild and compare the plan under the admitted write claim. Check cancellation
  during source hashing and inside large CSV records, including escaped output.
- Stream raw, normalized and transformed DE matrices directly from native buffers
  to plain and annotated TSVs. Release normalized values before computing the
  transform, and retain only the annotation fields used in output. Existing TSV
  ordering, quoting and number formatting are preserved.
- Admit fresh CLI normalization and differential expression through the shared
  resource pool, covering estimated import/fitting memory, output and pooling
  scratch. Healthy result reuse precedes admission; waiting is cancellable and
  inputs are revalidated before fresh work. Native allocation ceilings and
  cancellation during fitting remain separate qualification work.
- Generate tagged release descriptions from the matching changelog entry, with
  tag-bound documentation links, platform downloads and verification scope.
- Correct published 0.3.1 status and platform evidence in the operator guides;
  record the remaining improvement scope separately from completed release gates.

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
