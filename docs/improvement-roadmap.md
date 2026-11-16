# Remaining improvement roadmap

Publishing 0.3.1 completed its release checks, not the full improvement program.
This inventory collects the unfinished scope documented in the operator guides.
An item is complete only when its behavior, failure paths and stated operating
limits have direct evidence. A green release workflow alone cannot close it.

## Resource admission and cancellation

- Qualify and tighten normalization/DE's cooperative import/fitting/publication
  estimates, and extend the shared pool to remaining analysis phases, exports,
  surveys and remaining publication work. Exercise competing processes,
  cancellation while waiting, bounded working memory and release of reservations
  after failures. Existing correlation reservations do not cover all analysis.
  Module inspection, validation and computation now have separate shared claims,
  bounded consumed input shapes, a shared output cap and owned-job fences. Qualify
  those estimates on larger cohorts. Correlation annotation now has separate
  inspection/execution claims, bounded consumed TSV shapes, streaming sidecars and
  a shared output cap. Final correlation publication now has separate inspection
  and execution claims, plan revalidation after waits, scoped metadata/catalog
  reads and a reservation held through sealing, final validation and commit.
  Qualify its decoded-memory and SQLite/WAL estimates on larger retained histories,
  along with the annotation estimates on larger collections.
  Gene selection now has independent inspection/execution claims, bounded consumed
  shapes and selected-row witnesses, and atomic output with a byte cap. Qualify
  its estimates on larger matrices/gene lists/regexes. Adjustment now has separate
  inspection/execution claims, consumes the frozen model, bounds parsed matrix
  shapes and reserves/caps both matrix and model-design output. Qualify its
  working-memory estimates on larger designs. Correlation request construction now
  guards formula source/depth and estimates native term/column expansion before
  building the numerical design. Its model inputs now have measured decoded
  bounds, a combined input/expansion allowance and verified consumed witnesses.
  Coefficient-name bounds now follow frame labels and transforms rather than
  multiplying complete sample metadata by every coefficient; term/column bounds
  and overall working memory still need larger-design qualification.
  New input digests are independently confirmed before becoming witnesses, so a
  same-tick rewrite cannot pass on matching file observations alone.
  Input-contract revision 1 invalidates earlier correlation requests once. Fresh
  correlation input planning and native model construction now have separate shared
  claims, with decoded planning data dropped before fitting waits. Requests are
  frozen into owned private work and reloaded under adjustment/publication claims;
  no decoded scientific design survives network/module/annotation waits. Exact-source
  cache proofs avoid native refitting; larger proofs use separate admitted validation.
  Larger producer/custom-matrix metadata now has separate inspection/preparation
  claims, measured consumed table/header bounds, revalidation after waits and capped
  atomic writes. Authenticated producer metadata comparison avoids a native DE
  refit while enforcing current schema/replication rules. Qualify those estimates
  on larger cohorts. Initial catalog/configuration objects, retained startup data,
  nested upstream count-validation readers and bounded small metadata/cache
  envelopes remain open.
- Qualify combined inspection estimates on large retained cohorts, and extend
  admission to initial configuration loading. Standalone legacy-import planning
  and execution now use separate claims with revalidation, scoped reads, bounded
  receipt writes and a report-lifetime claim; qualify those estimates on larger
  retained histories and extend cancellation through nested verification.
  Strict-export configuration reloads, reachable legacy receipts, selected
  generation/request JSON, disk witnesses, cohort collections, admitted sample-sheet
  reads and payload verification now have scoped budgets. Verify remaining
  allocations against growing inputs and publication races.
- Improve cancellation inside long native computations, with evidence that
  interruption preserves the previously committed generation and frees claims.
  Owned finite pipeline download services now stop their own queues, fence exact
  attempts and join all workers on errors, without cancelling foreign producers.
  Normal completion joins the service before analysis; panic/partial-startup and
  idle-wait shutdown have regression coverage. This does not make blocking HTTP
  or existing verification instantly interruptible.
  Root-exit supervision now repeats owned group shutdown until inherited pipes
  close, while retaining the unreaped root PID against identifier reuse. A
  controlled late-member test covers a writer arriving after the first signal;
  this does not establish prompt cancellation inside the remaining native calls.
  Module graph tiles, PCA accumulation and table writes now check fences;
  individual ranking, eigendecomposition and enrichment calls remain open.

See [resource reservations](resource-reservations.md),
[correlation resources](correlation-resources.md) and [export](export.md).

## Recovery, cleanup and shared storage

- Qualify active-size inspection on large retained histories and supported
  filesystems. Fresh owned downloads/recovery now have admitted bounded-depth scans,
  cancellation and one inspection/size-wait deadline, with actionable failure.
  No-copy history and empty queues bypass that gate; forever services retain their
  retry policy. This observed-size check is separate from a hard project quota.
- Complete recovery of pruned inputs when a changed scientific request requires
  new quantification. Require current source proof; preserve earlier counts when
  originals cannot be recovered, and never admit incompatible counts as current.
  A restarted `quant` now continues count/QC dependency recovery after a killed
  download's real lease expires, with whole-command tests for live-owner safety,
  unrelated ready work and bounded failure/cancellation. Qualify remaining recovery
  interruption points, large cohorts and power-loss behavior separately.
- Extend cleanup to remaining unindexed, transfer and support files. Newly recorded
  retained-conversion scratch now has pre-header inode ownership, kernel exclusion,
  reversible trash/restore/purge, bounded admitted maintenance and process-kill
  recovery tests. Unknown older scratch and unindexed metadata remain held; large
  history, combined-resource and power-loss qualification stay open. Preserve the
  preview/trash/restore/expired-purge contract and protect live users of each file.
  See [codec scratch cleanup](codec-scratch-cleanup.md).
- Resolve remaining unsealed legacy adoption and ownership cases using explicit
  verified provenance, rather than inferring ownership from file locations.
- Extend semantic result reuse across projects to normalization/DE/correlation
  matrices and remaining supported equivalences. Native counts now reuse complete
  verified results through a shared request index, per-request producer exclusion,
  read-only pinned source inspection and current local publication. The HDF5 data
  and statistics are copied with verified bytes and current
  lineage; concurrent CLI projects compute once. Changed inputs/lanes/reference,
  failed publication and cancellation have direct tests. Normalization/DE now
  also reuse all complete numerical outputs, rebuild current local metadata/schema
  and keep sealed producer observations. Bounded request preparation drops the
  decoded design before producer waits; whole-command concurrency, corruption,
  scientific-change and failed-publication cases have direct tests. Correlation
  now reuses complete dense/top-k/threshold networks and optional modules, rebuilds
  current model/schema and module lineage, and preserves sealed producer receipts.
  Whole-command tests cover all modes, independent files/source loss, chained
  consumer reuse, corrupt private files, competing producers, cancellation and
  failed publication. Shared count/DE/correlation consumers now release decoded
  source metadata before capacity waits and atomically readmit complete source/work
  bundles. Canonical source requests are reauthenticated after waits; current SRA
  source checks compose with count publication under one CPU allowance. Different-key
  correlation contention and one-CPU SRA count publication have focused tests.
  Fresh owned count HDF5 publication now materializes read-only independent-inode
  views with native clone preference and verified copy fallback, under a complete
  publication/source allowance. Fresh native/shared normalization/DE HDF5 outputs
  now also have immutable views with complete final publication admission, ordered
  blob exclusion and separate owners for identical content. Fitting/source claims
  and decoded designs drop before the final capacity wait. Correlation now uses
  the same full-view publication contract, with producer receipts captured within
  selection/annotation claims, authenticated network/module outputs and compatibility
  with the earlier sealed private selection form. Explicit byte-preserving
  retained-generation view migration now has controlled admission, interruption,
  ownership and native CLI coverage. An actual old-producer workflow verifies 24
  migrated numerical files, unchanged strict exports and retained owners on macOS/
  Linux ARM64 with new release binaries; larger histories and power loss remain
  open. Retained text conversion now has local/shared publication, explicit CLI
  migration, normal export/survey selection, converted correlation consumers
  and normal normalization/DE abundance import
  with separate native qualification. Fresh and retained reference payload views
  now cover typed FASTA/GTF/index/mapping/annotation files with independent inodes,
  full final publication admission and complete nonblocking blob exclusion.
  Current full-platform/native qualification of that continuation is separate.
  Retained input views now cover registered downloaded FASTQ/SRA, extracted and
  trimmed reads with verified file-purge ownership. Fresh downloaded/extracted/
  trimmed input views now share the reference publisher's final-admission and
  ownership contract, with private QC metadata and controlled native parity.
  The [optimized input-view record](../validation/retained-views/input-views.md)
  now covers both ARM64 platforms, real single/paired SRA against pinned ENA,
  private/shared scientific parity, one-CPU trimming/publication, actual download
  SIGKILL and lawful lease retry, exact verified input-purge owner release,
  published-0.3.1 raw/trimmed FASTQ migration and separate current-producer real-SRA
  retained migration. Seeded descriptors and synthetic references remain explicit.
  Complete source-independent cache authority, large-history/combined resource
  and broader crash qualification remain open.
  See [shared scientific results](shared-results.md).

See [dependency recovery](dependency-recovery.md), [shared storage](shared-storage.md),
[generation cleanup](generation-cleanup.md), [unpublished cleanup](unpublished-cleanup.md)
and [shared legacy import](shared-legacy-import.md).

## Scientific and product scope

- Complete the original HDF5-first storage pivot. New native counts now use a
  canonical data-only HDF5 schema with exact TPM/count/length arrays, admitted
  bounded import and export-time transcript TSV/CSV. DE reads that HDF5 directly;
  numerical engines and explicit external/legacy TSV import contracts are preserved.
  Quantification provenance is verified use-time evidence outside the abundance
  science key. See [quant storage](quant-storage.md). DE result tables and size factors now have canonical
  data-only HDF5 with nullable-value masks, embedded result annotations and
  authenticated TSV/CSV export projections. The output contract invalidates old
  current producers without rewriting frozen history. Expression, adjusted and dense correlation matrices now have canonical HDF5
  readers/writers and text projections integrated through the normal CLI.
  Qualification of larger streaming/index-growth bounds, owned-job throughput and
  remaining full-workflow modes stays open. The small SRA/preprocessing/native
  analysis workflow now has release-profile macOS/Linux ARM64 evidence in the
  dependency-upgrade record below. Fresh count HDF5 project views now have clone/copy
  publication, and fresh normalization/DE numerical outputs now have the same
  immutable-view contract with independent final admission. Correlation payload
  views now also cover adjusted/selected matrices, every network mode, annotations
  and module tables. Reference payload views now preserve the five typed payload
  kinds for new builds and explicit retained migration. Fresh and retained input
  views now cover downloaded/extracted/trimmed reads with count-backed cleanup.
  Complete source-independent cache authority and unsupported retained formats
  remain open. Authenticated
  [retained text conversion library](retained-format-conversion.md) now publishes
  separate read-only local HDF5 representations under authenticated original
  authority, complete phase allowances and source/build witnesses. Owned-prefix
  recovery, explicit logical/physical views and verified retirement/restore/purge
  have controlled storage, real HDF5 and six process-death handoff tests. A normal
  migration CLI, local/shared representation ownership and export/survey selection
  now have [authentic old-producer evidence](../validation/retained-views/format-migration-qualification.json).
  Correlation adjustment and subsequent header/model/selection consumers have
  [separate native qualification](../validation/retained-views/correlation-input-qualification.json),
  including exact topvar:64 output parity on both ARM64 platforms.
  Normal normalization/DE abundance import now has
  [two-platform authentic native qualification](../validation/retained-views/abundance-input-qualification.json),
  including exact original/local/shared keys and HDF bytes across import modes,
  a contrast and pooling. Other quant/input consumers, RDS/sparse/unregistered legacy inputs, explicit
  original pruning and source-independent complete authority remain open. The
  native count slice does not close this architecture requirement.
- Complete the SRA extraction fallback with explicit tool/input requirements,
  paired-read validation, restart behavior and failure recovery. The xsra 0.2.29
  adapter now freezes witnessed inputs/tool bytes, admits bounded supervised
  streaming, validates every biological spot and has real single/paired ENA
  comparisons. The owned library workflow now has separate extraction generations,
  archive lineage, current tool/source fences and verified alias/cache selection.
  CLI routing/source validation, count recovery, retention and read-only doctor
  integration are implemented, with synthetic whole-command single/paired native
  pipelines and source/capacity/recovery failure tests. Fresh owned execution now
  admits metadata and peak execution together, and current-source consumers keep
  scoped validation through publication. A private guardian and inherited ownership now
  cover real parent-SIGKILL and native-only lock retention on both qualified
  platforms. The owned library wrapper also has a real-lease restart probe;
  whole-command synthetic restart now also honors the real 45-second lease and
  preserves unrelated ready work. Separate owned source selection now verifies
  byte-identical archive aliases after lawful FASTQ pruning without decoding or
  declaring physical reads ready. Protected count reconciliation requires physical
  recovery for changed scientific requests. Exact owner observations survive
  startup/reconciliation and newer claims; cancellation/restart checks also cover
  metadata-only selection. Release-profile real-xsra CLI checks now pass on
  macOS/Linux ARM64 for single/paired counts, native preprocessing, retention,
  aliases and reconstruction; descriptors are seeded and the reference is synthetic.
  A separate fresh four-sample FASTQ yeast `run` passes native analysis, strict
  export/survey and unchanged reuse on both platforms. A fresh public SRA cohort
  now also passes live ENA/NCBI archive discovery, real extraction, native analysis,
  explicit contrast, strict export/survey and reuse of all 15 heads on both platforms.
  Native producer manifests and fresh private stores prevent cached science from
  masquerading as computation. Conditional metadata lookup has bounded admission,
  response reads, retries and publication fences. Larger archives/history, combined
  workloads and the optional native VDB skeleton remain open. See
  [public CLI evidence](../validation/cli/README.md) and
  [the implementation contract](sra-extraction.md).
- Qualify biotype selection estimates on larger annotation collections. The
  original `biotype:...` grammar now uses frozen reference annotations for native
  and external matrices, with an embedded-annotation fallback for library callers.
  Selection parity, normalized duplicate/PAR_Y handling, changed annotations,
  cancellation, admission waits, strict export and unchanged-request reuse have
  direct regression coverage. See [gene selection](correlation-selection.md).
- Extend current-request validation beyond the explicitly supported export and
  survey inputs. Every new supported input must invalidate stale results when its
  scientific content changes and preserve reuse for operational-only changes.
- Continue independent scientific comparison when models, numerical engines or
  import behavior change. Preserve the pinned oracle provenance and review any
  changed results instead of widening tolerances to make an upgrade pass.

See [export](export.md), [survey](survey.md), [scientific cache](scientific-cache.md)
and the [scientific fixture guide](../validation/scientific/README.md).

## Qualification and release maintenance

The [release-profile scale record](../validation/correlation-scale/README.md)
now establishes the standalone synthetic network memory gate for Pearson/Spearman
at 20,000 genes/64 samples and module work at 10,000 genes/64 samples on macOS and
Linux ARM64. All predeclared RSS and buffer gates passed. This does not close the
whole-CLI/combined/biological qualification below. Module disk admission still
reserves for the worst module count and full all-gene rankings; a small observed
single-component output does not qualify that whole CLI disk requirement.

- Qualify larger representative cohorts and combined workflows, including
  resource contention, migration of retained projects, interruption and restart.
  Record host, exact source identity, workload and observed limits; the small
  public yeast example is an execution check, not a scale or biological claim.
- Keep published version status, upgrade notes and platform evidence synchronized.
  Generate useful release notes from the changelog on future tagged releases.
- Continue live-data qualification beyond the small public yeast workflow.
  The post-0.3.1 check now passes with freshly publisher-verified local reference
  files and live ENA resolution/read downloads on macOS/Linux ARM64. It does not
  establish reference-service availability or large biological workload behavior;
  two optional upstream preprocessing cases require separate large datasets.
- Qualify additional operating systems or older libc versions before advertising
  them. Keep each platform's actual runtime requirements in its release manifest.

The mincorr licensing review remains deferred by explicit user instruction.
Dependency notices must remain intact. For the passed 0.3.1 gates and the release
procedure, see [release preparation](releasing.md) and [Linux support](linux-support.md).
