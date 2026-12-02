# RNAA 0.4 development progress

RNAA 0.4.0 development started from `eefa547`. Default owner decisions
applied throughout (section 10 of the prompt). See `WP0.md` through `WP6.md`
for the individual work packages and the [release guide](../../docs/releasing.md)
for the exact-commit publication gates. Prior commits passed `cargo fmt`,
`clippy -D warnings` and the full workspace test suite (967 tests at the end, after legacy removal; 1,097 before it),
apart from the load-sensitive tests listed at the bottom.

The 23 November stable dependency refresh brings in `fasterp 0.4.0+rnaa.1`
and `kallistors 0.6.1`. On macOS ARM64, all 1,097 workspace tests and 211
vendored native tests passed, along with strict Clippy and the vendored
WebAssembly check. The before-and-after comparison matched decoded trimmed
reads and abundance digests for all six paired `micro-ci` libraries.
[Dependency audit](../../validation/dependencies/2026-11-23-stable.json)

The follow-up update to `rsdeseq2 0.6.0` uses the engine's analysis entry
point and built-in dispersion fallback. The 23 reference tests passed and
the concordance report preserved all prior significance-call comparisons
with R on airway, GTEx and yeast. The tiny macOS pipeline replay preserved
the top-k edge set and module partition. Dense Spearman correlations moved
by up to 0.0571, so the new local output baseline is recorded separately
from the prior cross-platform results.
[Dependency audit](../../validation/dependencies/2026-11-23-rsdeseq2-0.6.0.json)

The November 24 refresh uses `rsdeseq2 0.6.1`. All 23 scientific-reference
tests, the public yeast workflow, and the exact macOS pipeline check passed.
The R concordance report changed only the recorded engine version.
[Dependency audit](../../validation/dependencies/2026-11-24-rsdeseq2-0.6.1.json)

The later November 24 audit confirms that all 68 current direct requirements
across 58 registry packages match the stable releases. It covers the
workspace and vendored lockfiles.
[November 24 audit](../../validation/dependencies/2026-11-24-stable.json)

The November 25 refresh uses `rsdeseq2 0.6.2` and the latest stable releases
for all 68 direct requirements. On macOS ARM64, the 23 scientific-reference
tests and public yeast workflow passed. The R concordance report changed
only the five recorded engine versions, and the tiny pipeline matched all
45 exact scientific table digests.
[November 25 audit](../../validation/dependencies/2026-11-25-stable.json)
Native Ubuntu ARM64 passed the same scientific checks, both counter gates,
and four publication memory checks. All 16 normalization matrix digests
matched macOS. [Native Linux qualification](WP0.md#november-25-qualification-with-rsdeseq2-062)

The November 26 audit confirms fasterp 0.4.0 and rsdeseq2 0.6.2. Both
lockfiles use updated SHA-2 and AWS releases and resolve all compatible
updates. The registry audit passed for 69 requirements across 59 packages.
[November 26 dependency audit](../../validation/dependencies/2026-11-26-stable.json)

The mincorr 0.4.0 upgrade adds Gaussian-rank, distance correlation and
symmetric Chatterjee ξ. The CLI published all three native edge formats.
All 23 R-reference tests and the exact tiny pipeline passed.
[mincorr qualification](WP3.md#mincorr-040-qualification)

RNAA uses the published rsdeseq2 0.7.0 with DE algorithm version 10. All 23
independent reference tests passed locally. The 150-gene pipeline saw
last-digit changes in four fields for one gene and identical adjusted
p-values. [rsdeseq2 qualification](WP3.md#rsdeseq2-070-qualification)

The November 27 audit confirms the workspace and vendored fasterp use the
latest stable direct dependencies. The mincorr Git pin resolves to the
commit tagged 0.4.0, which RNAA records in correlation request identities.
[November 27 dependency audit](../../validation/dependencies/2026-11-27-stable.json)

Kallistors 0.6.2 fixes timing-dependent paired sampling at a fixed thread
count. The upgraded Thin LTO build passed the 45-table identity fixture
and repeated the larger paired-read benchmark. Eight interleaved
quantification trials measured a median 52 ms cost for the upgrade, with
matching abundance outputs in that comparison.
[Paired sampling verification](WP2.md#repeat-paired-quantification-with-kallistors-062)

Paired result reuse includes the effective mapping count. Analysis and
strict export verify the sampling count recorded by the selected producer.
The CLI regression switches CPU budgets and checks generation reuse, and the
45-table pipeline passes after a one-off quantification thread override.
[Paired result reuse](WP2.md#include-effective-mapping-threads-in-paired-result-reuse)

The accumulated macOS ARM64 changes through paired quantification disk
admission passed formatting, strict workspace Clippy and 1,136 workspace
tests, including the exact pipeline, public yeast and 23 scientific-reference
tests. The opt-in archive calibration passed separately on seven cases. The
later retained-view report fix passed 22 focused tests and 36 calibration
checks. These were local qualifications of development snapshots.
[Integrated workspace verification](WP5.md#verify-the-accumulated-reservation-and-cache-changes)

The workspace after the mincorr update and reference repair handoff fixes
passed formatting, strict workspace Clippy, and 1,138 tests on macOS
ARM64. The exact tiny pipeline, public yeast, and 23 scientific-reference
tests passed.
[Workspace rerun](WP5.md#build-index-fixtures-directly-for-external-count-declarations)

## Headline numbers (same machine, Apple M5)

| | before | after | where |
|---|---:|---:|---|
| `quant-only` wall, micro-ci | 12.35 s | 1.02 s | WP1.1, WP1.2, catalog connection reuse |
| samples per hour (quant, micro-ci) | 1,749 | 21,188 | same |
| samples per hour (quant, eight public yeast runs) | 7,201 | 7,750 | WP1.3 and WP1.6, four workers with two threads per run |
| FASTQ bytes hashed per input byte | 19.0 | 1.0 | WP1.2 |
| private HDF5 copy bytes (de / corr-topk / corr-modules) | 0.49 / 0.98 / 1.21 MB | 0 / 0 / 0 | WP1.5 |
| `de` wall, micro-ci | 0.61 s | 0.29 s | WP1, WP2.2 |
| top-k correlation, 20,000 x 500, k = 20, 8 threads | 4.63 s (Pearson) | 3.59 s | WP2.3 step 3 (steps 1–2 earlier) |
| tximport, 24 samples x 50,000 transcripts | 189 ms | 63 ms | WP2.1 |
| full test suite | 62 min | about 10 min | Phases 1, 5 |
| `rnaa` test targets rebuilt from clean | 21.9 s, 40.6 GiB | 13.2 s, 1.8 GiB | WP5.1 |
| production functions over 120 lines in `crates/rnaa/src` | 63 | 0 | WP4.3 |
| `too_many_arguments` allowances | 36 | 0 | WP4.1 |

Scientific outputs were frozen in Phases 0, 1 and 4 by the output-identity
test; the performance work in Phase 2 kept outputs bit-identical (identity
test, R-oracle import tests, and output SHA-256 before and after for the
correlation benchmarks).

## Status by work package

Legend: **done**, **partly** (what remains is stated), **deferred** (with the
reason), **owner** (needs a decision the defaults do not cover).

### Phase 0 — Measurement
- 0.1–0.3 and 0.5 **done**: counters and `--metrics`, pinned synthetic and public
  yeast datasets, runner and baselines, output-identity harness, and the CI
  counter gate. Fresh producer, export, and survey manifests include execution
  metrics. SQLite preparation and start counters cover project, shared-store,
  resource-pool and read-only catalog operations. Cache hits count only when
  executed. The prepare count covers SQL issued by RNAA.
  Explicit preprocessing bypasses also record their own execution metrics.
  Cached benchmark files are checked against their manifest. The release
  gate rejects absent counters and checks the ratios before rounding.
  The Criterion kernel suite runs without a database.
- 0.4 **locally verified**. The hosted matrix and counter gate passed at
  `753b9da` on the `0.4.0` tag. The separate coverage job failed and GitHub
  skipped release publication. The tag offers GitHub's automatic source
  archives. The three platform archives are available as workflow artifacts
  only. The current worktree has local verification. [Tagged CI](https://github.com/deminden/RNAA/actions/runs/46044528337) · [Publication audit](WP0.md#audit-hosted-verification-and-the-040-tag)
  The December 1 asset check still listed only the two source archives.
  [Release assets](https://github.com/deminden/RNAA/releases/expanded_assets/0.4.0)
  The cleanup regression now explicitly checks a busy read pin followed by
  rejection of the corrupt index. It passed with 87 related tests in an
  instrumented macOS ARM64 run. [Coverage regression](WP5.md#wait-for-maintenance-access-before-checking-cleanup-results)
  The local macOS ARM64 candidate passed archive verification, a fresh
  source installation, and both offline resource workflows on the bundled
  and installed executables.
  [Local candidate evidence](WP0.md#build-and-install-the-local-macos-release-candidate)
  The November 26 worktree matched the shared 45-table scientific baseline on
  macOS and Ubuntu ARM64, with all 23 reference tests passing on both. The
  224 MiB six-library counter gate matched every abundance digest, and both
  platforms reproduced the 176 MiB stranded results with one decode per mate.
  [Current local platform replay](WP0.md#replay-the-november-26-worktree-on-macos-and-ubuntu-arm64)
  A later macOS debug replay passed both CI counter gates on the current
  ingest changes. Quantification decoded and hashed each FASTQ once.
  DE had zero private HDF5 copies and stayed within its periodic
  ownership-check budget.
  [Current counter measurements](../../bench/baselines/2026-11-26-current-counter-gates.json)
  The frozen source passed the declared Rust 1.97.1 workspace compile
  check on macOS ARM64. The executable bundle's guide selection includes
  the roadmap, contributing guide and benchmark evidence, with 26
  relative links verified after extraction.
  [Local release checks](WP0.md#verify-frozen-source-and-the-executable-bundles-guides)
  The earlier rsdeseq2 0.6.1 comparison matched all 45 rounded tables across
  macOS ARM64, native Ubuntu ARM64, and Rosetta-translated Ubuntu x64.
  The two Linux builds matched all 45 exactly. Across
  macOS and Linux, 43 tables match exactly. The two Pearson edge exports
  differ by up to 6.94 × 10⁻¹⁸
  in six of 1,200 raw p-values. Edge identities, coefficients, and adjusted
  p-values match exactly. At that point the harness required exact matches for all
  fields that agreed on the three platforms and checks platform-specific
  exact digests for the two raw p-value columns. The current fixture passed
  on macOS, native Ubuntu ARM64 and Rosetta-translated Ubuntu x64. The
  Ubuntu runs used Rust 1.100.0. The 23 scientific reference tests and
  strict workspace Clippy passed on Ubuntu ARM64. The harness compared
  unlisted platforms against one complete set of raw p-value digests. The
  tightened fixture passed on macOS ARM64, native Ubuntu ARM64, and
  Rosetta-translated Ubuntu x64. The 25 November worktree passed formatting,
  strict Clippy, 1,118 workspace tests, and 21 packaging tests on native
  Ubuntu ARM64. The `micro-ci` counter gate matched all six macOS abundance
  digests.
  [Current Ubuntu verification](WP6.md#verify-the-current-worktree-on-native-ubuntu-arm64)
  The portable Statrs backend matches all 2,610 isolated probe cases on
  macOS ARM64, Ubuntu ARM64, and Linux x86-64 under QEMU. Correlation version
  10 now uses it. On macOS and native Ubuntu ARM64, all 45 tiny-pipeline
  tables and all six 192- to 1,024-sample edge exports matched exactly.
  The x86-64 replay passed the shared 45-table baseline under Rosetta.
  Four of the six larger exports also matched. The 512-sample SVD basis
  differed, splitting a residual tie in Spearman. A portable `hypot`
  diagnostic restored exact equality in both 512-sample exports.
  Correlation version 11 adopts that SVD operation for residualization
  and rank. All six wider exports, the shared 45-table pipeline, and each
  adjusted HDF5 matrix matched across the three tested platforms.
  [Portable probability qualification](WP0.md#qualify-a-portable-beta-backend-for-edge-probabilities)
  [Integrated pipeline results](WP0.md#use-portable-edge-probabilities-in-the-rnaa-pipeline)
  [x86-64 replay and residualization](WP0.md#replay-exact-outputs-on-linux-x86-64)
  [Integrated portable residualization](WP0.md#use-portable-residualization-in-correlation)
  [Details](WP0.md#wp04-output-identity-harness)
  [Unlisted platform checks](WP0.md#exact-checks-for-unlisted-platforms)
  The latest grouped check passed 1,121 workspace tests on macOS ARM64
  and 1,119 on Ubuntu ARM64. Both passed strict Clippy, the 23 scientific
  references, exact output identity, and both `micro-ci` counter gates.
  All 21 packaging tests passed on Ubuntu.
  [Current grouped verification](WP6.md#verify-the-accumulated-worktree-on-macos-and-ubuntu)

### Phase 1 — Waste
- 1.1 **done**. Database probes are throttled and reuse a prepared statement
  on the retained connection. Native DE, tx2gene and abundance decoding share
  a typed fence. FASTQ validation, staging, quantification and preprocessing
  use it as well. The cancellable numerical formats APIs, DE result tables,
  selection, adjustment, network computation, export, HTTP transfer and
  reference source acquisition also use it. Witnessed readers borrow the
  owning fence directly across ingestion, analysis, shared copies and
  views, and retained-view maintenance. Manifest hashing, generation
  sealing, commit-time revalidation, historical verification, scratch
  maintenance, and shared-store hashing use the fence. The bounded JSON and
  atomic file helpers use it as well. Survey summaries and export
  publication now use the same fence as table conversion. Capacity waits
  take the fence directly and force a probe after granting a reservation.
  DE and correlation artifact verification and shared-view planning use
  their caller's fence. Shared-view preparation reuses one payload capture
  for plan validation and publication. Quantification shares the owning
  fence across native request and metadata encoding, publication admission,
  producer verification, and shared blob preparation. Quantification, DE,
  and correlation use that fence throughout shared-result discovery, copying,
  and source revalidation. Producer claims and lookup now each take one
  explicit fence, with index eviction tied to actual resource contention.
  The DE benchmark separately counts periodic SQLite ownership queries and
  gates them against the command's elapsed time and poll interval.
  Resource catalog connections and their prepared queries are reused under
  the existing lock. Six-library `micro-ci` quantification issued 556 fewer
  prepares and opened 63 fewer connections at the median.
  Shared-result verification reuses read-only project connections and
  rechecks the current identity and schema. Six-library `micro-ci` reuse
  fell from 2.09 to 1.25 seconds with identical abundance digests.
  Generation verification, sealing, and commit now delegate to the caller
  and catalog without a separate zero-interval wrapper. Forced checks still
  reach each independent source before publication. When both handles verify
  the same lease and query session, generation operations reuse one probe.
  Debug `micro-ci` DE probes fell from 737 to 436 and SQLite ownership queries
  fell from 131 to 125.
  Download history and transfer share one owning fence, as do export design
  validation and publication. Debug cancellation probes fell from 138 to 41
  for loopback download and from 997 to 913 for `micro-ci` design-checked export.
  Export inspection, cohort abundance verification, and cached reference
  validation also use typed job fences.
  Current reference, QC, read-source, and configuration checks take the
  caller's fence. Debug `micro-ci` fence probes fell from 340 to 49 for
  design-checked export and from 601 to 235 for quantification.
  Reference preparation joins the parent and reference lease fences for
  owned work. Fresh custom reference builds measured 35 cancellation probe
  calls, down from 254, across three debug trials per build.
  Preprocessing reuses the owning fence for cached input and output checks,
  selected generation verification, and retained output inspection.
  Quantification, preprocessing, and recovery use the current fence when
  capturing registry input digests. Quantification policy hashing does too.
  Shared blob and analysis view publication now use the same stage fence as
  shared-result lookup and copying. Debug `micro-ci` normalization probes
  fell from 776 to 482 for publication and from 1,089 to 605 for reuse.
  DE and correlation reuse the verified active-run records for QC and
  admission. Debug runs on `micro-ci` and `matrix-ci` used 84–116 fewer
  SQLite statements per command with identical registered output digests.
  The follow-up scopes QC paths to verified counts and looks up their
  generation heads in one query. The same commands used 89–185 fewer
  statements again, with matching output digests.
  Download, preprocessing, and reference publication use the owning fence
  during payload verification and view metadata sizing. Directory identity
  checks during those reads have their own 50 ms interval and run again
  before accepting the result. Shared reference benchmarks matched
  payload digests and used the same range of database ownership queries.
  Download storage inspections and capacity waits share the job fence and one
  deadline. Capacity polling uses the owning probe's interval and the grant
  path forces a fresh check. The current `micro-ci` DE smoke check made eight
  periodic ownership queries against a budget of 34. The large-abundance test
  cancelled within 200 ms and at most 256 additional rows.
- 1.2 **done**. A warm catalog entry avoids
  hashing the selected index after restart. HTTP computes both digests in the
  same stream. Artifact readers, in-place HDF5 reads, and the digest cache
  share one file identity comparison. Registered FASTQs take one hash pass
  per input byte in the benchmark. The Ubuntu ARM64 cache and corruption
  tests passed on ext4 and FAT32. The persistent cache now carries qualified
  read-only download digests into a later quantification process. On APFS
  the two commands together measured one FASTQ hash pass, down from two,
  with the same quantification request and abundance. Explicit verification
  reread the payload, and normal verification rejected a same-size rewrite.
  [Persistent download digest measurements](WP1.md#persist-authenticated-download-digests)
  A cold verification now saves qualified download digests for subsequent
  processes. After clearing the entries, a loopback fixture hashed once
  during the cold quantification and zero times on the next invocation on
  APFS and Ubuntu ARM64 ext4. Fresh ext4 download hashed 2.5 times
  the encoded payload size before the private publication change.
  [Cold and warm cache measurements](WP1.md#backfill-cold-download-digest-entries)
  Fresh ext4 download and quantification now hash a single FASTQ payload's
  worth of bytes. The two-size benchmark halved hashing at 5,000 and
  50,000 pairs. All requests and abundance digests matched. Explicit
  verification still reads each file in full.
  [Ext4 streaming measurements](WP1.md#carry-streamed-digests-through-ext4-publication)
  Download publication carries expected
  digests through the copy and inventory checks. The loopback benchmark fell from 19 to 10 to 8
  hashed bytes per payload byte after joining validation and copy into one
  stream. A follow-up debug benchmark measured seven hashed bytes per
  payload byte after removing the redundant private-cache reread, then
  five when admission stopped rehashing files with producer digests. Local
  publication now checks those digests during sealing, which brings the
  loopback result to four hashed bytes per payload byte. Reusing fresh checksums
  on APFS reduces the result to three, with identical output checksums. Newly
  sealed payload files are read-only on macOS and Linux.
  APFS FASTQ publication clones the cached transfer and verifies it while
  decoding the read-only clone, reducing the loopback result to two passes.
  Fresh APFS transfers clone directly from a private HTTP writer and
  reuse its streaming digest. An APFS resume hashes the saved prefix
  from a private clone and appends to the same file. Fresh transfers and
  successful resumed commands each measured one hash pass in loopback
  tests. Short ranges and body retries within a single command keep the
  checkpointed private file and digest states and also measure one pass.
  An interrupted process contributes its own prefix hash when recovery
  occurs in a later command.
  Fresh and resumed SRA downloads also use the protected clone on APFS.
  The fresh 9 MiB loopback archive went from three SHA-256 passes to one.
  Linux download staging shares the reflink implementation with shared
  views. Btrfs cloned directly, and ext4 used bounded kernel copies in the
  copy probes. HFS+ publication reproduced both FASTQ digests and the archive
  digest. [Download copy checks](WP1.md#linux-download-staging-copies)
  Checksummed historical FASTQ reselection on APFS also fell from two
  passes to one using the publisher evidence in the sealed transfer
  manifest. Incomplete receipts still require direct MD5 verification.
  History selection now authenticates the full payload after screening. On
  journaled HFS+ it hashes FASTQs with recent timestamps once instead of twice and
  skips the FASTQ body when a stale origin prevents reattachment.
  [Historical download measurements](WP1.md#authenticate-retained-downloads-after-screening)
  Cached reference downloads now verify the publisher MD5 and capture the
  SHA-256 witness in one read. The 8 MiB fixture cut full reads from two to
  one with the same witness.
  Retrying a completed APFS transfer after publication refusal now uses one
  SHA-256 pass instead of two. Read-only cache files carry the digest checked
  against the publisher MD5 through the clone into the final generation.
  An unchecksummed retry checks the origin version before hashing the retained
  cache. Stale APFS fixtures fell from two SHA-256 passes to one. A current
  origin still requires local digest verification and can reuse the cache
  after a HEAD request.
  When cloning is unavailable, FASTQ publication authenticates the
  installed copy while decoding. Sealing can reuse that digest when the
  file identity qualifies.
  Local archive publication verifies against the transfer digest during
  sealing, saving one SHA-256 pass for an archive staged and published on
  journaled HFS+. Commit still verifies the sealed archive.
  An admitted anonymous copy on APFS brings fresh downloads, range retries
  and resumed downloads after process exit from an HFS+ transfer cache to
  one archive hash pass.
  Mixed clone and copy groups keep the digest of each successful clone.
  A constrained paired download saved one SHA-256 pass over its smaller mate.
  APFS publication budgets clone metadata for private files already on the
  destination volume. A 40 MiB archive retained its verified private copy
  with 86 MiB initially free, reducing SHA-256 from two passes to one.
  Both builds used the checked copy at 82 MiB.
  Shared archive publication uses a verified copy when HFS+ refuses a clone.
  An HFS+ project with an APFS shared store hashed 12 archive lengths, down
  from 15, after removing duplicate view checks. The final digest check
  still refuses a producer file that changed after staging.
  Blob verification reuses an eligible digest without reading the payload.
  Reusing a shared archive on journaled HFS+ now saves one median hash
  pass over the existing blob. Fresh-copy and APFS controls had equal hash
  volumes across builds. [Shared blob digest measurements](WP1.md#shared-blob-digest-verification)
  Fresh shared archive publication on HFS+ now saves one SHA-256 pass
  during copy completion. Authentication follows staging cleanup while the
  recovery intent is still present. The published bytes and request matched.
  [Shared copy completion](WP1.md#wp12-shared-copy-completion)
  Shared-view fallback copies are bounded by the blob witness and
  authenticate the staged bytes before replacement. HFS+ download trials
  saved about one payload length of hashing for both FASTQ and SRA with
  matching request and output digests.
  [Shared-view copy measurements](WP1.md#authenticate-shared-view-fallback-copies)
  The first shared view verifies its target at replacement. This saves
  about one additional archive pass on HFS+ and exactly one mate-sized
  digest in all three paired FASTQ trials.
  [First view verification](WP1.md#verify-the-first-shared-view-at-replacement)
  Extraction uses the authenticated download inventory to confirm physical
  archive presence. Uncached HFS+ trials saved about three archive lengths
  of hashing for both archive sizes, with identical requests and outputs.
  [Archive presence measurements](WP1.md#reuse-archive-authentication-inside-extraction-source-checks)
  Extraction uses its admitted checks to authenticate the archive before
  decoding and during publication. Six uncached HFS+ pairs saved about two
  more archive lengths of hashing with matching scientific outputs.
  [Scheduler and publication measurements](WP1.md#authenticate-archives-under-the-extraction-allowance)
  Reused input bindings verify each complete producer once. An uncached
  paired binding hashed one third as many bytes and used 30 SQLite statements
  instead of 65. The archive binding halved hashed bytes.
  [Binding checks](WP1.md#verify-each-bound-producer-once)
  Read-only blobs are authenticated through the staged shared view before
  replacement. With digest caching disabled by a future modification time,
  reusing a read-only archive on HFS+ saved one full hash pass. Controls with
  ordinary timestamps had equal median SHA-256 volume.
  [Read-only blob measurements](WP1.md#authenticate-read-only-blobs-during-shared-view-staging)
  Fresh shared blobs become read-only on the descriptor authenticated
  during copy completion. Journaled HFS+ trials saved one median SHA-256
  pass over fresh archive and FASTQ payloads.
  [Fresh shared copy measurements](WP1.md#protect-fresh-shared-blobs-during-copy-completion)
  Fresh shared copy installation also carries the authenticated staging
  observation to the link. This saved one payload-sized hash pass across
  APFS archive and paired FASTQ fixtures and about one pass on HFS+.
  Corruption still blocks final publication and preserves the copy receipt.
  [Staged and final copy verification](WP1.md#verify-fresh-shared-copies-at-the-staged-and-final-names)
  Protecting the authenticated prefix before linking saved another full
  payload hash on fresh APFS archives and FASTQs. Cancellation recovery
  authenticates the protected prefix and its source before linking.
  [Protected prefix measurements](WP1.md#protect-shared-copies-before-linking)
  A qualified read-only blob digest now authenticates its staged APFS clone.
  [Shared clone measurements](WP1.md#reuse-a-qualified-digest-when-cloning-a-shared-view)
  Fresh stores authenticate the retained prefix and new suffix through the
  copy stream, then check the installed file after staging cleanup. This
  removed another full payload pass on APFS and about one on HFS+ and both
  mixed layouts. Fresh APFS archives now take about three passes, and
  archives copied within journaled HFS+ take about nine.
  [Streamed copy measurements](WP1.md#verify-streamed-shared-copies-at-the-installed-name)
  Recovery after removal of the temporary link hashes the final shared
  blob once before clearing its receipt. Two HFS+ trials saved exactly
  one 9 MiB hash pass each and preserved the existing inode.
  [Shared copy recovery](WP1.md#authenticate-the-sole-installed-blob-once-during-recovery)
  A fresh shared blob on APFS can clone the protected download and retain
  that original project file. The 9 MiB archive and paired FASTQ cases
  each saved one full payload hash pass. The archive now takes about two.
  [Fresh APFS shared downloads](WP1.md#keep-a-protected-apfs-download-when-its-fresh-shared-blob-is-cloned)
  On macOS, downloads on HFS+ and across volumes can keep their original
  read-only project copy. A fresh archive saved one payload-sized hash
  pass within HFS+ and two with an APFS project and HFS+ store.
  [Independent download copies](WP1.md#keep-the-original-project-download-on-filesystems-that-require-copies)
  Verification uses the existing seal digest and reference preparation
  verifies sources while copying. Sequential readers reuse authenticated
  digests when the opened file identity matches the cache and recheck that
  identity after parsing. Protecting trimmed FASTQ before capturing its
  producer digest removed one hashing pass across preprocessing, sealing
  and quantification on APFS. Preprocessing hashes its report and manifest
  during their fenced writes. In six-library `micro-ci` quantification with
  preprocessing, whole-file digest reads fell from 80 to 74, with matching
  abundance, trimmed read, and scientific request digests.
  [Preprocessing metadata measurements](WP1.md#reuse-fastq-planning-and-metadata-digests)
  FASTQ sizing and preprocessing reuse the authentication from their decoder.
  The HFS+ paired fixture saved one full digest pass across the original
  reads and reproduced the trimmed reads, requests, and abundance.
  [FASTQ verification measurements](WP1.md#authenticate-fastq-at-the-consuming-stage)
  Native DE now protects its tables before its
  producer manifest hashes them, halving HDF5 bytes hashed on `matrix-ci`.
  Native correlation protects the selected matrix, adjusted matrix, and
  network before their first digests, reducing HDF5 bytes hashed by 31% in
  the dense `matrix-ci` run. Native module enrichment protects its six
  tables at their final paths, removing another 12 whole-file digests in
  the `matrix-ci` top-k and module run. Native quantification protects the
  producer payload and final manifest, halving HDF5 bytes hashed on `micro-ci`.
  Shared quantification protects the copied run information before its first
  digest, saving six whole-file hashes and 58,331 SHA-256 bytes on `micro-ci`.
  Shared DE and correlation remove a repeated source check after copy
  admission, saving 33 SQLite statements per `matrix-ci` command.
  External abundance declarations verify and hash the TSV in the same
  read. The median sum of declaration times for 12 libraries went from
  409 to 350 ms, with matching request, abundance and DE output digests.
  Generation reuse captures the candidate seal, retirement status, artifact
  registrations and selected head together. On shared `micro-ci` quant,
  median statement starts fell from 4,642 to 4,309 with exact output digests.
  Admitted quantification reads and decodes the producer manifest once and
  streams the final manifest with the digest that sealing verifies.
  Correlation publication uses one producer manifest decode and carries its
  verified science digests and final manifest digest through generation sealing.
  Correlation protects the three annotation sidecars before their producer
  digests, saving 220,016 HDF5 hash bytes on `matrix-ci`.
  Reference publication protects its five science payloads before hashing.
  The local APFS fixture halved index hash bytes and cut total SHA-256 bytes
  by 38%. Shared copy verification hashes the recorded inode once while
  checking both names, saving 930,623 SHA-256 bytes on the shared gzip fixture.
  Reference reuse derives its selection from verified output registrations.
  Historical reattachment used 14 fewer SQLite statements and hashed 29%
  fewer bytes, with the same payloads and scientific request identity.
  Preprocessing and count reuse look up the exact indexed requests and read
  the producer manifests through sealed witnesses. Restoring the first result
  after twelve generations of each used 708 SQLite statements, down from 870,
  and hashed 73% fewer bytes with the same abundance and request digests.
  Count recovery and reuse use the pinned index checksum for request lookup.
  Restoring a previous strand setting selected the six original generations
  and reproduced their abundance digests with zero index bytes hashed on APFS.
  Shared count registration checks the scientific request once at indexing.
  Retained FASTQ verification uses receipt digests to choose which count
  inventories to read. With 256 unrelated results, ten checks used 34
  SQLite statements, down from 2,604, and returned the same retained
  read digests and lengths.
  [Retained-read lookup counters](../../bench/baselines/2026-11-23-retained-read-manifest-lookup.json)
  The checked FASTQ decoders authenticate their inputs directly. Removing
  pre-decode hash passes saved 443 KB for quantification and 875 KB with
  preprocessing on journaled HFS+, with identical results and decode counts.
  Owned quantification carries its selected FASTQ digests into the decoder
  and uses the request's final verification for all inputs. The follow-up
  HFS+ trials saved 1.33 MB for quantification and 1.30 MB with preprocessing,
  with matching request and abundance digests.
  Quantification now shares one FASTQ registration lookup between mapping
  and request construction. Quantification and preprocessing reuse the
  verified original-read digests. Median HFS+ hash volume fell from 4.87 to
  3.10 MB for quantification and from 18.00 to 9.60 MB with preprocessing.
  Request and abundance digests matched.
  Fresh quantification also reuses trimmed-read digests from the verified
  preprocessing generation. Repeat quantification from retained trimmed
  reads used a median 6.06 MB of hashing on HFS+, down from 7.35 MB. The
  trimmed payloads, request digests and abundance matched.
  Fresh quantification reads original-read lineage from the verified
  preprocessing seal alongside the trimmed output witnesses.
  FASTQ retention takes its count identity from the verified seal and checks
  each input during its removal authorization. HFS+ trials saved a median
  of 443 KB of FASTQ hashing for raw reads and 875 KB with preprocessing.
  Request and abundance digests matched, and durable removal receipts named
  the same consumed inputs.
  QC reevaluation authenticates the report in the same read used for
  parsing. Four paired HFS+ trials saved one complete report digest per
  reevaluation and preserved the stored eligibility decision.
  Local FASTQ recovery records digests during lane validation. Requantifying
  the paired HFS+ fixture hashed 8.41 MB, down from 12.84 MB. The APFS trials
  measured one hash per input byte, with matching requests and counts.
  Deferring the recovery plan until after historical lookup reduced decoder
  opens from six to four for a new strand request and from two to zero when
  restoring prior counts. The paired HFS+ fixture hashed 7.97 MB, down from
  8.41 MB, with matching requests and counts.
  SRA count reuse uses a single archive and extraction verification. Both
  mock archive layouts saved 26 SQLite statements with matching count digests.
  Extracted FASTQs are now hashed during canonical validation. A paired
  journaled HFS+ fixture used 76.3 MB of FASTQ hashing during extraction,
  down from 229.0 MB, with an identical extraction request and both
  published FASTQ digests. [Extraction validation](WP1.md#capture-extracted-fastq-digests-during-validation)
  Fresh physical extraction skips cache planning without retained results.
  Copying the admitted executable removes two digest passes for a recently
  written HFS+ tool. Six paired trials matched request and FASTQ digests
  and the repeat commands reused their original generations.
  [Extractor witness measurements](WP1.md#reuse-the-admitted-extractor-witness-during-the-private-copy)
  Reference planning authenticates the encoded bytes while decoding. With fresh
  gzip sources on HFS+ it saves four passes over both source files, with the
  same reference request and output digests. The planning pass also writes the
  verified encoded copies, removing two additional digests and 326 KB of
  hashing in a 3,200-transcript HFS+ fixture. Both source paths remain in the
  seal, and the request and all five output digests matched.
  [Planning and copy counters](../../bench/baselines/2026-11-24-reference-copy-during-planning.json)
  Single-member gzip FASTA feeds
  the native builder directly, removing up to 7.44 MB of decoded staging in the
  measured fixtures. Concatenated gzip also streams when the build reserves
  at least two CPUs and supports reopening a pipe descriptor. The one-CPU
  and descriptor-unavailable paths retain staging. Other fresh-file rereads
  without known digests remain open.
  A proof build used the multi-member decoder inside Kallistors directly.
  On one CPU it eliminated 900,236 temporary bytes and matched all five
  payload digests. Kallistors 0.6.3 later shipped direct indexing.
  [Release replay](WP1.md#use-the-released-single-cpu-gzip-index-builder)
  [Single-CPU direct indexing evidence](WP1.md#qualify-direct-single-cpu-concatenated-gzip-indexing)
  Reference mapping validation reads transcript IDs in the bounded index
  inspection pass. Median validation for 12,000 synthetic transcripts fell
  from 50.05 to 43.60 ms with identical mapping results and payload digests.
  DE and correlation carry verified source digests through metadata copies
  and use the existing digest when checking retained reuse evidence. Paired
  HFS+ trials saved 297–472 KB of median SHA-256 reads per command across
  fresh and reused results, with matching request and output digests.
  DE and design-checked export now parse and hash the original samplesheet
  in one read. DE reuse also removes repeated source checks while retaining
  observations. HFS+ trials saved 0.74 MiB for fresh DE, 2.25 MiB for DE
  reuse, and 0.75 MiB for export in SHA-256 reads outside the reference-index
  and HDF5 categories. Scientific requests and outputs matched.
  [Samplesheet measurements](../../bench/baselines/2026-11-24-samplesheet-read-and-reuse.json)
  Analysis publication uses producer digests to size the payload and shared
  views before authenticating known files after admission. In paired HFS+
  trials median HDF5 hashing fell by 0.80 MiB for local normalization,
  5.04 MiB for shared DE, and 1.40 MiB for shared correlation. All three
  requests and 21 scientific payloads matched.
  [Publication hashing](WP1.md#reuse-producer-digests-during-publication-planning)
  Export reuses native projection estimates across the capacity wait.
  Three APFS scenarios read 24–31% fewer HDF5 metadata bytes. The uncached
  HFS+ AnnData projection saved one 67.6 MiB digest pass. All 45 export
  file digests and the reservations matched.
  [Export projection estimates](WP1.md#reuse-native-export-size-estimates-after-capacity-waits)
  1.5 HDF5 read in place **done**. WP1.7 selects Thin LTO and one codegen unit
  after comparing the cold build, executable size and measured stage times.
  It retains the system allocator and explicitly selects zlib-rs after decode
  and pipeline comparisons.
  [Release profile measurements](WP2.md#cold-builds-with-thin-and-fat-lto)
  [Allocator and gzip measurements](WP2.md#allocator-and-gzip-backend-comparison)
- 1.3 **done**. Quantification streams and validates lanes with no decoded
  staging. The `quant-only` counter gate enforces one decode per file on
  `micro-ci`. Output identity and malformed-input rejection pass. The
  pressure tests below document when a bounded retry can reopen a decoder.
  File-specific plain and Deflate size bounds and configured decoded
  limits extend the streaming range. A mixed-encoding fixture maps in one
  pass with a 224 MiB pool. Bounding record storage by the largest lane
  cut decoder opens from 23 to 13 for a 13-file fixture in the same pool.
  A smaller initial record allowance with growth before copying the next
  line let a 25,001-read lane with a 48 KiB header stream in that pool.
  Quantification grows its reservation for longer or shorter reads and more
  fragments. The checked reader tracks sequence bytes per mapper batch. A
  gzip fixture with a late 1,000-base read completes in one pass in a 288 MiB
  pool. The shared
  sampling-window bound also allows a mixed-length paired fixture to map
  in one pass under a 1 GiB limit.
  Counting expanded packed buffers by mate let plain and gzip long-read
  fixtures complete at 288 MiB and an asymmetric fixture at 280 MiB.
  The previous build refused at those capacities. Successful trials
  opened each decoder once and reproduced their request and abundance digests.
  [Expanded buffer measurements](WP1.md#count-expanded-packed-fastq-buffers)
  A one-batch initial claim lets six 3,000-fragment paired libraries map with
  one decode per FASTQ in a 350 MiB pool.
  Growing that claim from observed read lengths let a 120,000-fragment paired
  library stream in a 320 MiB pool, with the same abundance digest.
  Each mate now contributes its own read-length and buffer bounds. At
  120,000 fragments the 50- and 250-base mates streamed at 320 MiB. At
  24,000 fragments the 50- and 400-base mates streamed at 380 MiB, reducing
  decoder opens from nine to five across the project. Both abundance
  digests matched.
  Fasterp preprocessing now consumes the same checked lane streams. A bounded
  initial reservation can grow for long reads and unexpectedly high gzip
  expansion before handing the next record to fasterp. Reserving position
  statistics separately lets a paired library preprocess in one decode per
  FASTQ at 192 MiB. Preprocessing now grows its normalizer allowance before
  copying a larger record. The compact batch streamed the 1,000-read fixture
  at 115 MiB and a fixture with a late 48 KiB header streamed at 125 MiB.
  Both fixtures produced identical decoded trimmed reads. Preprocessing also
  waits before decoding when another claim occupies CPU or memory.
  A late 3 MiB header on one mate now grows only that mate's normalization
  allowance. With a 232 MiB pool the paired fixture fell from six decoder
  opens to two and reproduced both trimmed read digests.
  Capping the combined batch payload by decoded input size reduced decoder
  opens from three to one at 242 MiB for a late 8,000-base read, and from six
  to two at 256 MiB for a paired fixture. The trimmed read digests matched.
  Small groups can now fit in one batch, extending the single-pass
  8,000-base fixture to 239 MiB with the same trimmed reads.
  For a larger group at 242 MiB, preprocessing drains earlier batches and
  admits a late long read in the same stream. The fixture opens one decoder
  instead of three and reproduces its trimmed output.
  Admitting the first record and each new minimum before batching lets the
  same larger fixture stream at 238 MiB. The compact fixture starts with one
  64 KiB batch at 109 MiB and reproduces the decoded trimmed reads.
  The vendored parallel reader checks record limits during batch parsing.
  On a 200,000-pair `micro` fixture, the native preprocessing phase fell
  from 14.92 to 13.21 seconds at eight threads with matching read digests.
  Charging one statistics accumulator for serial preprocessing lowered its
  reservations by 20 and 80 MiB in two long-read cases. For the 3,000-pair
  late-read fixture, compact exact sizing completed at 150 MiB. At 154 MiB
  the revised build opened each decoder once. All successful runs matched
  the request, trimmed reads, and QC for their fixture.
  [Long-read admission measurements](WP1.md#reserve-serial-statistics-and-compact-exact-batches)
  Native fasterp skips per-position statistics that its summary report
  does not emit. The 262,144-base paired calibration fell from 789 to
  149 MiB reserved and from 360 to 34 MiB peak RSS. The 3,000-pair
  late-read fixture went from six decoder opens to two at 150 MiB.
  It now streams at 112 MiB. Request, trimmed-read, and QC digests matched.
  [Native summary measurements](WP1.md#collect-only-the-statistics-in-the-native-preprocessing-report)
  Source capture uses fixed buffers and the lane inventory. A 64 MiB configured
  line limit no longer prevents short reads from streaming in a 224 MiB pool.
  Download publication also bounds its line allowance by the cached lanes.
  A mixed-codec download publishes in 112 MiB with the same configured limit.
  Both stages retain exact admission for inputs that cannot obtain their
  streaming allowances. Exact sizing uses the captured lane bound.
  Scans now size each mate independently. The paired download with a 12 MiB
  description on R1 went from 213.3 to 117.3 MiB reserved. It publishes in a
  144 MiB pool with one decode and one hash pass per mate.
  [FASTQ scan measurements](WP1.md#fastq-scan-memory-by-mate)
  Recovery verifies sealed producer files and lane membership without
  reopening their FASTQ decoders. The retained-trimmed count recovery and
  sealed-original QC recovery fixtures each record a single decode. Local
  registrations without a sealed producer still get a planning scan.
  The quantification scan measures packed sequence bytes by mapper batch and
  mate. Charging the first buffer doubling lets the 36,001-fragment paired
  fixture with a 1,100-base outlier stream under 375 MiB, cutting decoder opens
  from nine to five with verified abundance and no decoded staging.
  Using the observed minimum length of each mate extends the same streaming
  fixture to 340 MiB, with five decoder opens and the same abundance digest.
  Initial streaming claims now start near the encoded-size estimate and grow
  before forwarding a record outside the current allowance. The 120,000-fragment
  asymmetric fixture still opens each mate once in a 320 MiB pool.
  Quantification budgets normalization scratch separately for each mate.
  A paired `micro-ci` fixture with a late 3 MiB R1 header now maps in one
  decode per mate at 248 MiB, down from the baseline's first passing pool
  size of 275 MiB, with the same abundance digest.
  Quantification caps live packed buffers by the number of batches in the
  admitted library. The 20,000-pair fixture streams at 280 MiB. At a common
  350 MiB pool size its mapping reservation fell from 270.8 to 221.4 MiB,
  and the abundance digest matched.
  Paired quantification now shares the observed record and batch bounds
  between mates. At 304 MiB, a 20,000-pair fixture with a 10 MiB description
  on each mate fell from six decoder opens to two with exact abundance and
  request digests. At 256 MiB, both builds refused the run and the revised
  path opened two decoders instead of four.
  Quantification can admit one record before growing to the observed library
  size. Four pairs mapping across 1,024 transcripts completed in two decoder
  opens instead of four under the same 352 MiB pool, with identical counts.
  Quantification charges the mapper's packed-buffer doublings for reads
  that fit the initial buffer. A 24,000-pair fixture with late 900-base
  mates streamed under 344 MiB, reducing decoder opens from six to two
  and median runtime from 1.81 to 0.79 seconds with exact counts.
  Quantification bounds fragment counts by the mate with fewer possible
  decoded records. In a 512 MiB pool, a 400-pair asymmetric fixture's
  reservation fell from 218.8 to 207.4 MiB. Each mate was decoded once
  and the HDF5 abundance digest matched.
  When speculative growth is refused, quantification can retry within the
  current stream using its observed record, sequence and packed-buffer bounds.
  A 25,001-read single-end fixture with a late 2 MiB header opened one decoder
  instead of three at 274 MiB, with the same abundance and request digests.
  Budgeting decoder growth within the configured capacity cut SQLite
  statements from 1,285–1,287 to 601–604 on that fixture. Median command
  time fell from 293.5 to 275.0 ms and the final mapping reservation rose
  by 5.8 MiB. The decoder count and both digests matched.
  Quantification skips exact sizing when the smallest resident run or an
  observed FASTQ prefix already exceeds the pool. The paired 288 MiB
  fixture opens one decoder instead of three before reporting the same
  resource refusal.
  Releasing oversized description, separator and refill buffers subsequently
  let that 4,000-pair library complete within 288 MiB with one decode per mate.
  The prior build required 368 MiB among the tested capacities. The abundance
  and scientific request digests matched and neither build wrote decoded scratch.
  Sizing the retained sequence and quality buffers from sequence length
  let the same paired library complete in 256 MiB with identical digests.
  It opened each decoder once and wrote no decoded scratch.
  Preprocessing uses the same buffer estimate. At 192 MiB, the paired
  fixture with a late 3 MiB description switched from six decoder opens
  to two with identical compressed reads.
  Sizing each mate independently lowered the first tested preprocessing
  success from 192 to 176 MiB for the long-description pair and from 384
  to 256 MiB for the pair with a late 8,000-base read. Across 44 trials,
  successful runs opened each mate once and reproduced the FASTQ digests.
  Downstream mapping still requires 214 MiB for the long-description pair.
  Preprocessing deducts previously written gzip bytes when growing its disk
  reservation. With a late 2,000-base read and 67–73 MiB of starting disk
  allowance, single-end and paired-end preprocessing each went from three
  decodes per FASTQ to one with matching compressed and decoded outputs.
  [Disk reservation growth](WP1.md#preprocessing-disk-reservation-growth)
  Streaming output reservations use normalized FASTQ bytes. At 35 MiB
  of available disk, a 200,000-fragment CRLF pair decoded each mate once,
  down from three times. Median time fell from 4.85 to 1.68 seconds, with
  identical compressed and decoded outputs. Starting at the report's
  150-cycle allowance per mate brought the same result to 33 MiB, with
  median time falling from 4.80 to 1.68 seconds there.
  [FASTQ normalization measurements](WP1.md#normalized-fastq-bytes-in-preprocessing)
  [Report reservation measurements](WP1.md#initial-preprocessing-report-reservation)
  Preprocessing now admits the encoded gzip writes. The 125,000-pair
  CRLF fixture streamed at 12 MiB of physical free disk and the
  60,000-pair varied fixture streamed at a configured 15 MiB budget.
  Both matched the roomy controls and decoded each mate once.
  [Encoded disk admission](WP1.md#reserve-disk-for-encoded-preprocessing-output)
  Cold index admission now refuses an oversized loader before FASTQ sizing.
  At 152 and 160 MiB a 20,000-pair library went from two decoder opens to
  zero on refusal. At 176 MiB both builds reproduced the abundance digest
  with one decode per mate.
  Serial paired quantification now reclaims unused speculative capacity
  from the other mate and checks the revised allowance at its next refill.
  A 20,000-pair fixture with staggered long descriptions opened two decoders
  instead of six at 245–251 MiB, with matching abundance and request digests.
  [Serial paired allowance measurements](WP1.md#share-serial-paired-fastq-allowances)
  Concurrent mate readers can also reclaim unused capacity. A denied grow
  waits for the other reader to reach its refill boundary before trying
  again. At 300 MiB, the same fixture opened two decoders instead of six
  with two mapping threads and ran in a median 0.403 seconds instead of
  0.621, with identical digests.
  [Concurrent mate allowances](WP1.md#share-allowances-between-concurrent-mate-readers)
  A short pool-memory wait kept the FASTQ readers open when a competing
  claim could release capacity. The paired fixture went from five decoder
  opens to two with identical scientific digests. Sustained contention
  still uses exact sizing. [Live growth wait](WP1.md#keep-the-quantification-decoder-open-during-short-memory-contention)
  Preprocessing shares the same wait after draining older batches. Under
  brief pressure the paired fixture used two decoders instead of six, with
  identical requests, trimmed reads, and QC. Sustained pressure still
  uses exact sizing. [Preprocessing live growth](WP1.md#keep-preprocessing-readers-open-during-short-memory-contention)
  Both stages now use `resources.wait_seconds` for the live growth wait.
  With a two-second budget and a competing claim held for 500 ms, all six
  revised paired trials opened each FASTQ once and matched the previous
  build's outputs. Expired waits can still lead to exact sizing.
  [Configured live growth](WP1.md#use-the-configured-fastq-growth-wait)
  Preprocessing now tries a compact one-batch reservation before waiting
  for memory. A held claim blocked the wider startup request for a
  12,000-pair fixture throughout the run. The smaller request streamed both
  mates and reproduced both gzip payloads and the QC report.
  [Startup reservation under contention](WP1.md#fit-preprocessing-startup-to-live-capacity)
  Streaming compares read identifiers and lane boundaries with one rolling
  digest per mate. The buffered scanner and streamed checks share line and
  decoded byte accounting. The `micro-ci` counter gate passed.
  [Streaming read validation](WP1.md#keep-fastq-pairing-proof-in-fixed-memory)
  Buffered download validation shares the mapper's LF record parser and
  copies only paired identifiers. On 250,000 paired 100-base fragments, median
  loopback download time fell from 2.531 to 2.328 seconds. Download requests
  and payload digests matched. [Buffered validation](WP1.md#validate-buffered-fastq-records-without-copying-lines)
  Streaming and exact-sized readers share bounds checks. Preprocessing
  holds one copy each of the observed and admitted shape. Five paired
  trials matched output digests and reservations.
  [Shared bounds checks](WP1.md#share-fastq-bounds-checks)
  A paused mate now exposes its pending prefix so the next growth decision
  accounts for both readers before deciding whether exact sizing can help.
  A 20,000-pair fixture with long descriptions on both mates reported the
  same resource refusal after two decoder opens instead of four.
  [Paired growth stalls](WP1.md#account-for-both-mates-when-growth-stalls)
  Paired readers now release a large refill allowance once the mapper
  consumes it. A 20,000-pair fixture with staggered 8 MiB descriptions
  streamed at 276 MiB, down from a 300 MiB tested minimum, with identical
  abundance and request digests. The same-pair fixture streamed at 284 MiB.
  [Consumed FASTQ scratch](WP1.md#release-consumed-fastq-scratch)
  Parallel mapping bounds enlarged sequence buffers by each mate's decoded
  volume. A 24,000-pair fixture with late 17,000-base reads streamed at
  310 MiB, where the earlier build refused memory. At 512 MiB, peak
  reservation fell from 502.3 to 411.5 MiB with matching scientific digests.
  [Packed FASTQ measurements](WP1.md#bound-packed-fastq-allocations-by-decoded-volume)
  Counting only the additional allocations each parser can hold let a
  24,000-pair library with a late increase from 700 to 1,000 bases on R2
  stream in a 240 MiB pool. The previous build refused it there. At 255 MiB
  both builds matched scientific digests and the run reserved 12.6 MiB less.
  [Parallel parser memory](WP1.md#account-for-live-parallel-parser-allocations)
  Serial mapping now reserves one batch per mate and the largest old arena
  that can coexist during growth. A 24,000-pair long-read fixture streamed
  in a 190 MiB pool that the earlier build refused. At 201 MiB, the mapping
  reservation fell by 10.7 MiB with matching scientific digests.
  [Serial mapper memory](WP1.md#bound-packed-memory-for-serial-mapping)
  Parallel preprocessing now limits the number of records in each batch.
  At 128 MiB a dense short-read fixture went from five decoder opens to
  two, and a mixed-length fixture streamed at 116 MiB with identical
  trimmed files and QC to the baseline at higher capacities.
  [Preprocessing batch record limits](WP1.md#limit-records-per-preprocessing-batch)
  Preprocessing now reclaims reservations for unread bytes when the next
  record needs more capacity. A fixture with a late 65,536-base mate went
  from six decoder opens to two at 150, 152, and 154 MiB, with identical
  trimmed FASTQ and QC digests.
  [Streaming admission retry](WP1.md#reclaim-unused-streaming-capacity-during-preprocessing)
  Preprocessing also reclaims unused record and sequence capacity from
  both mates. A fixture with staggered long reads reduced decoder opens
  from six to two at 163 and 166 MiB with matching output digests.
  [Paired capacity retry](WP1.md#reclaim-speculative-capacity-across-preprocessing-mates)
  Reclaiming speculative memory uses the observed fragment count. A
  five-pair fixture with million-byte mate descriptions at 101 MiB
  used two decoder opens instead of six with matching trimmed reads and QC.
  [Observed fragment counts](WP6.md#count-observed-fragments-when-reclaiming-preprocessing-memory)
  Reclaiming speculative memory also uses the observed bytes per mate.
  Two asymmetric fixtures went from six to two decoder opens at 92 MiB,
  and a third streamed at 88 MiB where the earlier build refused.
  [Per-mate volume](WP6.md#bound-preprocessing-batches-by-each-mates-observed-bytes)
  Preprocessing also caps live record storage by the library's fragment
  count across the whole batch window. All 96 successful matched trials
  used one decode per mate and preserved QC and compressed reads.
  [Record storage calibration](WP6.md#cap-preprocessing-record-storage-across-all-batches)
  When the observed prefix alone exceeds the exact admission allowance,
  preprocessing reports resource refusal in the streaming attempt. At
  four tested limits from 157 to 162 MiB, the staggered paired fixture
  used two decoder opens instead of four.
  [Early resource refusal](WP1.md#refuse-impossible-preprocessing-prefixes-before-sizing)
  Preprocessing can start with one batch and grow from the first record when
  larger initial claims fail. A small gzip reads once at 108 MiB. At
  104 MiB an impossible run reports resource refusal without decoding.
  [Tight preprocessing measurements](WP1.md#authenticate-fastq-at-the-consuming-stage)
  The native summary metadata allowance now leaves 28 MiB more memory
  available with equivalent batch settings. The short-pair fixture
  streamed at 81 MiB and the late 65,536-base fixture streamed at 85 MiB.
  Each matched its roomy control and decoded each FASTQ once.
  [Summary metadata calibration](WP6.md#size-preprocessing-for-native-summary-metadata)
  Bounding decoded batch bytes by the record limit let four 18,001-pair
  fixtures stream in 80 MiB with two threads and 84 MiB with four, one
  MiB below the earlier passing capacities. All 28 successful revised
  runs opened each FASTQ once and matched the recorded results.
  [Short-batch measurements](WP1.md#bound-short-fastq-batches-by-their-record-limit)
  Keeping a minimum record length per mate let preprocessing stream
  three asymmetric libraries at 80 MiB after earlier admission refusals.
  The late-description pair went from six decoder opens to two at 97 MiB,
  with matching trimmed gzip files and QC. At 94 MiB it still used exact sizing.
  [Asymmetric batch bounds](WP1.md#bound-paired-preprocessing-batches-by-each-mates-shortest-record)
  Preprocessing also releases consumed decoder scratch from growth estimates
  and starts compact when the wide window leaves little room. Both long-
  description fixtures went from six decoder opens to two at 94–96 MiB
  and streamed at 92–93 MiB, where the earlier build refused admission.
  [Decoder scratch measurements](WP1.md#reuse-decoder-memory-after-consuming-a-long-fastq-record)
  Preprocessing now returns oversized decoder scratch to the shared pool
  after handoff. A live competing claim obtained 4 MiB more than was
  available at the decoder peak. The long-description fixtures ended with
  12 MiB smaller engine reservations and matching trimmed gzip files and QC.
  [Preprocessing scratch release](WP1.md#return-consumed-preprocessing-scratch-to-the-shared-pool)
  Preprocessing returns drained batch memory before waiting for a larger
  record. In six paired trials with a competing process, the engine
  returned about 9.3 MiB, kept both readers open, and preserved trimmed
  reads and QC. At two intermediate capacities the same fixture still
  needed a streaming retry.
  [Preprocessing batch release](WP1.md#return-drained-preprocessing-batches-before-waiting)
  A paused reader now also releases capacity for unread records while
  retaining the batch and decoder work already in memory. With 96 MiB
  initially free and an early 4 MiB description, the fixed-capacity
  fixture used two preprocessing decoder opens where the previous build
  used four. The downstream abundance and trimmed payloads matched.
  [Early-record wait](WP1.md#return-unused-input-volume-during-preprocessing-growth)
  Before a live growth wait, preprocessing now also releases scratch from
  consumed refills. A serial long-description fixture returned 12 MiB
  and went from four decoder opens to two at five starting capacities
  from 102 to 118 MiB, with matching trimmed reads and QC. Three tighter
  settings still used one retry.
  [Stalled decoder measurements](WP1.md#return-consumed-decoder-scratch-before-waiting-for-growth)
  Preprocessing now reserves its observed prefix and retries directly in
  a compact streaming batch. Three single-end cases dropped from three
  decoder opens to two, with matching trimmed reads and QC.
  [Streaming retry measurements](WP1.md#replace-the-preprocessing-sizing-scan-with-a-streaming-retry)
  Quantification also retries directly from a reservation for the observed
  prefix. Sustained memory contention can still reopen a decoder. The
  retry uses the same index, thread count, cache and scientific request.
  [Quantification retry measurements](WP1.md#replace-the-quantification-sizing-scan-with-a-streaming-retry)
  Pools with multiple idle CPU slots now fit the optional match cache
  around live memory claims. At 148–156 MiB initially available, nine
  paired trials went from four decoder opens to two with identical
  requests and abundance digests.
  [Multiple-slot cache measurements](WP1.md#fit-the-match-cache-to-live-memory-with-multiple-cpu-slots)
  Cache planning also uses live memory when another worker holds a CPU slot
  and the mapper's requested slots are free. Nine contended paired trials
  at 148–156 MiB decoded each mate once and reproduced the scientific results.
  [Active CPU cache measurements](WP1.md#fit-the-match-cache-when-another-worker-holds-a-cpu-slot)
  The cache planner checks for competing claims in the catalog version
  query. Each of three single-worker `micro-ci` pairs saved 18 catalog
  statements, and the contended trials kept one decoder open per mate.
  [Pool inspection comparisons](WP1.md#check-for-competing-claims-before-inspecting-the-pool)
  Unstranded quantification returns consumed record scratch at the next
  refill. A competing claim obtained 4 MiB while the first decoder stayed
  open. The paired cohort with a large first record ended with a roughly
  6 MiB smaller reservation for that run. Across both cohorts the
  scientific requests, abundance digests, and FASTQ summaries matched.
  [Shared pool scratch release](WP1.md#return-consumed-quantification-scratch-to-the-shared-pool)
  Sharing the fixed process allowance let two mappers overlap at 420 and
  448 MiB with one decoder open per FASTQ. At 480 and 512 MiB, where both
  builds overlapped, peak reservations fell by 64 MiB. The requests and
  scientific outputs matched across all measured capacities.
  [Shared mapper allowance](WP1.md#share-the-fixed-process-allowance-across-quantification-workers)
  For all six `micro-ci` libraries in a 512 MiB pool, median wall time fell
  from 2.09 to 1.50 seconds across three paired debug trials. Peak RSS rose
  from 126.6 to 200.2 MiB and all six abundance digests matched.
  1.4 **done** for path-based gzip output. The vendored reader and open
  writer API request are in `docs/adr/0002-upstream-requests.md`.
- 1.6 scheduler **done**. Workers signal completion. The dispatch pass reads
  run states, QC, generation heads, and source job observations as sets.
  Reconciliation rechecks each attempt under run exclusion. The synthetic
  and real-read worker sweeps and index determinism check are in WP1.md.
  A selected-head query uses the complete project/group/subject index.
  SQL lookup for 200 requested heads in a 50,000-head catalog fell from
  5.156 to 0.400 ms, with the same ordered results.
  Reference builds use their admitted CPU budget. Quantification defaults
  to two mapping threads per run based on the public yeast sweep.
  Status, scheduler progress, and QC reconciliation read the metadata
  needed to check sample identity. Settled status used six fewer SQLite
  statements and peaked at 42.2 MiB instead of 111.3 MiB on a 1,024-run
  catalog with 64 MiB of notes. All nine paired JSON reports matched.
  [Status progress measurements](WP1.md#read-the-metadata-needed-for-progress-and-qc-reconciliation)
  The scheduler now reads QC decisions for pending work and waits for
  completion when all local CPU slots are full. Median statements fell
  from 22,689 to 21,928 for 48 paired libraries, with matching requests,
  trimmed reads and abundances.
  [Paired scheduler runs](WP1.md#read-qc-decisions-for-pending-scheduler-work)
  Reference capture reads saved settings and the selected registration in
  one catalog snapshot. All three warm runs used 72 fewer statements for
  24 libraries and retained the same outputs.
  [Reference capture measurements](WP1.md#capture-the-reference-selection-and-settings-together)
  Startup now validates references during count recovery only when it
  has counts to inspect or restore. It saved exactly 192 statements for
  96 queued libraries. All fresh requests and payload digests matched.
  [Count recovery measurements](WP1.md#validate-references-during-startup-for-runs-with-counts-to-recover)

### Phase 2 — Kernels
- 2.1 dense, parallel import **done**: dense indices, one validity predicate,
  parallel decoding (3x), and technical replicates pooled in memory (no private
  TSV, no re-parse; values are the same f64s the TSV round trip produced).
- 2.2 DESeq2 threads **done** (bit-identical across thread counts, verified).
- 2.3 correlation tiles **done**. Network matrices load directly into one
  flat allocation, and their rows prepare in parallel. Parallel output
  bookkeeping, symmetric top-k, and blocked products preserve the exact
  edge values. Exact all-pair p-values use the reference kernel. The
  `block_rows` default is 256 (owner decision; 2.94 s versus 3.59 s).
  Separate 20,000 × 500 scale trials measured Bicor at 10.107 s with serial
  bookkeeping, 6.587 s with parallel bookkeeping and wide tiles, and 3.760 s
  after symmetry. The edge tables were byte-identical.
  The four native mincorr methods share tile dispatch and keep triangular
  evaluation for overlapping squares. Eight trials matched their edge
  digests and tile statistics at both tile widths.
  [Native tile measurements](WP3.md#use-mincorrs-symmetric-kernels)
- 2.4 **done**. Module neighbours use symmetry and connectivity is computed
  within each module. Graph preparation and PCA borrow rows and use one
  admitted worker pool. Peak RSS fell from 63.8 to 47.4 MiB at 4,000 genes
  and 500 samples before the PCA change. Residualisation reuses the transposed
  basis and row, coefficient and fitted-value buffers. All three scaled
  adjustment fixtures matched their previous output digests. Module PCA forms
  one Gram product and solves the smaller eigenproblem.
  The 60-gene, 2,000-sample kernel took 1.47 ms versus 6.37 s and the original
  R and WGCNA oracle tolerances hold. Fresh module computation validates its
  inputs as it loads them and shares matrix inspection with the network. The
  `matrix-ci` replay matched 15 output digests and used 16 fewer SQLite
  statement starts. [Details](WP2.md#module-input-loading-and-residual-work-buffers)

### Phase 3 — Science
- 3.1 real-data oracles and concordance **done**. Pinned R 4.6.2/DESeq2 1.52.0 fixtures for
  unpaired and cell-blocked airway data. The cell-blocked Wald results and
  independent filtering show discrepancies (WP3.md). The 22-vs-30 GTEx
  design gates Wald and likelihood-ratio results. RNAA matches R tximport
  rounded counts in all three modes on four C++ kallisto yeast abundance files.
  The per-column report includes exact R missingness reasons, test-statistic
  rank correlations and significance changes for all three real-data panels.
- 3.2 large-group regime **done**. RNAA uses the rsdeseq2 0.5.0 replacement
  workflow for cells with at least seven replicates. Both test types match
  the pinned R results on the GTEx panel, with 22 refits.
- 3.3 typed options **done**. Configuration and CLI parsers use enums
  and parse correlation output and gene-set specifications at load time. The
  correlation request retains its original string syntax (ADR 0003).
  Gene selection carries the parsed selector through resource planning and
  execution. Configuration load and selection use the same regex limits.
  [ADR 0034](../../docs/adr/0034-bind-parsed-gene-selection.md)
  Configuration loading rejects unsupported resolver providers and download
  methods with the same typed configuration error as invalid analysis options.
  An explicit resolver field list requires run and study accession fields
  and rejects duplicate or malformed names.
  Export selections, lineage groups, and metadata conflict policies are
  validated by the CLI parser before opening a project.
  Zero top-k fails at config load and argument parsing. Module tuning flags
  require a GMT path on the command line. Transfer deadlines, reference line
  limits, and trash retention are checked against their runtime bounds.
  Formula source checks and the correlation offset policy apply at config
  load and before CLI overrides can create jobs. Custom reference settings
  require both input paths. GENCODE preset and release validation shares the
  parser used by reference resolution. Covariates and estimability are
  checked against the samplesheet and the fitted design. Invalid likelihood-ratio
  designs are rejected during request preparation, before hashing or importing
  abundance data.
  Invalid contrast definitions fail before recovery. An unestimable contrast
  fails before import and preserves the contrast list for the previous DE head.
  DE, normalization, and correlation select the head and record the effective
  model settings in one catalog transaction, including DE contrasts when
  relevant. A rejected model preserves the settings of the selected result.
  Request decoding uses typed transform, count mode, adjustment, method,
  and output settings while preserving stored spellings. Both correlation
  adjustment modes validate the memory limit at load time. Configured
  reference and correlation paths reject embedded NUL bytes.
- 3.4 DE options **done**. Independent-filtering alpha at 0.05 and 0.20,
  four fold-change threshold alternatives, and likelihood-ratio tests with
  a reduced design are implemented. Opt-in ashr shrinkage was compared with
  R on both unpaired airway contrasts. The DE manifest distinguishes sample
  size factors from centred summaries of length offsets.
- 3.5 edge statistics **done**. Edge t-test p-values use residual degrees of
  freedom. Correlation revision 9 computes exact all-pairs Benjamini–Hochberg
  q-values with admitted scratch for large runs.
- 3.6 modules **done**: configurable neighbours, chaining warning, ORA as the
  primary table with global BH, preranked `padj_global`, opt-in deterministic
  SNN Louvain validated against networkx and planted partitions.
- 3.7 defaults **done**: decisions 7 and 8; decision 5 kept the behaviour and
  made it explicit (`corr.model` documented as the nuisance model separate from
  `deseq2.design`, CLI help, a log line naming the removed model on every run);
  `refs.ensembl = "latest"` is pinned in `rnaa.lock.toml` and a different later
  resolution stops with both releases named. The user agent already carries the
  package version.
- 3.8 smart inputs **done**. Fresh normalisation and DE run cohort QC with
  median peer correlation, robust sample flags, PCA associations with metadata
  outside the design, condition and per-contrast study confounding, and
  expression checks for declared sex with human and mouse presets. The DE
  manifest records the evidence. Quantification records sample orientation
  and paired fragment lengths. Automatic mode applies strong directional
  calls and explicit directional settings warn on conflict. Public
  stranded and unstranded yeast runs exercise both outcomes.
- 3.9 outputs **done**. `rnaa export --format h5ad` compresses sample
  matrices with Deflate and has been verified with AnnData 0.13.4. Linux CI
  checks R and Python native readers and the compressed H5AD projection.
  `rnaa report` generates the per-export Markdown report. The native reader
  supports bounded Deflate chunks. Native counts and dense correlations use
  Deflate within the bounded index size. Export admission uses the logical
  shape and label extents. Top-k and threshold edge tables and their annotation
  sidecars also use Deflate within the bounded index size. The producing
  stages must be rerun to export old TSV-era numerical results. `rnaa report
  --project` writes `reports/project.md` from sealed results and current run QC,
  with verified mapping rates, cohort diagnostics, contrasts, enrichments and
  recorded software and reference versions.

### Phase 4 — Structure
- 4.1 **done**. The allowance target is met. `StageCtx` carries project
  paths, the job catalog, effective settings, the resource pool, and the
  owning fence through DE, correlation, shared quantification and publication,
  preprocessing publication, and export. `ProjectCtx` creates resource owners
  and carries project handles before resource admission.
- 4.2 **done**. Single-implementation traits removed. With
  converted inputs gone, the correlation ladders collapsed to one entry point
  each (including `preflight_adjustment`, `adjust_matrix`, `prepare_residualization*`,
  model-input, gene-selection and preparation-plan rungs: 16 functions removed).
  The follow-up removed the DE convenience wrapper, one import trampoline
  and two unused module wrappers. Adjustment has one estimator for both input
  encodings. Correlation execution and request reconstruction each use a
  single fenced implementation. Current exports
  pass their owning fence through DE and correlation request reconstruction.
  Module enrichment uses one configuration type and carries the resolved
  degrees of freedom in its preflight plan. The R oracles and exact output
  checks passed. [ADR 0033](../../docs/adr/0033-module-analysis-configuration.md)
  Transcript import uses one typed entry point for single runs and technical
  replicates. DE keeps its model's biological sample order.
  [ADR 0035](../../docs/adr/0035-typed-transcript-import.md)
  Reference planning and exact correlation adjustment share the bounded
  external merge. Correlation shares filtered metadata preparation and the
  row-heap update across both tile directions. This pass removed 70 production
  Rust lines and passed exact scientific output identity.
  Publication, historical reuse, inspection and cleanup share one sealed
  registration validator. Correlation TSV uses the common output allowance,
  and shared DE and correlation use the bundle's memory check.
  Generation reuse, binding and historical selection each take one explicit
  fence, and fresh and historical publication share the job-scope rule.
  Native quantification uses `QuantIndexGroup::quantify` for the CLI, tests
  and index benchmark, with an owned generation, a frozen request and
  resource reservations. The CLI and calibration probe also use the same
  native preprocessing entry point with a generation, frozen input digests,
  and resource reservations.
  Quantification closes each job once before retention, saving six SQLite
  statements on six-library `micro-ci` with matching request and output digests.
  Preprocessing and bypass use the generation directory directly. On
  `micro-ci`, fresh preprocessing and quantification opened 117 SQLite
  connections, down from 141, with matching trimmed reads, abundance and
  request digests.
  Project generation pins use the filesystem lock directly. On `micro-ci`,
  this reduced median SQLite connection opens from 99 to 35 for
  quantification alone and 117 to 41 with preprocessing. The abundance
  digests matched. Generation status reports current lock contention.
  [Generation lock measurements](../../bench/baselines/2026-11-24-generation-project-locks.json)
  Quantification reuse and analysis/export use one current-result verifier that
  decodes the sealed producer manifest once. Warm quantification and fresh DE
  each save six SQL statements on `micro-ci`. Strict export saves 11–13.
  Native quantification binds its request and input lineage before the first
  manifest write. Reference binding stays in admitted publication.
  Local DE and correlation reuse parse metadata from their verified seals.
  When sealed files had fresh HFS+ timestamps, `matrix-ci` reuse hashed
  7.6% fewer bytes for DE and 18.2% fewer for correlation.
  Residualized correlation passes the verified model source into generation
  selection. On `matrix-ci` it starts seven to eight fewer SQLite statements
  for both current and historical reuse.
  Generation history streams bounded inventories in one query. Lineage
  inspection of 384 retained generations starts 384 fewer statements and
  emits identical JSON.
  Publication and lineage verification check all inputs from one producer
  against a single seal. On six-library `micro-ci`, both fresh DE and
  verified lineage started 14 fewer SQLite statements. Median lineage time
  fell from 30.8 to 27.5 ms, and the outputs matched exactly.
  [Grouped lineage measurements](../../bench/baselines/2026-11-24-grouped-lineage-proof.json)
  Artifact listing joins retained-view associations to registrations. Text
  and JSON status for 512 paired runs each start 2,047 fewer SQL statements.
  Status for `micro-ci` after view migration starts 303 fewer, with identical
  output in every case.
  Correlation verifies execution and copy witnesses during the bounded
  publication inventory scan. Sealing and verification share the same tree
  walk, with typed refusals for changed payloads and exceeded limits.
  Native and shared DE carry numerical checksums through final admission and
  sealing. Shared analysis receipts decode and copy the same verified stream.
  An APFS `matrix-ci` comparison matched all eight numerical file digests.
  Direct checksums and manifest capture share one bounded file reader.
  Cleanup of a pair registered by MD5 hashed each FASTQ once. Registry
  retirement follows the selected generation and retains raw-input
  registration for the first download. The changes removed 98 Rust lines.
  Downloads use the admitted generation path, and native matrix readers use
  pinned files. The unused standalone download and copied HDF5 input paths
  were removed.
  Import, module and selection callers use the same fenced entry points.
  DE reads original abundance artifacts from its frozen request and retains
  scalar bounds during planning. Matrix, abundance, DE table and sparse edge
  readers share contiguous HDF5 dataset validation. Correlation reads the
  original matrix witness directly in selection, adjustment, and model
  preparation.
  Shared results use one fenced method for each read, copy and ownership
  transition. Resumption and final publication share source verification.
  Export admission reads registered outputs under the generation verifier's
  pin and reuses those records for HDF5 sizing. Design-checked `micro-ci`
  export issued 868 SQLite statements, down from 880.
  Cleanup scans committed seals and registrations together. Both cleanup
  previews returned the same reports with nine fewer SQLite statements.
  Binding receipts are verified once per cleanup graph capture. On
  `micro-ci` with twelve bindings, committed cleanup with no pending moves
  used 81 statements, down from 398. Unpublished preview used 86, down from
  147. Both reports matched across builds.
  TSV and HDF5 selection share a row-source interface. One `DesignContract`
  represents prepared and recorded models while keeping request digests
  compatible. Residualization and external header reads use admitted plans at
  their single preparation entry points. The earlier crate split reduced
  production physical lines in `rnaa-stages` from 23,642 to 9,377.
  Survey checks model covariates while reading metadata. Its table
  validators reuse row buffers and borrow gene identifiers. All 19 output
  digests matched across the dense `matrix-ci` trials.
  Single and bundled resource reservations share one retry loop. Fresh
  publication and retained views share one table of eligible artifact kinds.
  The two changes removed 22 Rust lines.
  Native matrix, DE table and abundance readers share the same contiguous
  UTF-8 string array. Matrix and table writers use one string encoder.
  This pass removed 15 Rust lines. All 35 format tests and 23 CLI integration
  tests passed, including exact scientific output identity on macOS ARM64.
  Native readers now share file pinning, metadata limits by read mode, and
  final identity checks. Matrix and sparse edge writers share disk-limit
  enforcement and append handling. [Native HDF5 reads and writes](WP4.md#native-hdf5-reads-and-writes)
  TSV planning and allocation-bounded reads share a fixed-buffer parser.
  The bounded pass took 35–42% less time in three in-memory cases, with
  identical decoded shapes and delivered bytes. Quantification and reuse
  share their result paths. Together these changes removed 59 Rust lines.
  [TSV admission and quantification paths](WP4.md#tsv-admission-and-quantification-paths)
  JSON, HDF5 and shared output budgets use one bounded writer.
  The refactor removed 16 production Rust lines and passed exact scientific
  output identity. [Bounded output writers](WP4.md#bounded-output-writers)
  Run, job and preprocessing QC queries share their column order. Selected,
  committed and reused generations decode inventories from bounded catalog
  rows. Status and lineage matched byte for byte on a 32-generation project.
  The batch removed 19 Rust lines. [Catalog row decoding](WP4.md#catalog-row-decoding)
- 4.3 **done**. Normalization, DE, correlation, quantification, preprocessing
  and references share a `Stage` runner for preparation and reuse, execution,
  and publication. A shared commit path seals and checks the result under the
  owned lease before the catalog transaction. Scheduler and reference wait
  policies retain their lease scopes. DE and correlation also share final
  admission, including the recheck after waiting and the atomic claim for
  suspended foreign source metadata. The CLI function-span audit found no
  production function over 120 lines. Analysis shares one policy verifier for
  fresh work and local reuse, and quantification checks its catalog policy
  once per transaction. Preprocessing and references retain input validation
  during publication admission and verify settings at execution and commit.
  Both correlation paths use one execution check after shared-result
  discovery. Shared copy verifies under its copy reservation. Fresh work
  releases the verification reservation before selection and adjustment.
- 4.4 **done**. Job leases use `JobStage`, and analysis stages declare
  typed outputs for native and shared publication. Resolve, download,
  extraction, preprocessing, quantification, external count import,
  references, DE, correlation and module enrichment write typed manifest
  fields. Shared publication uses typed updates and reads the fields it
  verifies through typed projections. Export and survey serialize versioned
  manifests and validation proofs. Report and current-export checks read
  typed projections of previously published provenance. DE and the report
  share one cohort-diagnostics schema, and project reporting reads the
  requested fields directly from the sealed manifest.
  Native preprocessing records runtime telemetry in its sealed manifest.
  Two independently preprocessed projects reproduced six QC reports and
  14 scientific requests. The second project reused DE and correlation.
  [Stable QC evidence](WP4.md#stable-preprocessing-qc-evidence)
  Export admission and writing share the native output format mapping.
  Survey and strict export require the DE generation's canonical `vst.h5`.
  [ADR 0032](../../docs/adr/0032-native-export-formats.md)
- 4.5 **done**. Commands read user-owned `rnaa.toml` and record effective
  invocation settings in the catalog. `rnaa.lock.toml` holds the reference
  pin, and `rnaa run` uses the correlation parser's defaults.
  Initialization publishes new settings atomically and respects an existing
  destination. The former in-place TOML edit path and its direct dependency
  were removed. The lockfile hash changed, which is part of scientific
  request identities for stages that record the locked dependency set.
  [ADR 0023](../../docs/adr/0023-user-owned-configuration.md)
- 4.6 **done**. `rnaa-storage` owns the catalog, generations, shared store,
  leases and resource pool. Its SQL implementation is crate-private. The
  CLI uses its read-only catalog inspection API. `rnaa-analysis` builds,
  tests and benchmarks without SQLite. `rnaa-stages` owns the project-backed
  analysis adapters, and `rnaa-ingest` owns accession resolution, download,
  extraction, preprocessing, quantification and reference preparation.
  Crates inherit workspace lints. The safe library crates forbid unsafe
  code.
  [ADR 0024](../../docs/adr/0024-catalog-independent-model-fitting.md)
  [ADR 0025](../../docs/adr/0025-ingest-crate-boundary.md)
  [ADR 0026](../../docs/adr/0026-storage-crate-boundary.md)
- Text and JSON status share one set of catalog observations and query active
  eligibility in bulk. With 512 runs and preprocessing enabled, each format
  used 1,033 fewer SQL statements. Both debug sweeps reproduced all six output
  digests.
  Warm status now identifies download and QC work in bulk. With 5,000
  resolved runs and no registered reads or reports, SQLite statements fell
  from 105,073 to 75 and median command time from 12.75 to 0.58 seconds.
  The 512-run preprocessing-enabled fixture fell from 11,849 to 76 statements.
  Both builds printed identical status JSON in each fixture.
  Generation publication scopes and batches registration retirement. The
  debug `matrix-ci` DE and `micro-ci` quantification runs used 12 and 24
  fewer SQL statements respectively, with matching numerical payloads.
  Strict DE export uses the lineage proof from ordinary seal verification.
  The debug `micro-ci` fixture used 1,282–1,284 SQLite statements, down from
  1,394–1,395, with matching table digests.
  Generation cleanup reuses the catalog graph and verifies the live payload
  in one inspection. On a ten-generation `matrix-ci` project it halved seal
  opens and payload directory opens during preview. Preview and apply each
  used 28 fewer SQLite statements, with identical reports and receipts.
  Analysis and ingest share view budgeting and owner finalization.
  Batch analysis publication takes one project pin, locks every digest
  before preparing blobs, and checks simultaneous disk promises.
  Fresh DE skips speculative request building when its stage history is empty.
  Reuse and admitted execution use the same request constructor.
  DE fits use the abundance and annotation paths from the frozen request.
  They also use its validated model and contrast weights. Three paired
  `matrix-ci` trials matched the scientific request and seven output digests.
  Fresh and shared DE manifests derive input checksums from those witnesses.
  Request sizing and capture require an external declaration to select TSV.
  Numerical export requires native HDF5. Shared correlation copies only
  the registered selection and recomputes when the selected matrix lacks its
  current artifact kind. Both rejection fixtures matched the numerical
  digests and preserved the original shared source.
- 4.7 **done** for the 0.4 cutoff (owner: no pre-epoch compatibility). Deleted legacy lineage
  import, `storage migrate-formats`, every converted-representation read path
  and the `rnaa-core` representations subsystem (about 19,000 lines with
  tests), TSV-era quant payload reading, the quant request revision-3
  projection and the R-era `VST_RDS` kind. The shared ownership importer
  and receipt verifier are retired. Earlier catalogs retain archived import
  receipts. Current collection preserves holds on previously unindexed files. Generation
  readers require native lineage, and export verifies it through the normal
  seal and ownership checks. Catalog open skips the legacy normalized metadata
  repair scan. Run readers use the normalized rows alone, and registration
  stops serializing a second metadata copy. A 50,000-run job-list probe
  of the earlier startup change fell from 35.52 to 3.04 ms, with
  identical output. Run registration stopped duplicating download metadata and
  reuses prepared statements. A synthetic 5,000-run refresh fell from 430 to
  269 ms and saved 241 bytes of duplicate fields per run. Writable upgrades from earlier
  project schemas and their run-progress lock were removed. The Rust runtime
  and `status` drop the archived run analysis labels, and the catalog guards
  preserve ingest progress and reject those old writes. New projects skip the
  retired representation tables. Worker recovery searches the indexed lease
  deadlines and omits the pre-lease recovery scan. Three paired debug runs
  of `status` with 128 unexpired attempts used 390 fewer SQLite statements.
  The unreleased
  codec scratch writers, maintenance commands, and startup recovery are gone.
  Storage usage accounts for retired scratch as unindexed project storage.
  Preprocessing no longer adopts files from an unsealed output directory.
  The CLI reuses sealed generations or publishes fresh results.
  Project initialization installs the schema and its SQLite format markers in
  one transaction. The current catalog requires `RNAP` version 1. Earlier
  projects need their producing build to export results.
  [ADR 0038](../../docs/adr/0038-initialize-the-current-project-catalog.md)
  Shared stores initialize at schema 6. Publication, cleanup, and accounting
  require the current schema and application identity. Fresh empty-store status
  used 30 SQLite statements at schema 6, 32 at schema 5, and 41 before the
  direct initializer. The schema-6 catalog is 16 KiB smaller than schema 5.
  [ADR 0039](../../docs/adr/0039-initialize-the-current-shared-catalog.md)
  SRA extraction uses one owned execution reservation across freezing,
  probing, and streaming. Removing the standalone adapter and qualifying
  its remaining cases through the owned workflow cut 289 Rust lines.
  See `docs/adr/legacy-inventory.md`.

### Phase 5 — Tests
- 5.1 **done**. 5.4 covers correlation invariance and exact sparse outputs,
  residualisation, module score orientation, import, length offsets, selection
  against a full sort, and FASTQ preflight and one-pass mapping against an
  independent record parser. Generated cases now exercise completed DE offsets,
  exact Kendall and Hellcor symmetry, and the tied PCA sign rule. Hellcor
  version 12 evaluates each pair in ascending input row order and mirrors
  its coefficient. [ADR 0002](../../docs/adr/0002-upstream-requests.md#mincorr)
- 5.2 Generation tests share project creation, output registration, and
  successful commit fixtures. Both quantification recovery passes use the
  same locked ownership check. The batch removes 142 Rust lines.
  Migration and recovery tests also share scientific snapshots and file
  checks, removing 51 Rust lines.
  [Scientific snapshots and result fixtures](WP5.md#share-scientific-snapshots-and-result-fixtures)
- 5.3 Edge adjustment tests use a closed-form BH example for tied and
  unwritten pairs. A larger fixture checks exact probabilities across
  memory, disk, and multi-level merges.
- 5.5 **done**. Test sleeps go through the lint-enforced wait helper. Storage, SRA,
  analysis, reference, and export recovery tests use an injected clock.
  Analysis, generation, storage cleanup, and reservation crash workers
  signal readiness over a pipe and park until killed. HTTP fixtures signal
  cancellation and deadline completion across threads. Download recovery
  tests advance the lease after the CLI observes the old owner, and the
  mock SRA decoder waits on a FIFO. Download origin tests signal request
  progress, and the native streaming crash test verifies descendant shutdown
  through a FIFO. The remaining fixed-delay fixtures use lock refusal, socket
  and FIFO handoffs, or observed process exit. Shared-result tests synchronize
  on admission denial. Resource-pool contention fixtures use channel and pipe
  handoffs to verify refused and granted claims across threads and processes.
  Guardian startup and concurrent fork fixtures report readiness over their
  control sockets. Silent native fixtures block on FIFOs.
  Shared-copy and retained-view crash fixtures signal the durable handoff
  directly. The project-open fixture observes the maintenance lock before
  checking catalog upgrades. The late writer test uses Unix sockets.
  Correlation selection and adjustment tests wait for explicit admission
  refusal and worker completion signals.
  Five CLI contention fixtures receive the actual admission or producer wait
  trace through a pipe before checking active claims and catalog ownership.
  The remaining shared-result log waits and the named analysis and export
  admission waits also use those traces.
  Download storage tests use the capacity wait trace. The service retry
  case verifies its 30-second idle interval through an injected wait and
  finishes in 1.40 seconds, down from 32.67. Restarted quantification defers
  work for the observed dependency until its exact attempt resolves,
  preserving prior counts on cancellation or failure.
  Download restart and SRA fixtures now receive owner and capacity traces
  through the same child-process reader. The origin signals when it has
  paused the HTTP response body.
  The extractor fixture uses FIFO readiness and the writer's close signal for
  early failures. Its preflight failure check fell from 5.52 to 0.70 seconds.
  HTTP crash workers report the durable resume offset through a pipe before
  parking. The live-service cleanup test waits for the download batch to join.
  In-process DE, correlation, projection, and quantification publication
  tests receive the actual capacity refusal over a channel.
  Loopback and guardian fixtures wait for socket readiness. Reference planner
  cancellation and crash tests wait for reservation and sort-run events.
  Whole-command recovery tests wait for HTTP retry after the partial body is
  committed to the checkpoint, then verify the exact saved byte count.
  Reference and input publication share their wait fixtures. The combined
  capacity and blob test reads the charged time at the phase transition and
  checks the typed resource refusal. Shared catalog initialization and
  download shutdown now signal their actual waits. In-process analysis and
  quantification publication tests observe resource waits through the same
  thread-local channel. The shared helper also
  paces the real HTTP deadline fixture. Process exit and lock observations
  use bounded polling where the OS supplies no readiness signal.
- 5.6 **done** for the Rust workspace. Typed conditions cover cancellation, resource refusal,
  invalid configuration, selected input changes, and malformed FASTQ
  records, lane layouts, gzip streams, and transcript-to-gene tables.
  Artifact readers, CSV consumers, and native mapping preserve conditions
  across reader errors. CLI integration tests use the optional
  `--metrics-json` report to check all five conditions. Reused DE model
  design and recomputed correlation tests compare decoded content.
  Correlation metadata retries on typed allowance refusals. Quantification,
  DE, and correlation publication tests check typed input changes after
  admission. Export and survey tests check typed mismatches in cohort, QC,
  reference, model, and reconstructed request inputs. They also distinguish
  invalid selections and resource refusal. Resource and numerical oracle
  tests decode the native sparse edge tables. Correlation producer checks
  and project reports now expose typed verification failures. The metadata
  admission tests distinguish cancellation, input changes, and resource refusal.
  Model preflight and normalization report invalid input for confounded designs,
  missing metadata, and cohorts with too few eligible samples. The scientific
  library uses the same error conditions as the CLI without depending on storage.
  The download storage gate reports typed capacity and path-identity failures.
  Analysis reuse tests check generation and request identities in the catalog.
  Correlation selection and adjustment tests distinguish changed inputs,
  cancellation and disk refusal. The selected-row reader preserves a typed
  cancellation through its I/O layer. Malformed text matrices report
  `InvalidInput` through both correlation paths.
  Extraction and generation reuse tests check typed reservation, deadline,
  and request-scope failures. Cleanup tests check the configuration error
  for missing custom references with both cleanup schedules. Normalization
  records the typed input change for excluded count runs.
  Download, reference and count publication preserve `InputChanged` when
  their source or scientific settings change. Download and reference checks
  read the configuration through the owning fence and its admitted byte limit.
  Changed analysis inputs and scientific settings now report `InputChanged`
  through the shared-result and model admission paths. Extraction-source
  revalidation distinguishes changed settings or inputs from resource refusal.
  Correlation model tests distinguish changed table shapes from capacity
  refusal using typed errors.
  Annotation, module admission, and correlation publication also assert the
  typed conditions. Conflicting metadata for a biological sample is invalid input.
  An unusable dispersion fit reports `InvalidInput`. Strict export reports
  `InputChanged` when native quantification is stale or has unresolved lineage.
  Resolution distinguishes invalid accession selectors and filters from
  changed cohort selections and conflicting samplesheet edits.
  Preprocessing and quantification preserve typed conditions in run failure
  events. Resource tests check those conditions for each run, and QC reuse
  compares the decoded report.
  Adjustment tests distinguish invalid designs and changed models. Native
  matrix, sparse-edge and bounded JSON output limits report resource refusal.
  CLI fixtures check run failure events for missing mates and aggregate
  FASTQ limits.
  Native readers and historical reattachment preserve `InputChanged` for
  verified payload and catalog changes. Quant index reuse and payload
  publication tests assert it for a changed reference or destination.
  Ingest override tests distinguish parser rejection and invalid
  configuration. Missing download inputs report `InvalidInput`, and
  storage refusal keeps its condition in the recovery event.
  Correlation input tests distinguish invalid metadata and selection
  destinations from changed admitted tables. Sparse estimate overflow and
  output byte limits report resource refusal.
  Correlation and module preflight use typed input, configuration, capacity,
  and cancellation failures. Excessive formula expansion reports a resource
  refusal, and frozen model changes report `InputChanged`. The top-k
  resource test compares decoded labels and exact values across run shapes.
  Native-process tests assert typed cancellation, deadline, RSS, and
  child-reaping failures and read authenticated exit codes. Archive discovery
  tests check typed cancellation and capacity failures. Sparse edge export
  compares decoded rows.
  Retained-view admission and HTTP capacity tests check typed input changes,
  cancellation and resource refusal, including the catalog byte limits.
  Matrix readers distinguish invalid data from changed admitted inputs.
  Managed lineage and shared reuse distinguish unsuitable paths, missing
  producer proof, and metadata growth. Job catalog replacement reports
  cancellation. Tests check typed failures through readers and writers and
  verify that ownership and existing outputs survive refusal.
  Reference planning distinguishes malformed source files, decoded-size
  limits, and changes to admitted inputs. Reference pins, SRA tool and
  output checks, and shared blob contention also report typed failures.
  Metadata publication validates project ownership and reports typed
  table, receipt, and writer failures. The tests compare decoded rows.
  Job finalization preserves the original typed failure through analysis
  and ingest if recording the outcome also fails.
  FASTQ retention now reports `InputChanged` for missing or changed inputs,
  incompatible producer and consumer seals, and selection changes before
  authorization. Tests confirm that refusal records no pruning evidence.
  Frozen requests, reused DE metadata, correlation input and output checks,
  strict export, reporting, extraction, payload publication, input bindings,
  and reversible file cleanup now preserve the relevant typed conditions.
  Tests distinguish stale evidence, bad data, cancellation and resource
  refusal, and check that earlier outputs and cleanup records survive refusal.
  All 192 focused tests passed, including exact scientific output reproduction.
  Formatting and strict Clippy passed for the four affected packages.
  Doctor reports typed catalog and configuration failures. Cleanup reports
  typed contention, unavailable restore targets, and changed files. The
  metadata refresh and shared correlation fixtures check decoded TSV fields.
  [Diagnostic and cleanup tests](WP5.md#diagnostic-and-cleanup-conditions)
  The final pass checks typed failures and compares decoded DE, size-factor,
  and sparse edge exports. All 107 selected tests passed.
  [Failure classification and decoded exports](WP5.md#failure-classification-and-decoded-exports)
- 5.3 **done** for the three named self-oracles (independent closed-form and
  normal-equation expectations; two test-only implementations deleted).
- 5.2 shared fixtures **done**. `TestProject` initializes projects and
  builds named run cohorts, deterministic abundance fixtures, and mock
  reference layouts. CLI fixtures also share command launch, resource waits,
  paired projects, published output paths, table readers, and recovery diagnostics.
  Ingest fixtures share run records across download, preprocessing,
  quantification, publication, and extraction.
  Repeated six-line windows fell from 18.7% to 2.5%
  (`scripts/duplication.py`, 396 of 16,016 normalized lines), meeting the 5%
  target. The current audit counts 197 of 15,350 normalized lines (1.3%).
  [Shared typed-model and publication fixtures](WP5.md#share-the-typed-model-and-publication-test-fixtures)
  Import oracles and ingest tests share matrix comparisons, FASTQ rollback
  assertions, and a QC report fixture. This removed 69 Rust lines.
  [Import and ingest fixtures](WP5.md#share-import-oracle-comparisons-and-ingest-fixtures)
- 5.7 **done**: per-crate line coverage in the CI summary and an offline 3,200-read public yeast
  fixture in the workspace test suite. Checks span quantification, DE,
  correlation and export.

### Phase 6 — Docs and process
- Two-page README, `ROADMAP.md`, `docs/glossary.md`, `CONTRIBUTING.md`,
  ADRs, network-filesystem detection: **done** (`a0133dc`, `fa9c443`).
- Resource-estimate calibration **locally verified on the documented fixtures**.
  `bench/calibrate.py` checks peak <= admitted <= 8 x peak.
  The phase index links the active reservations to their measurements.
  [Phase evidence](WP6.md#active-phase-evidence)
  A 16-library, 8-million-fragment `reads-cohort` run passed from
  authenticated download through strict export. All six commands fit their
  recorded peak reservations. Independent checks reproduced the directions
  of 400 planted DE effects and all 40,000 exported Pearson coefficients.
  The first run hashed 1.145 GB of FASTQs in each downstream command.
  The sealed digest handoff reduced all three warm replays to zero FASTQ
  hash bytes and reproduced all 19 export digests.
  [Larger workflow qualification](WP6.md#qualify-the-16-library-download-to-export-workflow)
  [FASTQ digest replay](WP6.md#reuse-sealed-fastq-digests-during-downstream-checks)
  The pinned public paired SRA fixture matched all 430 ENA pairs. Warm QC
  hashed zero FASTQ bytes and explicit lineage verification hashed all
  444,926 extracted bytes. The paired CLI mutation regression required
  preprocessing after a same-size edit and preserved the selected counts.
  [SRA digest replay](WP6.md#reuse-sealed-sra-extraction-digests-during-qc)
  The 200-library run mapped 9,999,798 of 10 million fragments. Its revised
  correlation claims fit within eight times measured RSS in all four
  replays, with the same requests, correlation output digests and 19
  strict export digests. The public yeast run identified an oversized
  quantification claim and edges from floating-point projection of
  constant VST rows.
  [Synthetic workflow](WP6.md#exercise-the-download-to-export-workflow-with-200-libraries)
  A fresh version 2 project matched all earlier numerical exports, and
  all six commands met the memory bound. Its quantification took 288.5
  seconds versus 181.2 seconds previously. The timing difference remains
  unresolved. [Version 2 replay](WP6.md#replay-the-200-library-workflow-on-project-catalog-version-2)
  [Public workflow](WP6.md#exercise-the-full-public-yeast-libraries-through-strict-export)
  A fresh version 2 yeast project passed strict export and all six memory
  bounds. All eight abundance files, ten DE exports, and the revision 14
  Pearson edge table matched their qualified digests.
  [Yeast version 2 replay](WP6.md#replay-the-public-yeast-workflow-on-project-catalog-version-2)
  Bounding ordinary counting by the distinct intersections in the index
  lowered the public workflow's quantification reservation from 3,443.1
  to 747.2 MiB. All six revised commands met the memory bound. The revised
  build remapped the eight libraries within a 1 GiB pool and matched all
  abundance digests from the paired remap trials.
  [Quantification admission](WP6.md#bound-quantification-memory-from-index-intersections)
  Correlation revision 14 eliminated 87,602 Pearson edges involving
  exactly constant VST rows. Every nonconstant adjusted row matched
  bit-for-bit. The revised set of defined pairs changed the BH-adjusted
  p-values for 21,338 retained edges. Strict export required recomputing
  correlation and passed after the revision 14 run.
  [Revision 14 replay](WP6.md#replay-the-revision-14-constant-row-correction)
  The first calibrations corrected an under-counted edge-statistics term and a
  reference-build reservation 20-25x the peak (54 GB for a 93 MB transcriptome,
  now 6 GB against a 2.4 GB peak). The DE reservation was 9-29x its peak
  (the 200-sample benchmark planned 36 GB and could not run on a 32 GB machine);
  it reached 3.9-5.7x. The full GENCODE 48 reference fits a 24 GiB pool
  at one and eight threads. The eight-thread claim fell from 30.79 to 23.15 GiB,
  with identical reference digests across builds.
  Scaled local and shared reference builds now also check the publication
  phase. The 320,000-transcript shared build previously reached 233.0 MiB
  RSS against a 206.4 MiB reservation. Charging the resident memory held
  after the build brought all 12 macOS and Ubuntu publication checks into
  bounds at 1.58–3.50× peak RSS. Reference requests and payload digests
  matched across builds and platforms.
  [Reference publication calibration](WP6.md#publish-local-and-shared-references-under-the-measured-memory-allowance)
  The local reference probe covers five reservations. The 20,000-,
  80,000-, and 320,000-transcript cases compare requests and five payloads
  across local and shared projects. The separate remote source probe
  samples cached input verification at 8, 32, and 96 MiB. All six phase
  and process checks met the memory bound and used one MD5 and one
  SHA-256 pass over each input.
  [Reference phase calibration](WP6.md#measure-all-six-reference-preparation-phases)
  [Remote source verification](WP6.md#calibrate-cached-remote-reference-verification)
  The current probe caught retained build memory being released before
  publication work on 320,000-transcript references. After fixing the
  release order, all 36 local and shared reference checks passed, with
  identical requests and payload digests. The same batch restored the
  paired quantification phase probe at one and eight threads.
  [Current calibration](WP6.md#check-current-quantification-and-reference-admission)
  Likelihood-ratio fits on 12, 48, and 96 samples reserved 3.95–4.37× peak
  RSS. Each published five HDF5 outputs that matched its catalog digests.
  [Likelihood-ratio calibration](WP6.md#likelihood-ratio-fits)
  The newer estimate for Cook's replacement and cohort QC stays between 6.05x and 7.37x
  across four benchmarks. Batch-sized abundance import charges cut the
  96-sample normalization reservation from 2,264.9 to 1,996.3 MiB.
  The three normalization cases passed at 3.88–6.13× peak RSS, with
  matching scientific requests and matrix digests. Counting normalized genes
  from the verified map lowered the 96-sample claim from 1,995.5 to 970.7 MiB.
  The 12-, 48-, and 96-sample runs preserved their request and matrix digests
  and fit at 3.06–3.90× peak RSS. [Gene-count calibration](WP6.md#count-genes-before-reserving-normalization-memory)
  Pooling technical
  replicates within the consuming batch cut admission from 542.5 to 319.7 MiB
  at one thread and from 544.4 to 350.8 MiB at four threads in a 48-run
  cohort. All request and matrix digests matched.
  The ashr fit now grows
  the existing claim from the actual mixture dimensions. A 48-sample case
  refitted 24 genes and reserved 816.9 MiB at 5.17× peak RSS. The current
  quantification probe includes index loading and measures fasterp in a separate process.
  Quantification phase sampling adds 18 passing mapping and publication
  checks across three dataset sizes. Every run decoded each FASTQ once.
  The two larger fixtures exposed thread-dependent fragment-length sampling
  in kallistors. Current comparisons verify that the recorded sampling
  thread count is the only request field that differs across thread counts.
  [Quantification phase calibration](WP6.md#measure-mapping-and-publication-reservations-separately)
  The cold-load probe now checks the combined index and run reservation
  before mapping starts. All eight loads passed, including automatic strand
  inference and the two-million-pair libraries. All 40 quantification
  phase checks passed and every FASTQ was decoded once.
  [Cold index phase calibration](WP6.md#check-the-cold-index-reservation-before-mapping-starts)
  Abundance fitting releases the equivalence-class lists after preparation.
  The isolated 524,288-class probe used 46.0 MiB less live heap and
  reproduced every numeric result. The two `micro-ci` runs matched all
  request and abundance digests.
  [Fitting memory calibration](WP6.md#release-equivalence-classes-once-abundance-fitting-prepares-its-work)
  FASTQ capture now accounts for process RSS. The quantification scan pins
  its resident index when it shares the process allowance. All 16 active
  preprocessing phase checks and eight quantification phase checks passed,
  with matching scientific outputs and one decoder open per input per stage.
  [FASTQ capture calibration](WP6.md#account-for-resident-memory-during-fastq-capture)
  The mapper estimates sequence buffer growth from its initial capacity. Fasterp
  budgets serial and threaded processing separately and grows the threaded
  reservation when shorter records increase batch density. All eight isolated
  `micro-ci` and `micro` measurements passed at 2.47–7.36× peak RSS. All four
  isolated `reads-large` probes passed at 2.80–5.93× peak RSS with the default
  disk headroom. The revised fasterp record allowance passed five isolated
  probes at 2.21–5.04× peak RSS. The owned probe reserved 134.0 MiB against
  a 34.8 MiB peak for 10,000 paired fragments, with both compressed outputs
  matching. The quantification probe now records the actual
  peak reservation in the pool. All six positional quantification measurements
  passed at 1.89–4.30× peak RSS. The eight-thread yeast claim fell from
  1,509.3 to 689.3 MiB, with the same inferred orientations, abundance digests
  and decoder counts. All four Ubuntu ARM64 quantification and preprocessing
  probes passed at 1.70–4.23× peak RSS, and the six abundance digests matched
  macOS. Positional preflight charges for decoded bitmap
  cardinality. It refuses a 113 KiB bitmap that would expand to 2 GiB under a
  512 MiB limit. With 256 inactive runs, sizing publication to the target run
  cut the reservation from 1,158.9 to 113.4 MiB. The overall claim fell to
  1.81× peak RSS. Quantification could publish under a 352 MiB budget and
  reproduced the same request and abundance digests. With 256 inactive runs,
  active-cohort metadata sizing cut the largest normalization claim from
  1,203.6 to 197.7 MiB and correlation from 2,286.2 to 149.6 MiB. Both
  commands completed in a 768 MiB pool with matching request and output
  digests. Custom-matrix correlation now reads only inactive sample identity
  fields. With 256 inactive runs, peak reserved memory fell from 2,276.6 to
  144.1 MiB with matching request and edge digests. The export probe
  measures TSV, CSV, and AnnData. Native sample matrix exports size their
  projection from the authenticated matrix layout. All 12 synthetic cases
  meet the memory bound. The 200-sample TSV estimate fell from 2,704 to
  150 MiB (WP6.md).
  Additional native fixtures at 16.9 and 527.3 MiB pass all six TSV, CSV and
  AnnData runs. Peak RSS for TSV and CSV stayed near 39 MiB at both source
  sizes. The larger AnnData export peaked at 796.5 MiB under a 2,324.2 MiB
  reservation.
  Native transcript and DE table exports size their working buffers from
  bounded windows and string widths. All six TSV/CSV cases fit at
  2.25–2.27× peak RSS. The largest measured DE export fell from 176.1 MiB
  to 87.4 MiB and the 20 table digests matched across the builds.
  Native sparse correlation exports size record buffers from the longest
  decoded row. The million-edge reservation fell from 1,289.5 to 129.9 MiB
  with peak RSS below 39 MiB. Batched TSV inspection and reusable record buffers
  reduced the revised million-edge export from about 1.87 to 1.42 seconds in
  debug runs. All six output digests matched.
  Correlation edge annotation now budgets retained strings and hash table
  growth separately. The largest 96,000-gene fixture's claim fell from
  487.0 to 257.2 MiB. All four native sidecars matched byte for byte,
  and the revised claims ranged from 3.36× to 4.67× peak RSS.
  Combined exports and stratified surveys pass all 12 cases at 12–96 samples.
  The dense survey reservation fell from 650–674 MiB to 215–241 MiB, with
  all 156 table and summary digests matching.
  Strict external-matrix exports use the sample headers and bounded metadata
  for admission. The largest TSV fixture fell from 830.3 to 203.1 MiB and
  native HDF5 fell from 479.9 to 203.5 MiB. Matching outputs and request
  proofs were recorded in all 18 runs.
  [External matrix calibration](WP6.md#strict-export-of-external-matrices)
  Scaled exports and surveys now check both inspection and write memory
  alongside the OS process peak. All 54 phase checks on 27 cases passed,
  including TSV, CSV, and AnnData from a 527 MiB native source. The full
  matrix probe reuses available disk by removing each verified output
  before starting the next format.
  [Export phase calibration](WP6.md#measure-export-and-survey-reservations-separately)
  Sparse edge exports now size admission from the reader's chunk index
  bounds and fit in a 128 MiB pool. TSV and CSV matched all six prior
  output digests through one million rows. The largest write claim fell
  from 129.9 to 121.8 MiB.
  [Sparse edge export calibration](WP6.md#size-sparse-edge-export-from-the-native-chunk-index)
  The native download probe now covers one worker with single-end, paired-end,
  and line-limit FASTQs. All five debug cases fit at 1.97–2.35× peak RSS.
  The expanded probe covers shared multi-lane downloads and fresh and reused
  archive blobs. Sizing publication from the actual receipt lengths cut the
  16-lane claim from 577.6 to 145.9 MiB. All nine debug cases fit at
  1.70–4.76× peak RSS. [Download receipt calibration](WP6.md#multi-lane-and-shared-download-publication)
  The download harness now measures active prefix scanning, transfer,
  verification, publication and storage inspection. All 62 phase checks
  fit at 1.27–4.35× peak RSS and all 10 whole-command checks passed.
  [Download phase measurements](WP6.md#check-memory-during-each-download-phase)
  Owned extraction with the qualified xsra binary used 641 MiB per archive,
  down from 1,153 MiB. Its sampled process-tree peaks were 149 and 210 MiB.
  At 384 retained generations, scoped extraction metadata reduced the fresh
  reservation from 812.0 to 641.6 MiB and the reuse reservation from 236.6 to
  65.8 MiB. All six paired fresh and reuse probes fit at 3.04–4.39× peak RSS.
  Downstream extraction-source capture and revalidation reserved 74.0 MiB
  at all three history depths. At 384 generations the claim fell from
  244.8 MiB and fit at 4.33× peak RSS. FASTQ digests and seals matched.
  The phase probe caught publication releasing memory before returning CPU.
  After correcting the order, 74 phase checks across 20 single-end and
  paired-end runs fit at 2.72–4.81× peak RSS. Pinned FASTQ digests and
  retained history matched through 384 generations.
  [Extraction phase measurements](WP6.md#measure-extraction-and-source-checks-by-phase)
  Export and project report planning now measure catalog documents by their
  stored byte lengths and look up retained views only for selected generations
  and their ancestors. On a synthetic catalog with 20,000 unrelated views,
  ten planning calls fell from a median 131.5 to 7.8 ms. Peak planner-process
  RSS fell from 34.1 to 7.6 MiB and the calculated limits matched.
  [Measurements](../../bench/baselines/2026-11-23-scalar-metadata-planning.json)
  The expanded retained-history probe passed all 18 runs across both pinned
  archives. At 384 generations, source validation for the 28 MiB archive
  reserved 73.8 MiB and fit at 4.34× peak RSS.
  Project reports use one catalog reservation for analysis and quantification.
  Both report modes display the PCA and cohort diagnostics recorded by DE.
  The two `matrix-48` debug export reports fell from a median 277 to 83 ms.
  All five cases fit at 2.94–4.90× peak RSS, with matching normalized Markdown
  digests. The empty project reservation fell from 192.6 to 64.5 MiB.
  Project and export reports now stream DE rows and bound the retained
  ranking by `--top`. At 192,000 transcripts, median project peak RSS fell
  from 58.3 to 33.1 MiB and the reservation from 340.9 to 198.6 MiB.
  All 36 paired reports reproduced the same Markdown bytes.
  [Streaming report measurements](WP6.md#stream-differential-expression-in-reports)
  Module enrichment now budgets the permutation engine's score block and
  per-pathway tallies. With 2,048 pathways and 10,000 permutations, the
  release claim fell from 715.0 to 93.0 MiB against a 15.0 MiB peak.
  All three cases fit at 4.18–7.01× peak RSS and preserved all 18 table digests.
  The full correlation command now accounts for memory retained after
  adjustment and enrichment. The 48 MiB metadata case passed preparation,
  modules and network execution where the prior reservations fell below
  measured RSS. All 20 phase checks passed and 50 scientific payloads matched.
  [Module phase calibration](WP6.md#calibrate-module-enrichment-in-the-correlation-command)
  Retained-view preview, migration, and verification fit at 2.53–5.81× peak
  RSS at 1, 32, and 384 sealed generations. The largest verification claim
  fell from 520.0 to 178.4 MiB with matching project and shared payload digests.
  The native gene-selection probe covers inspection and writing at 4,096 to
  65,536 genes. All six measurements fit at 4.10–5.34× peak RSS. Native
  output sizing cut the largest disk reservation from 1,333.75 to 37.50 MiB.
  All three selected matrices matched byte for byte.
  Residual adjustment against prepared designs fits at 3.75–6.71× peak RSS
  across six probes. The 2,048-sample, 128-coefficient case fell from 279.1
  to 177.1 MiB. All three adjusted matrices and model JSON digests matched.
  Custom-matrix correlation with wide metadata fits at 4.03–6.54× peak RSS
  across four CLI probes. The largest simultaneous claim fell from
  1,035.6 to 443.2 MiB. All 16 design, matrix, edge, and metadata digests
  matched. [Calibration results](WP6.md#correlation-metadata-and-model-preparation)
  Separate metadata and model phase samples extend the probe to 1,024 samples.
  All nine revised claims fit at 2.24–7.19× peak RSS. At 1,024 samples the
  largest claim fell from 1,526.6 to 566.1 MiB and the pipeline completed
  under a 768 MiB pool. All three scientific requests and 12 payload digests
  matched. [Phase measurements](WP6.md#calibrate-correlation-metadata-and-model-preparation-by-phase)
  Native Ubuntu ARM64 passed all nine correlation and all four normalization
  phase checks. The 1,024-sample metadata reservation fit at 6.81× peak RSS.
  [Linux calibration](WP6.md#verify-the-preparation-estimates-on-native-ubuntu-arm64)
  Shared DE and correlation reuse now fit at 3.67–7.38× peak RSS across
  12-, 48-, and 96-sample cohorts. At 96 samples, the largest DE reservation
  fell from 446.1 to 410.0 MiB and correlation from 392.2 to 298.9 MiB.
  All six scientific requests and 26 payload digests matched.
  [Shared reuse calibration](WP6.md#shared-de-and-correlation-reuse)
  The expanded harness covers dense correlation and residualized correlation
  with module enrichment. All 12 cases passed at 3.67–6.16× peak RSS. The
  96-sample shared DE reservation fell from 382.1 to 280.1 MiB after removing
  the allowance to decode the already finalized DE manifest. All 12 requests
  and 71 scientific payload digests matched.
  [Expanded calibration](../../bench/baselines/2026-11-24-shared-network-reuse-calibration.json)
  Shared quantification, DE and correlation release the completed copy claim
  before suspending the source. Quantification and DE had previously dropped
  the process allowance during that handoff. The new probes passed all 72
  phase checks and reproduced the scientific outputs across the paired builds.
  [Shared copy handoff](WP6.md#measure-the-shared-result-copy-and-release-handoff)
  Shared DE and correlation validation also reuse the fixed process allowance
  held by the source. All 12 inspection claims fell by 64 MiB after accounting
  for source claim differences, and the runs matched 71 scientific file digests.
  [Shared inspection measurements](WP6.md#charge-the-process-once-during-shared-analysis-validation)
  Benchmark and integration-test setup read transcript metadata once per
  cohort. The 48-sample benchmark setup went from 39.40 to 31.89 seconds,
  with matching declarations and downstream DE and correlation digests.
  [Cohort setup measurements](WP6.md#read-the-external-quantification-index-once-per-cohort)
  The probe now samples publication RSS separately. Correlation carries
  producer digests into publication, and the module cases saved 0.74–0.98 MiB
  with matching requests and 117 scientific output digests across 12 pairs.
  Fresh DE at 96 samples exposed a 162.2 MiB claim against 266.9 MiB RSS.
  Charging memory retained after fitting brought the repeated fit into bounds
  at 393.1 MiB reserved and 262.1 MiB RSS, with matching scientific outputs.
  [Publication measurements](WP6.md#measure-publication-separately-from-analysis-execution)
  Dense correlation now has its own publication calibration. At 1,536 genes
  and 8,192 samples, the claim rose from 80.4 to 162.0 MiB against a 147.2 MiB
  peak. The four paired runs matched their requests and eight matrix digests
  and saved one full input hash pass each on APFS.
  [Dense publication measurements](WP6.md#account-for-retained-memory-after-dense-correlation)
  Fresh top-k correlation now charges the 64 MiB process allowance once in
  model preparation, request verification, adjustment inspection and
  residualization. All 18 phase measurements met the RSS bound, and all
  three scaled cases preserved their exact requests and output files. The
  512×128 case published under a 128 MiB pool that the previous build refused.
  [Correlation phase measurements](WP6.md#charge-correlation-process-memory-once-in-each-phase)
  Export admission now uses the native reader's chunk-index bound and shares
  that allowance across validation and projection. All 26 phase checks and
  13 process checks passed. A normalized TSV exported in 128 MiB, and strict
  export with a 60,000-row external HDF5 input finished in 136 MiB. Both pools
  had previously refused the export. Matching scientific digests were verified.
  [Export admission measurements](WP6.md#reuse-the-native-reader-allowance-across-export-and-validation)
  Complete shared results now size source inspection from the requested
  generation, the currently selected generation, and its direct dependencies.
  Across six paired libraries, the largest quantification claim stayed
  at 151.6 MiB through 384 unrelated producer requests, down from
  956.5 MiB at that depth. All six abundance digests matched.
  [Source sizing calibration](WP6.md#shared-source-catalog-sizing)
  Publication plans size known columns directly and reuse cached length
  queries. On `micro-ci` this saved 126 median SQLite statement starts per
  quantification command with matching abundance digests.
  [Catalog sizing for publication](WP6.md#catalog-sizing-for-publication)
  Run-scoped preprocessing publication cut the claim from 1,211.0 to
  155.3 MiB with 256 inactive runs. The full command completed in a 512 MiB
  pool. Trimmed FASTQ, abundance and request digests matched.
  [Preprocessing publication calibration](WP6.md#preprocessing-publication-with-inactive-runs)
  Preprocessing publication now charges for the source actually being
  verified. The eight-lane shared download case fell from 172.6 to 94.9 MiB
  against 51.8 MiB sampled publication RSS. A registered-input workflow
  completed under 144 MiB and reproduced the unrestricted scientific outputs.
  [Source publication calibration](WP6.md#size-preprocessing-publication-from-the-actual-source)
  Quantification carries its input witnesses through final publication. The
  64-lane reuse case cut the combined publication claim from 237.9 to 186.0
  MiB. A 64-lane local run published under a 128 MiB pool and reproduced the
  unrestricted result and lineage.
  [Count publication calibration](WP6.md#publish-counts-using-the-producers-input-witnesses)
  Long-read preprocessing sizes its summary report independently of read
  length. At 262,144 bases per mate, the reservation fell from 8,980.8 to
  788.8 MiB against 360.2 MiB peak RSS. All five scaled cases met the
  memory bound and matched the QC and trimmed output digests.
  [Long-read calibration](WP6.md#long-read-preprocessing-memory)
  Active-size download inspection now streams wide directories through the
  depth limit. At 61,440 file paths, macOS peak RSS fell from 53.8 to
  32.3 MiB. All six scaled APFS and ext4 inspections passed at 1.54–2.01×
  peak RSS and verified the exact logical byte count.
  [Active-size calibration](WP6.md#active-size-inspection-before-download)
  The download resume probe samples the prefix-verification phase in a
  new CLI process. Its previous 16 MiB reservation covered about half of
  measured RSS. The 48 MiB allowance fits at 1.54× peak for three archives
  with 8–64 MiB saved prefixes. Each resume used the exact remaining HTTP
  range and matched its prior payload digest.
  [Resume scan calibration](WP6.md#account-for-resident-memory-during-download-resume-scans)
  Download verification reserves about 48 MiB against 36.6–36.9 MiB
  sampled RSS after HTTP transfer. All six fresh and offline cache cases
  met the revised allowance and matched 115 payload digests.
  [Download verification calibration](WP6.md#account-for-resident-memory-during-download-verification)
  Typed transfer receipts and digest-only reading of the completed manifest
  cut the 256-lane download publication reservation from 1,369.9 to
  228.9 MiB against 45.6 MiB RSS. All three paired layouts met the revised
  bound and matched 832 payload digests. The 256-lane run also completed
  in a 256 MiB pool with all 512 output digests matching.
  [Wide download publication](WP6.md#size-publication-for-wide-downloads)
  Scoping the publication estimate to the current run and the
  registrations it can replace cut the reservation from 586.7 to 73.8 MiB
  with a 4 MiB unrelated request. That case published in a 128 MiB pool
  and preserved the prior archive and unrelated request.
  [Download publication with retained history](WP6.md#scope-download-publication-to-the-current-run)
  Download publication reserved 73.64 MiB against a 38.78–39.75 MiB peak
  across four archive trials with up to 16 MiB of sample annotations.
  The 128 MiB FASTQ trial completed with the same request and payload
  digests as the earlier build at 1,024 MiB.
  [Ingest catalog projection](WP6.md#size-ingest-catalog-reads-to-the-fields-they-use)
  Archive discovery now skips unused JSON values and selects a public
  location as it reads the locations list. At 86,001 locations, median
  macOS peak RSS fell from 56.3 to 21.5 MiB. All seven scaled fixtures fit
  within the reservation on macOS and local Ubuntu ARM64.
  [Archive lookup calibration](WP6.md#archive-descriptor-lookup)
  Concurrent quantification and preprocessing now have a combined-pool
  calibration. All eight runs fit at 1.55–2.10× peak RSS across six-library
  cohorts of 20,000 and 200,000 fragments per library. Changing from one
  to four workers preserved requests, abundance, trimmed reads, and QC.
  [Concurrent ingest calibration](WP6.md#concurrent-quantification-and-preprocessing)
  Thirty-two paired-build trials then measured pools from 256 to 1,024 MiB
  with four serial workers or two two-thread workers. Every input decoded
  once per stage. Outputs matched and reservations covered peak RSS.
  [Tight-pool calibration](WP6.md#calibrate-concurrent-ingest-under-tighter-pool-limits)
  The calibration runner shares command setup across its 24 modes. All
  120 dispatch comparisons and six live memory probes passed. The change
  removed 61 Python lines.
  [Calibration command checks](WP6.md#share-calibration-command-setup)
  The normalization request probe samples the preparation phase separately.
  On a 1,024-sample design, the reservation fell from 971.2 to 419.7 MiB
  against a 69.4 MiB peak. All four comparisons matched their requests and 16
  matrix digests. [Request preparation measurements](WP6.md#size-normalization-request-preparation-by-live-allocations)
  Final publication on the same 1,024-sample fixture reserved 433.6 MiB,
  down from 894.0 MiB, against a 99.0 MiB peak. All four exact catalog
  requests and 16 matrix digests matched.
  [Publication measurements](WP6.md#size-streamed-analysis-publication-separately)
  Normalization now has measurements for all seven reservations on four
  scaled cohorts. Fitting uses 128 MiB less reservation per run. Publication
  inspection adds working space above the resident process and covered both
  sizes that previously exceeded it. All 28 revised phase measurements
  fit at 1.16–7.83× peak RSS. A 256-sample cohort published in a 192 MiB pool
  and reproduced its request and four matrices.
  [Phase measurements](WP6.md#measure-all-normalization-phases-and-charge-process-memory-once)
  Project reports budget the run and QC fields they display. The 1,024-run
  project with 32 MiB of notes reserved 74.0 MiB, down from 4,303.0 MiB.
  It completed in a 128 MiB pool and reproduced the exact Markdown.
  [Report row measurements](WP6.md#size-project-reports-from-the-run-table-they-print)
  The report probe now checks inspection and rendering independently, with
  release readings for the brief inspection. All 14 phases passed and the
  seven Markdown digests matched.
  [Report phase measurements](WP6.md#measure-project-report-inspection-and-rendering-separately)
  Reports with sealed analysis heads now reserve 64 MiB less for rendering.
  All seven fixtures fit a 128 MiB pool with matching Markdown digests.
  [Report rendering allowance](WP6.md#charge-the-process-once-in-project-report-rendering)
  Fresh correlation now has phase-level checks for source inspection,
  gene selection and publication inspection. Repeated local runs measure
  both cache validation reservations and verify the selected generation and
  its payloads. All 21 phase checks fit at 1.15–3.90× peak RSS on mincorr 0.4.0.
  [Correlation cache measurements](WP6.md#measure-correlation-selection-and-local-cache-reuse)
  Contrast fitting now measures all seven DE phases for Wald, likelihood
  ratio and ashr. The 200-sample fixture exposed an oversized inspection
  allowance. The revised estimate passes the 96-sample ashr case and
  reserves 251.3 MiB against 46.0 MiB RSS for isolated 200-sample inspection.
  [Contrast phase measurements](WP6.md#measure-contrast-fitting-by-phase)
  DE now includes resident reference-build memory in its request and fitting
  claims. The 96-sample rebuild replay passed every reference and DE phase
  check. The scientific request and five HDF5 digests matched.
  [Reference handoff measurements](WP6.md#cover-memory-retained-after-a-reference-rebuild)
  Correlation now covers memory left resident by the same repair in its
  early reservations, gene selection, adjustment, and annotation. All 76
  phase checks passed at 12 and 48 samples, with matching request and
  scientific file digests across four paired commands.
  [Correlation handoff measurements](WP6.md#cover-correlation-after-a-reference-rebuild)
  Shared DE and correlation also carry the resident memory into discovery,
  validation, copy, and publication. All 32 phase checks passed with
  matching producer and receiver digests. The quick calibration cuts the
  number of setup reference builds in half and completes in 43 seconds.
  [Shared repair measurements](WP6.md#reuse-shared-results-after-a-reference-rebuild)
  Cold quantification scans include memory already resident after a
  reference repair. Revised scans held 146.3 MiB against 116.1–116.5 MiB
  RSS. All 12 phase checks passed with one and two workers, with matching
  count files and one decoder per mate.
  [Cold scan audit](../../bench/baselines/2026-11-26-reference-quantification-scan-audit.json)
  The same repair allowance covers preprocessing capture, execution and
  publication. All ten pipeline phase checks passed, with matching
  scientific requests, trimmed reads and abundance files.
  [Preprocessing handoff measurements](WP6.md#carry-reference-repair-memory-into-preprocessing)
  Shared count reuse after repair passed all seven phase checks with zero
  readings above their reservation. A separate repaired normalization
  receiver passed all seven checks and matched its producer's four HDF5
  outputs.
  [Shared count and normalization measurements](WP6.md#share-counts-and-normalization-after-reference-repair)

## Definition of done (section 12): where it stands

- Benchmarks before/after with attributable changes: met for quantification, DE
  and correlation (tables above and in WP0–WP2).
- Counters: one hash pass per registered FASTQ byte, zero index digest bytes
  with a warm catalog, and zero private HDF5 copy bytes. Warm reference
  preparation checks qualified identities for all six sealed files and hashes
  the two custom inputs. The larger fixture read 17.74 MB fewer SHA-256 bytes.
  [Full reference digest reuse](WP1.md#reuse-digests-for-the-full-sealed-reference-bundle)
  Fresh and resumed
  project-local APFS download publication measures one hash pass per
  successful command. Fresh paired FASTQ and SRA downloads with the transfer
  cache on a separate APFS volume also meet that bound using a private copy
  before the local clone. Fresh and resumed HFS+ to APFS archive transfers
  use one pass when the APFS copy is admitted. Shared stores, low disk
  capacity and coarse-filesystem destinations can require extra passes.
  A fresh local archive control reproduced one hash pass on APFS and
  three on HFS+ over three trials per filesystem.
  [Archive hash counters](WP1.md#recheck-fresh-archive-hashing-on-coarse-timestamps)
  Commit checks the existing seal directly and rejects unexpected payload
  paths without reading their bytes. The paired archive trials matched
  scientific requests, digests and payload hash pass counts on both
  filesystems. [Sealed inventory verification](WP1.md#check-committed-payloads-directly-against-the-seal)
  Common quantification and
  preprocessing paths decode each FASTQ once. Single-end and paired-end gzip
  preprocessing also decoded each FASTQ once near a 20 MiB disk allowance
  by growing a smaller initial reservation. A 125,000-pair plain CRLF fixture
  now opens one decoder per mate at 25.39 MiB by sizing the initial promise
  from the pool's disk capacity. [Initial disk reservation](WP1.md#initial-preprocessing-disk-reservation)
  A temporary disk claim can also release capacity while a gzip write is
  pending. The paired regression completes the same preprocessing invocation
  with byte-identical output. [Output disk wait](WP1.md#keep-preprocessing-open-while-the-writer-waits-for-disk)
  A reader can also grow its memory with the disk bytes it already owns while
  a peer temporarily reduces disk capacity. The paired fixture completes with
  matching FASTQs and QC. [Disk credit during growth](WP1.md#keep-reserved-disk-capacity-when-fastq-buffers-grow)
  Paired quantification can grow its mapping memory against its held output
  reservation while both mates are active. The disk-pressure regression
  admits the larger record without enabling replay.
  [Quantification disk credit](WP1.md#use-the-held-output-reservation-during-quantification-growth)
  Sizing packed FASTQ buffers per batch halved decoder opens with two
  quantification workers in a 600 MiB pool. Separating worker stacks and
  runtime memory extended one-pass decoding to 512 MiB in that fixture.
  Reserving room for the packed buffers to grow extended it to 420, 448
  and 480 MiB on macOS and local Ubuntu ARM64. Both workers still run
  together at 512 MiB.
  [Streaming concurrency measurements](WP1.md#allow-for-packed-buffer-growth-before-starting-workers)
  A pool with room for only one mapper now also sizes the optional match
  cache against later packed read growth. Seven cases that previously
  exceeded 200–216 MiB completed with one decode per FASTQ. Three
  preprocessing refusals at 81–84 MiB skipped the exact sizing scan after
  retaining the observed minimum record length across both mates.
  [Tight-pool measurements](WP1.md#keep-fastq-growth-within-a-tight-single-mapper-pool)
  When an active decoder cannot grow its reservation under sustained memory
  contention, both stages can restart once with a claim for the observed
  prefix. Successful streaming attempts verify the bytes consumed by each
  decoder against the captured FASTQ digest at lane completion.
  Parallel preprocessing starts with smaller batches when existing claims
  leave little room for record growth. At 125 MiB free with two threads
  and 130 MiB with four, six paired comparisons went from four decoder
  opens to two with matching trimmed reads and QC results.
  [Sustained preprocessing contention](WP1.md#choose-compact-preprocessing-batches-under-sustained-memory-contention)
  Batch selection now shares the startup reservation transaction and
  reevaluates the available memory when admission waits. The comparison
  saved 9–80 SQL statement starts per run and preserved one decode per FASTQ.
  [Preprocessing batch admission](WP1.md#choose-and-reserve-the-preprocessing-batch-in-one-transaction)
  Parallel paired preprocessing accounts separately for the shared batch and
  writer buffers. It opened each mate once in all sustained-contention
  trials at 120 MiB free with two threads and 124 MiB with four. The previous
  build timed out with the competing claim held through retries.
  [Paired preprocessing memory](WP1.md#size-paired-preprocessing-for-shared-batch-buffers)
  Bounding the output writer's copy let paired preprocessing decode each
  mate once at 110 MiB with two threads and 114 MiB with four, where the
  earlier build refused. At 116 and 120 MiB it avoided reopening both mates.
  [Paired writer memory](WP1.md#bound-paired-preprocessing-writer-copies)
  Unstranded quantification now validates long descriptions and separator
  text without keeping the text in its mapping buffers. The paired fixture
  completed with one decode per mate at 128, 160 and 192 MiB with one, two
  and four threads, respectively. The previous build refused at those
  capacities. At two threads and 192 MiB both builds completed, and median
  peak RSS fell from 105.9 to 78.1 MiB with matching scientific outputs.
  [Streamed FASTQ descriptions](WP1.md#stream-long-fastq-descriptions-during-unstranded-quantification)
  Automatic, forward and reverse quantification now stream those fields as
  well. The strand sample stays within the first 1 MiB of normalized original
  input per mate. Eighteen paired cases that previously refused completed with
  one decode per mate, and the full-record trace control matched byte for byte.
  [Strand inference with compact FASTQ records](WP1.md#compact-fastq-descriptions-during-strand-inference)
  Matching 8 MiB mate identifiers now stream through the pairing check.
  Six previously refused trials passed at 128 and 176 MiB with one decode
  per mate and preserved the roomy reference outputs. A same-length
  identifier mismatch still refused publication.
  [Streaming mate identifiers](WP1.md#stream-long-mate-identifiers-through-the-pairing-check)
  Releasing excess quantification scratch before a live wait kept the
  original decoders open in 13 trials with a late long read, preserving
  exact abundance and FASTQ summaries. The three tighter settings
  still needed a retry when the competing claim depended on scratch
  being returned.
  [Quantification growth measurements](WP1.md#return-quantification-decoder-scratch-during-live-growth)
  When two live readers need more memory, the second can briefly wait
  for the first to finish resizing after it returns spare scratch. The
  reservation test confirms that both requests grow and the second reader
  keeps its original reservation.
  [Live memory handoff](WP1.md#hand-off-memory-growth-between-live-readers)
  Serial quantification now lends its CPU slot during a memory wait.
  A competing process could finish while the mapper kept both decoders
  open at 148, 152 and 156 MiB. All nine paired trials matched their
  abundance and FASTQ digests.
  [CPU contention measurements](WP1.md#lend-idle-cpu-during-serial-quantification-growth)
  With mixed read lengths, the serial mapper also returns unused
  mapping capacity to a peer waiting for memory alone. At 156 MiB
  it decoded each mate once in three paired trials. The original
  fixture and the two tighter mixed cases still required a retry.
  [Memory contention measurements](WP1.md#return-unused-mapping-capacity-during-a-serial-fastq-wait)
  Sizing the optional cache around active memory claims then kept both
  decoders open in all 18 updated trials at 148–156 MiB. The uncontended
  controls retained the configured cache. Both fixtures reproduced their
  scientific requests, abundance digests and FASTQ summaries.
  [Cache sizing measurements](WP1.md#fit-the-quantification-cache-around-active-memory-claims)
  When the competing claim arrived after serial quantification started,
  the paused reader returned its temporary allocation allowance. All
  nine trials at 148–156 MiB kept the original decoders open with the
  full 32 MiB match cache and reproduced the same abundance digest.
  [Paused quantification refill measurements](WP1.md#return-the-temporary-copy-allowance-while-serial-quantification-waits)
  Parallel quantification also returns the waiting reader's temporary copy
  allowance. At 175–177 MiB, all nine two-thread trials opened each FASTQ
  once with matching abundance, requests, and read summaries.
  [Parallel quantification measurements](WP1.md#return-the-temporary-copy-allowance-during-parallel-quantification)
  Automatic and explicit strand modes now return decoder scratch while
  retaining their admitted inference prefixes. All 22 revised contended
  runs opened each FASTQ once. Requests, orientation evidence, and abundance
  digests matched across all 70 runs.
  [Strand inference measurements](WP1.md#keep-fastq-readers-open-with-strand-inference)
  Returning a paused preprocessing refill's temporary allocation
  allowance kept both decoders open in all 12 paired trials at 82, 85,
  87 and 89 MiB. Each trial preserved the trimmed reads and QC report
  and saved one hash pass over the encoded input.
  [Paused preprocessing refill measurements](WP1.md#return-the-temporary-copy-allowance-while-a-preprocessing-refill-waits)
  Serial preprocessing lends its CPU slot while waiting for memory. A
  competing process used the slot and released its claim before either
  reader closed in all 12 trials at 82–102 MiB. Trimmed reads, QC and the
  scientific request matched.
  [CPU handoff measurements](WP1.md#lend-idle-cpu-during-serial-preprocessing-growth)
  Parallel preprocessing lends idle worker slots after draining the batch
  window. All 12 revised two- and four-thread contention trials kept both
  decoders open and matched their trimmed FASTQs and QC reports.
  [Parallel CPU handoff measurements](WP1.md#lend-idle-worker-slots-during-parallel-preprocessing-growth)
- R-oracle suite with real data and ten-per-group designs: airway and the
  GTEx 22-vs-30 sample design both use real counts.
- The larger positional `micro` control reproduced two abundance digests
  under one eight-thread request on the earlier binary. Its one- and
  eight-thread trials also showed numerical differences and sampled
  different numbers of fragment lengths.
  [Worker memory and scientific replay](WP1.md#quantification-worker-memory)
- Analysis crate without a database. Module detection and enrichment, gene
  selection, cohort QC, gene import, model design, DESeq2, correlation tiles
  and residual projection build and test without SQLite. The standalone
  benchmark also runs without a project or database (4.6).
- Function length. The latest Rust syntax-tree audit checked 3,103
  functions in crate `src` directories. Zero exceed 120 lines. Download
  reconciliation uses its typed worker cancellation source. The audit
  found zero closure-based cancellation fence constructors in production
  calls and no `too_many_arguments` allowances.
  [Preprocessing and cancellation](WP4.md#bound-preprocessing-functions-and-use-typed-download-cancellation)
- Input cleanup reuses verified receipts after recovery. On `micro-ci`
  with 12 receipts, applied cleanup used 111 SQLite statement starts instead
  of 209. Median debug command time fell from 23.73 to 13.64 ms with byte-identical
  cleanup and status JSON. [Cleanup receipt measurements](WP4.md#reuse-verified-cleanup-receipts-after-recovery)
- Model preparation and catalog initialization removed 104 Rust lines.
  [Model preparation and catalog handles](WP4.md#model-preparation-and-catalog-handles)
- Ingest publication and worker startup share their common transitions.
  The batch removed 57 Rust lines and reproduced 13 requests and 23 payload
  digests on `micro-ci`.
  [Ingest publication and worker startup](WP4.md#ingest-publication-and-worker-startup)
- Quantification, run, and cleanup commands share repeated option definitions.
  DE and correlation integration tests share producer race, wait, and retry
  fixtures. The batch removed 201 Rust lines.
  [Options and test fixtures](WP4.md#command-options-and-shared-analysis-fixtures)
- Unit tests for DE and correlation share project, lease, and input
  fixtures. Correlation captures typed module settings directly. Together
  with the resource-wait observer, the batch removed 82 Rust lines.
  [Unit fixtures and configuration capture](WP4.md#unit-test-fixtures-and-correlation-configuration-capture)
- Count recovery shares one planner, and export admission and writing
  share the projection rules. Ingest events and shared-store lock opening
  also use common code. The batch removed 62 production Rust lines.
  [Count recovery and export projections](WP4.md#count-recovery-and-export-projections)
- DE and correlation share copy admission, strict export shares its run
  snapshot, and storage and ingest share crash test helpers. The batch
  removed 220 Rust lines.
  [Shared copy admission and crash fixtures](WP4.md#shared-copy-admission-and-crash-fixtures)
- Storage cleanup shares directory validation and rename recovery. Resolver,
  download, and FASTQ tests share fixture setup. The batch removed 68 Rust
  lines. [Cleanup paths and ingest fixtures](WP4.md#cleanup-paths-and-ingest-fixtures)
- Extraction discovery, publication, and recovery share archive validation and
  lease handling. Extracted input consumers borrow the verified witnesses.
  The extraction and QC parser changes removed 52 Rust lines and passed
  80 focused tests including exact scientific output identity.
  [Owned extraction and read-source verification](WP4.md#owned-extraction-and-read-source-verification)
- Strict export and survey share their configuration checks at publication.
  Each command used 17 fewer median SQLite statements on `micro-ci` with
  matching output digests and validation proofs. Shared fixture changes and
  the export refactor removed 117 Rust lines in total.
  [Export and fixture checks](WP4.md#shared-export-checks-and-test-fixtures)
- Shared resource request constructors, correlation inspection planning, and
  filesystem detection removed 316 Rust lines. Quantification, DE, and top-k
  correlation reproduced selected request and output digests on `micro-ci`.
  [Resource request construction](WP4.md#shared-resource-request-construction)
- Ingestion and storage now share raw and trimmed FASTQ roles, and extraction
  and preprocessing construct verified file records from the same witness
  fields. The batch removed 86 Rust lines.
  [FASTQ roles and file witnesses](WP4.md#shared-fastq-roles-and-file-witnesses)
- Native HDF5 readers and writers share descriptor checks, chunk flushing,
  and ID validation. The batch removed 48 Rust lines and reproduced nine
  requests and 18 native HDF5 payload digests.
  [Native HDF5 reads and writes](WP4.md#shared-native-hdf5-reads-and-writes)
- Shared output registration, local publication disk planning, and
  scheduler state checks reuse common code. Download progress counts the
  chosen remote files. The batch removed 28 Rust lines and matched every
  scientific payload in two shared `micro-ci` workflows.
  [Publication and scheduler rules](WP4.md#shared-publication-and-scheduler-rules)
- Shared job labels, download publication checks, and FASTQ accounting
  removed 45 Rust lines across ten files.
  [Catalog and FASTQ staging cleanup](WP4.md#catalog-and-fastq-staging-cleanup)
- DE and correlation share one writer for scientific manifests. Generation
  publication and cleanup fixtures also share code. The batch removed
  35 Rust lines.
  [Publication and cleanup fixtures](WP4.md#publication-and-cleanup-fixtures)
- Quantification and preprocessing share FASTQ reader completion, recovery
  error handling, and admission test fixtures. The batch removed 111 Rust
  lines. [FASTQ reader completion](WP4.md#shared-fastq-reader-completion)
- Shared publication uses artifact links and the shared store's owner
  catalog. Removing the project blob mirror and consolidating ownership
  fixtures removed 153 Rust lines.
  [Shared catalog publication](WP4.md#retire-the-project-blob-mirror)
- The current project catalog omits the migration ledger, four run columns and
  an unused index. Empty projects use 20 KiB less catalog space. The batch
  removed 59 Rust lines. [Project catalog format](WP4.md#identify-the-current-project-catalog)
- Extraction uses the exact bytes written by its checked output stream to
  supply publication digests. Removing the second FASTQ parse and its
  extractor-specific validation path cut 91 Rust lines.
  [Extraction output verification](WP1.md#verify-the-extractors-written-fastq-bytes)
- Quantification fits the exact-match cache to the memory left by its
  initial streaming estimate. A 512 MiB configured allowance completed
  all six `micro-ci` libraries at 224 and 384 MiB with one decode per
  FASTQ. [Cache admission measurements](WP1.md#fit-the-match-cache-to-streaming-memory)
  The cache now leaves room for packed read growth when its configured
  allowance has already been reduced. Three previously refused cases
  completed at 256 and 272 MiB with one decode per FASTQ and identical
  scientific outputs. [Read-buffer growth](WP1.md#leave-room-for-packed-reads-when-fitting-the-match-cache)
- Cold index loading now counts the fixed process allowance once. With a
  prepared reference, default-cache `micro-ci` quantification completed
  in 144 MiB, down from 192 MiB among the tested limits, with all six
  scientific outputs preserved. [Cold index calibration](WP6.md#charge-the-fixed-process-cost-once-during-index-loading)
- Quantification now bounds the annotation-pair cache and the number of
  intersections that can yield classes on the unstranded counting path.
  Two 6,000-pair fixtures completed at 120 and 136 MiB with one decode per
  FASTQ and matching scientific outputs.
  [Annotation memory calibration](WP6.md#bound-mapping-memory-by-reference-annotations)
- Native and shared quantification write the final manifest once. Publication
  verifies the writer's digest and reads only the input lineage it needs.
  The batch removed 21 Rust lines and reproduced all six `micro-ci` requests
  and abundance digests. [Quantification publication](WP4.md#write-the-quantification-manifest-once)
- Shared result renewal uses one admission path. Count reconciliation
  restores registrations from the sealed digests. Project-row inspection
  removed 192 SQLite statement starts per six-library `micro-ci` quantification
  command apart from periodic ownership queries. The batch removed 26 Rust
  lines. [Quantification admission and recovery](WP4.md#share-admission-and-retain-sealed-quantification-digests)
- Cleanup commands share report and maintenance lock setup. Downloads and
  references share settings observation, and native quantification exposes
  only the current artifact roles. The batch removed 26 Rust lines.
  [Cleanup and configuration observations](WP4.md#consolidate-cleanup-and-configuration-observations)
- The resolver, benchmarks, and test fixtures share run creation defaults.
  Retained-view fixtures share publication, and storage commands share
  collection options and project cleanup reporting. The batch removed 111
  Rust lines. [Run creation and cleanup reporting](WP4.md#share-run-creation-and-cleanup-reporting)
- DE and correlation share producer witness checks and final manifest writing.
  Extraction and downstream consumers share current archive selection checks.
  [Producer checks and manifest writing](WP4.md#share-producer-checks-and-manifest-writing)
- Analysis benchmarks use TSV abundances, and the DE reference and capacity
  cancellation tests share their fixture setup. The batch removed 165 Rust
  lines and 356 redundant generated HDF5 files totaling 693 MB.
  [Fixture cleanup and verification](WP4.md#retire-duplicate-abundance-fixtures)
- Shared schema 6 removes the retired importer tables and representation
  ownership fields. Owner reconciliation reuses its catalog connection.
  The batch removed 55 Rust lines.
  [Current shared catalog](WP4.md#remove-unused-shared-catalog-fields)
- DE and correlation share final request registration and completion. Shared
  count and analysis manifests preserve the producer's original timestamps
  through the same method. The batch removed 34 Rust lines.
  [Publication and reuse verification](WP4.md#share-final-analysis-publication-and-reuse-provenance)
- Retired converter scratch uses ordinary storage reporting. Storage usage
  classifies paths without allocating an owned list of components per file.
  The batch removed 154 Rust lines.
  [Storage reporting verification](WP4.md#retire-converter-scratch-handling)
- The `run` command uses standalone resolve, DE, and correlation defaults.
  It validates the success threshold before changing a project. Progress
  estimates use the current DE and correlation events. The batch removed
  11 Rust lines.
  [Command setup and progress verification](WP4.md#share-command-startup-and-progress-events)
- Standard and retained-view blob publication share owner registration. Blob
  recovery returns the settled state so standard publication can reuse its
  lookup. Both retained-view retirement tests share the same ownership checks.
  The batch removed 21 Rust lines.
  [Shared publication and retirement verification](WP4.md#share-blob-owner-registration-and-retirement-checks)
- Completed-stage manifests share schema and timestamp construction. Native
  preprocessing and bypass share their manifest writer. Copy substitution
  and archive recovery tests share their fixtures across distinct cases.
  The batch removed 77 Rust lines.
  [Manifest and fixture verification](WP4.md#share-completed-manifests-and-recovery-fixtures)
- Matrix and sparse-edge readers share chunk-layout validation. DE tables
  and quantification share bounded label reads. The 200,000-row DE export
  took 0.382 seconds versus 0.703 seconds with identical bytes. The batch
  added 36 Rust lines.
  [Native label reads and verification](WP4.md#share-native-hdf5-layout-and-label-handling)
- ENA resolution, reqwest transfers, kallistors quantification, and VST are
  fixed choices. The retired settings and quantification selector were
  removed, and the download worker now uses the effective configuration.
  The batch removed 255 Rust lines.
  [Configuration and worker verification](WP4.md#retire-single-choice-settings)
- Reference preparation and selection share payload paths. Local references
  skip HTTP client setup. Project membership and input restore checks share
  their catalog paths. The batch removed 57 Rust lines.
  [Reference and input verification](WP4.md#share-reference-preparation-and-payload-paths)
- Unpublished cleanup checks indexed paths and keeps unrelated registered
  inputs available. Previewing 512 protected attempts took 0.165 seconds
  versus 0.977. New catalogs omit the retired lineage-import tables. The
  batch removed 27 Rust lines.
  [Cleanup verification](WP4.md#index-protected-paths-during-unpublished-cleanup)
- Native HDF5 matrix and DE table exports share one read for the plain and
  annotated files. End-to-end TSV and CSV exports of a 16,384-by-128 matrix
  took about 17% less time with identical files. The batch added 69 Rust lines.
  [Export verification](WP4.md#export-plain-and-annotated-tables-in-one-read)
- Ingest, storage, and analysis share file artifact construction and
  reuse the same helpers when assigning roles or paths to a witness.
  Catalog readers and test fixtures also share construction. The batch
  removed 83 Rust lines. [Artifact construction](WP4.md#share-file-artifact-construction)
- DE and correlation share the settings and input evidence used for request
  publication and reuse. Correlation metadata preparation sizes the effective
  configuration once and verifies both input files together. The batch removed
  63 Rust lines. [Analysis preparation](WP4.md#share-analysis-inputs-and-prepare-correlation-metadata-once)
- Current-cohort and current-admission exports share one verification path.
  Admission uses the QC snapshot's cohort, and planning reads each selected
  scientific request once for both checks.
  [Export checks](WP4.md#share-cohort-and-admission-checks-during-export)
- The full gene selection scan and the selected-row reads share bounded
  TSV parsing. Row witnesses store only the position used by their source.
  The batch removed 60 Rust lines and passed 72 focused tests, including exact
  scientific output replay.
  [Gene selection parsing](WP4.md#share-bounded-tsv-parsing-in-gene-selection)
- Fitting and reuse share the DE output list. Correlation uses the same
  typed output list for validation, sizing, copying, and publication.
  The batch added six Rust lines and passed 52 focused tests.
  [Shared output contracts](WP4.md#share-output-contracts-for-de-and-correlation-reuse)
- The adjustment path uses its admitted frozen design to calculate the
  degrees of freedom. The tests use that path, and the integration fixtures
  share cancellation and input-change checks. The batch removed 66 Rust lines.
  [Frozen model and admission checks](WP4.md#use-the-frozen-correlation-model-throughout-adjustment)
- The scheduler tracks attempts once per run and shares the worker-limit
  checks for preprocessing and quantification. Both scientific request
  digests use the same canonical JSON value. The batch removed 13 Rust lines.
  [Scheduler and request verification](WP4.md#share-scheduler-admission-and-request-verification)
- Export tables and survey summaries calculate their manifest digests during
  writing. A 16,384-gene by 128-sample matrix export saved three full-file
  digest reads for TSV and CSV and two for AnnData. Every payload digest,
  byte count and manifest entry matched the preceding build.
  [Export digest measurements](WP1.md#hash-export-payloads-during-writing)
- Analysis invalidation uses one catalog write across cohort, reference, QC,
  and ingest workflows. Catalog inspection and shared ownership borrow
  bounded text from SQLite before decoding. Three paired single-worker
  `micro-ci` runs used 24–26 fewer SQLite statements with matching states,
  requests, and abundance digests. The batch removed six Rust lines.
  [Catalog consolidation](WP4.md#share-analysis-invalidation-and-bounded-catalog-reads)
- Input restore checks run state and the active registry once per cleanup
  operation, and verifies each distinct producer head once. Cleanup uses
  registered SHA-256 witnesses. The run-publication crash fixtures share
  setup and assertions across download, preprocessing, and quantification.
  The batch removed 57 Rust lines.
  [Restore and crash fixtures](WP4.md#share-input-restore-checks-and-run-publication-fixtures)
- Shared blob preparation uses one path for individual files and batches.
  Shared copies and view installation use the owning fence, including scoped
  directory checks where a publisher supplies them. The batch removed 170
  Rust lines.
  [Shared publication fencing](WP4.md#share-the-blob-publication-path-and-fence)
- Shared copy publication reuses the identities it just recorded. Recovery
  checks cancellation before moving retained bytes or finalizing an intent.
  The 16-lane loopback benchmark used 389 fewer SQLite statement starts and
  66 fewer ownership queries at the median, with all payload digests matching.
  [Shared copy publication measurements](WP4.md#reuse-recorded-copy-state-during-publication)
- Quantification selects a run's generation heads together. Preprocessing
  and QC reevaluation save a changed decision and report row together. The
  batch removed 67 Rust lines and saved 96–102 median SQLite statement
  starts across six-library quantification, with matching outputs.
  [Ingest generation and QC measurements](WP4.md#share-ingest-generation-selection-and-qc-writes)
- Fresh and historical publication share catalog selection and register
  output groups together. The benchmark saved 64 statements for a 16-lane
  shared download and 13–16 for fresh and historical normalization, with
  matching payload digests. The batch added 15 Rust lines.
  [Generation registry measurements](WP4.md#share-generation-selection-and-batch-artifact-registration)
- Selection and adjustment share matrix and memory planning. Module execution
  reads the planned inputs, and quantification sizing uses the streaming bounds
  directly. Seven requests, 21 payloads, and the resource estimates matched.
  The batch removed 131 Rust lines. [Matrix and quantification planning](WP4.md#share-native-matrix-planning-and-pass-verified-sources-to-analysis)
- Current, historical, and cross-project quantification reuse share one
  manifest validator and canonical output paths. All six requests and
  abundance digests matched in paired trials. The batch removed 46 Rust lines.
  [Quantification result validation](WP4.md#share-native-quantification-result-validation)
- External abundance declaration and import share one TSV reader. Saved
  request verification is shared across count and analysis manifests.
  Paired 12- and 48-sample trials reproduced every declaration request and
  normalization matrix. The batch added 19 Rust lines.
  [Abundance input measurements](WP4.md#share-the-abundance-table-reader-and-saved-request-checks)
- Abundance decoding borrows transcript IDs and resolves TSV column positions
  once. Paired trials reproduced all recorded declaration and normalization
  digests. Normalization median time fell 8.8% at 12 samples. The 48-sample
  trial used 13.3% less peak normalization memory. The batch added 41 Rust lines.
  [Abundance row measurements](WP4.md#decode-abundance-rows-using-borrowed-transcript-ids)
- Unpublished cleanup reuses verified receipts under the maintenance lock.
  The 48-generation replay used 122 SQLite statements for settled cleanup
  and restore, down from 514 and 512. Cleanup decisions and retained payload
  digests matched. Shared crash and storage fixtures helped remove 51 Rust lines.
  [Unpublished cleanup measurements](WP4.md#reuse-verified-unpublished-cleanup-receipts-during-recovery)
- Generation lineage batches producer lookups and verification. The
  48-sample run used 146 fewer SQLite statements for fresh normalization
  and 48 fewer for cleanup preview. Both cohorts reproduced their matrix
  digests and cleanup decisions. The batch added 51 Rust lines.
  [Lineage lookup measurements](WP4.md#batch-generation-lineage-catalog-lookups)
- Matrix and cleanup tests share fixture code. The adjustment tests compare
  against fixed expected residuals. The batch removed 169 Rust lines and
  passed 160 focused tests. [Matrix and cleanup fixtures](WP5.md#share-matrix-fixtures-and-cleanup-command-checks)
- Selection and adjustment share numerical TSV decoding. The six paired
  cases reproduced the matrix and model digests and the resource plans.
  Selection peak RSS fell by 1 MiB at 32,768 genes and 128 samples. The
  smallest adjustment case took 23 ms longer. The batch added 21 Rust lines.
  [Numerical TSV measurements](WP4.md#share-numerical-tsv-matrix-decoding)
- Export plans share generation records and carry each file's output limit
  into execution. Eight paired trials matched 115 distinct exported files
  and their manifest entries. The memory reservations matched. The batch
  added 16 Rust lines.
  [Export plan measurements](WP4.md#share-selected-export-generations-and-per-file-limits)
- Module, grouped-import, and reference tests share fixture setup. Typed
  failure checks and normalization-factor comparisons cover the original
  cases. The batch removed 99 Rust lines and passed 61 focused tests.
  [Fixture verification](WP5.md#share-module-import-and-reference-fixtures)
- FASTQ fixtures use the production input-witness path. Quantification
  contention tests share pool and index setup. Preprocessing tests share
  gzip decoding and manifest checks. The batch removed 100 Rust lines and
  passed 251 tests.
  [FASTQ fixture verification](WP5.md#share-fastq-witness-and-admission-fixtures)
- DE requests and configuration checks share inference options. Four
  paired trials matched the requests and 20 numerical output digests.
  [DE inference verification](WP4.md#share-de-inference-options-with-configuration-checks)
- Project reports read quantification diagnostics in one catalog query.
  Three paired trials reproduced the report bytes and resource reservations.
  The 48-run trials issued 480 fewer SQLite statements.
  [Project report measurements](WP4.md#load-project-report-mapping-records-together)
- Reports and producer checks share buffered JSON decoding. The 48-run
  report median fell from 480 to 82 ms with byte-identical Markdown.
  [JSON decoding measurements](WP4.md#buffer-witnessed-json-decoding)
- Correlation, catalog, HDF5 and manifest tests use the production readers
  and planners directly. Removing the wrappers cut 47 Rust lines.
  [Wrapper removal](WP4.md#remove-analysis-and-hdf5-wrappers-used-only-by-fixtures)
- Analysis checks selected QC decisions in one catalog query. The 48-sample
  confirmation used about 188 fewer SQLite statements per fresh DE or
  correlation command, and 141 fewer per reuse. Requests and HDF5 payloads
  matched in all paired trials.
  [QC catalog measurements](WP4.md#batch-qc-catalog-checks-for-analysis)
- First-time correlation skips cache validation when there are no
  committed candidates. The large-label fixture used 60 fewer statements
  and went from 670 to 628 ms with identical scientific files.
  [Correlation cache measurements](WP4.md#skip-correlation-cache-scans-on-the-first-run)
- Raw FASTQ role checks and fence dispatch use shared production code.
  Strict export, correlation recovery, long-header admission, and storage
  tests share their repeated setup and assertions. The batch removed 81 Rust lines.
  [Production consolidation](WP4.md#share-raw-fastq-roles-and-cancellation-dispatch)
  [Fixture consolidation](WP5.md#share-export-and-recovery-fixture-assertions)
- Cleanup and extraction share project-root resolution, export reuses its
  inspection call, and reference and quantification requests share their
  engine identity. The batch removed 110 Rust lines, including fixture code.
  [Production consolidation](WP4.md#share-project-root-and-export-inspection-checks)
  [Fixture consolidation](WP5.md#share-remote-recovery-and-correlation-fixtures)
- Integration tests share their temporary project, partial-download
  checkpoint and strict export manifest fixtures. Shared copy install
  and completion use the same ownership parameters. The batch removed
  63 Rust lines.
  [Fixture consolidation](WP5.md#share-temporary-project-and-input-fixtures)
- Scientific request sealing sorts borrowed input identities once.
  The isolated encoding took 12.1–12.4% less time, and three paired
  workflows matched nine catalog records and 15 HDF5 payloads.
  [Request sealing measurements](WP4.md#seal-scientific-requests-with-borrowed-input-identities)
- Registered and extracted reads use their own publication proofs.
  The registered source occupies 200 bytes on macOS ARM64, down from
  1,096 bytes. Three paired runs matched nine scientific request records
  and 15 HDF5 payload digests.
  [Read-source verification](WP4.md#keep-registered-and-extracted-read-proofs-separate)
- Export, FASTQ retention, and historical reuse share job finalization.
  The integration fixtures reuse the helpers for CLI status checks,
  JSON and directories printed by commands. The batch removed 172 Rust lines.
  [Job finalization](WP4.md#share-job-finalization-for-export-retention-and-reuse)
- Retained-view migration reserves each owner once and reuses its validated
  generation identity. On `micro-ci`, first and repeat migration used 225
  and 210 fewer SQLite statements. Both reproduced all 15 payload digests.
  [Retained-view measurements](WP4.md#reserve-each-retained-view-owner-once)
- Retained-view planning reuses the decoded seal and registry when checking
  each existing receipt. Repeat migration of 96 distinct files used 290
  fewer SQLite statements and took 1.80 seconds, down from 2.11 seconds.
  [Planning measurements](WP4.md#reuse-captured-generation-metadata-during-retained-view-planning)
- Native matrix writers use the available row and column labels to derive
  dimensions and annotation size in one place. Crash-test subprocesses
  share launch, readiness and cleanup. The batch removed 148 Rust lines.
  [Matrix planning and verification](WP4.md#derive-native-matrix-plans-from-actual-labels)
- Input binding verification reuses validated generation records, and
  count history and recovery share preprocessing validation. Reattaching
  and pruning six `micro-ci` libraries used 120 fewer SQLite statements.
  A repeat invocation after pruning used 78 fewer. Scientific requests and
  abundance payloads matched.
  [Binding measurements](WP4.md#verify-selected-input-bindings-with-their-generation)
- Committed-generation cleanup reuses its verified plan to finish trash,
  restore and purge work. Applying a mixed cleanup to a 32-generation
  correlation history used 235 fewer SQLite statements with matching file
  digests, report actions and states. The batch added 74 Rust lines.
  [Cleanup measurements](WP4.md#finish-generation-cleanup-from-the-verified-plan)
- Archive qualification and extraction tests share owned archive setup.
  Crash fixtures share child termination and the large correlation probes
  share dispatch. The batch removed nine Rust lines.
  [Fixture checks](WP5.md#share-the-owned-extraction-fixture)
- The current sources passed 87 focused tests on local Ubuntu ARM64,
  including cleanup, input binding, extraction and exact output identity.
  [Ubuntu verification](WP6.md#verify-the-current-worktree-on-native-ubuntu-arm64)
- Progress reads only the active runs' download registrations. With
  100,000 unrelated catalog registrations, median debug status time fell
  from 200.2 to 25.3 ms and peak RSS from 71.2 to 34.0 MiB. The status JSON
  matched byte for byte. Storage migration uses a typed signal probe.
  [Progress measurements](WP4.md#scope-download-progress-to-the-active-cohort)
- Correlation preflight and shared quantification use the producer's file
  witness directly. The batch removed 26 Rust lines and 23 MiB of generated
  artifacts from the retired converter.
  [Publication and fixture checks](WP4.md#reuse-file-witnesses-at-analysis-and-publication-boundaries)
- Payload validation uses a typed directory probe with the same periodic
  sampling and forced checks. HTTP and process fixtures share request and
  cancellation setup across cases.
  [Fixture and fence checks](WP5.md#share-transfer-and-compute-wait-fixtures)
- Cohort capture reads selectors, membership and run metadata from one
  catalog snapshot. In a paired `micro-ci` replay, DE and correlation
  used 22 and 27 fewer SQLite statements and preserved scientific requests
  and output digests. Metadata refresh produced identical samplesheets in
  three scaled catalogs.
  [Cohort capture measurements](WP4.md#capture-cohort-metadata-from-one-catalog-snapshot)
- Export verifies the selected generation with one catalog lookup. FASTQ
  pruning verification reads the producer registry once per payload. The
  paired `micro-ci` lineage check verified all six trimmed-read generations
  after pruning and used six fewer SQLite statements.
  [Generation verification measurements](WP4.md#verify-selected-generation-seals-once)
- Project path selection checks retirement in the same catalog read. Paired
  lineage checks over 32 selected downloads used 32 fewer SQLite statements
  and one fewer connection. The 128 downloaded FASTQ digests and the
  `micro-ci` scientific outputs matched.
  [Path and read layout checks](WP4.md#reuse-the-published-path-and-fastq-layout-rules)
- The correlation model reader aligns metadata directly with matrix samples.
  On the 12,288-row fixture with 192 selected samples, median peak RSS fell
  from 85.3 to 13.6 MiB with identical design JSON. Four paired CLI
  calibration cases matched the design, adjusted matrix, edges and metadata.
  [Metadata reader measurements](WP4.md#read-correlation-metadata-in-matrix-sample-order)
- Status and live progress share ETA formatting and summarize the event
  window without repeated analysis-stage scans. Five paired status fixtures
  matched exactly, including text and JSON for the 10,000-event cases.
  [Status measurements](WP4.md#share-eta-calculations-between-status-and-live-progress)
- Analysis, quantification and ingest publication use the same reservation
  calculation. Local and shared `micro-ci` pairs matched all 30 publication
  reservations and 66 output digests. [Reservation checks](WP4.md#share-publication-reservation-arithmetic)
- Shared descriptor verification avoids decoding a second scientific request
  when the manifest already records the same JSON. Streaming canonical
  request hashing reduced median process peak RSS from 76.7 to 54.5 MiB on a
  synthetic 8,192-sample design with identical hashes.
  [Shared request measurements](WP6.md#verify-shared-requests-with-fewer-allocations)
- Extraction and preprocessing reuse screen the original registry during
  generation verification. Single-end and paired-end archive renames each
  used four fewer SQLite statements, with six requests and eight FASTQ and
  abundance digests matching across the paired runs.
  [Reuse measurements](WP4.md#check-extraction-and-preprocessing-reuse-against-one-registry)
- Reference selection and input cleanup use the common generation registry
  validator. Metadata recovery reads its revision and installation marker
  together. Three paired trials matched scientific requests and outputs, and
  metadata refresh saved one SQLite statement per run.
  [Catalog checks](WP4.md#share-reference-and-cleanup-registry-validation)
- Shared-result manifests attach their execution mode with producer
  provenance. Quantification reuses one consumer request digest for job
  tracking, shared lookup and local publication.
  [Reuse provenance](WP4.md#share-reuse-provenance-and-the-quantification-request-digest)
- Download staging and shared views use the same size-bounded copy.
  Shared view publication authenticates and protects the candidate through
  one open descriptor.
  [File publication checks](WP4.md#share-bounded-file-copy-and-publication)
- HDF5 admission shares one inspection bound across analysis, shared
  results, and export. Native-count and shared-result tests share their
  sample inputs, setup and independent-file checks.
  [HDF5 inspection and test fixtures](WP4.md#share-hdf5-inspection-bounds-and-count-fixtures)
- Download, extraction, preprocessing, and reference commits seal the
  records held by the admitted payload and check declared output roles once.
  [Payload publication checks](WP4.md#bind-payload-publication-to-its-prepared-records)
- Preprocessing carries its prepared request and verified output paths into
  publication. Module enrichment shares the repeated estimate terms.
  The syntax-tree audit found no production function over 120 lines under
  `crates/` or `bench/`. [Preprocessing and module checks](WP4.md#carry-preprocessing-outputs-and-requests-into-publication)
- DE and correlation share the active count registration read with FASTQ
  lookup. Count reuse derives pruning evidence from the selected binding it
  already read. Three paired six-sample DE runs saved 12 SQLite statements
  each after excluding periodic ownership queries, with matching requests
  and all five HDF5 digests.
  [Count admission checks](WP4.md#use-one-registration-read-and-one-binding-read-for-count-admission)
- Whole-matrix fixtures compile with the test targets. CLI tests use the
  streaming matrix exporter and the catalog's usual stage and lineage readers.
  [Matrix and catalog fixture cleanup](WP4.md#compile-whole-matrix-fixtures-only-for-tests)
- Completed transfers, private-cache reuse, and history selection share
  the typed HTTP receipt. History selection requires a complete receipt.
  [HTTP receipt checks](WP4.md#use-one-typed-http-receipt-for-download-reuse)
- Gene-list and plain annotation preflights combine digest capture and input
  inspection. Metadata and annotation share the verified table shape probe.
  A matching cached digest avoids rehashing.
  [Text input inspection](WP1.md#inspect-text-inputs-while-capturing-their-digests)
- FASTQ retention verifies the selected counts and each producer once for
  the removal group. It commits the receipts together before removing files.
  Paired benchmarks saved 58 statements with preprocessed inputs and added
  ten for direct inputs with the group transaction.
  [Retention authorization](WP4.md#record-selected-fastq-pruning-receipts-together)
- Five analysis calibration executables became `rnaa-bench` subcommands.
  Ten debug probes reproduced their output digests and resource estimates,
  and stayed within the calibration bounds.
  [Analysis probe consolidation](WP4.md#run-the-five-analysis-probes-through-rnaa-bench)
- Catalog write transactions reuse connections. FASTQ retention records
  the group after one ownership check. Direct retention dropped from 309
  to 291 SQLite statements, and preprocessed retention from 439 to 413.
  Fresh six-library quantification opened 11 connections instead of 17
  and reproduced all six abundance digests.
  [Grouped catalog writes](WP4.md#reuse-catalog-connections-for-grouped-writes)
- Download retry and FASTQ retention share the loopback fixture. The
  tests still check request order, conditional validation, and offline reuse.
  [HTTP fixture consolidation](WP5.md#share-http-responses-and-download-retry-fixtures)
- Fresh and reused downloads share the request, digest, and source checks.
  Paired trials reproduced FASTQ and archive digests, completion events,
  and offline reselection of the original generation.
  [Download request checks](WP4.md#share-the-request-and-source-checks-across-download-paths)
- Metadata refresh produces both views from the same merge and shares rows
  with the history tables. The widest debug fixture reduced median peak
  RSS from 185.4 to 161.0 MiB, with matching TSV digests.
  [Metadata refresh projection](WP4.md#write-metadata-history-and-the-active-samplesheet-together)
- The archive, index, and matrix probes run through `rnaa-bench`. The
  debug executable set shrank by 87.5 MiB. All four fixture files matched
  their previous digests, both documented readers passed, and the archive
  and quantification comparisons matched.
  [Archive, index, and matrix probes](WP4.md#run-archive-index-and-matrix-probes-through-one-executable)
- Catalog writes use one job ownership check across both transaction paths.
  Storage tests share counts publication fixtures. The batch removed 29 Rust
  lines and passed the focused checks and the exact tiny-pipeline comparison.
  [Catalog write and fixture cleanup](WP4.md#share-the-fenced-catalog-write)
- Download, extraction, preprocessing, and reference publication share
  one list of authenticated outputs. Eight paired trials matched requests
  and payload digests. Subsequent shared-copy changes reduced the fresh
  9 MiB APFS archive download from about seven payload-sized hash passes
  to two.
  [Ingest output and hash measurements](WP4.md#publish-ingest-outputs-from-the-producers-digests)
- Publication, lineage, and disk admission share the walk to an existing
  canonical path. All 138 paired path checks matched and the batch
  removed 27 Rust lines.
  [Filesystem path resolution](WP4.md#share-path-resolution-for-publication-lineage-and-disk-reservations)
- Reference lock and witnessed JSON writes reuse common helpers.
  Metadata registration saves a hash pass over the staged override on
  journaled HFS+. The batch removed 14 Rust lines.
  [Metadata copy and checksums](WP1.md#verify-staged-metadata-against-its-source-checksum)
- Publication and recovery share the device and inode record with
  catalog checks, resource locks, and storage accounting. The existing
  receipts retain their encoding. [File identity](WP4.md#share-the-device-and-inode-record)
- Storage usage reads project generation and trash registrations together.
  Paired runs reproduced the detailed reports while saving three SQLite
  statements. Project Markdown reports matched and saved four statements.
  [Storage catalog reads](WP4.md#share-catalog-reads-for-storage-inspection)
- The ingest tests share FASTQ and resource fixtures. The CPU contention
  test observes a denied CPU request before releasing its competing claim.
  The batch removed 72 Rust lines.
  [Ingest fixtures](WP5.md#share-fastq-and-resource-fixtures-across-ingest-tests)
- Native table readers and export capacity fixtures share their setup.
  Export uses the existing table format to dispatch and cache estimates.
  The batch removed 81 Rust lines.
  [Export and report cleanup](WP4.md#share-native-table-opening-and-export-format-dispatch)
- Pretty JSON commands share a buffered stdout writer. The batch removed
  20 Rust lines. A 25.0 MiB job history matched byte for byte and lowered
  median peak RSS from 105.5 to 80.9 MiB.
  [CLI JSON output](WP4.md#stream-cli-json-through-one-writer)
- Committed and unpublished cleanup share the inventory subset check, and
  unpublished cleanup uses the existing payload walker. The 16,384-file
  receipt preview went from 2.241 to 0.529 seconds with matching output.
  [Cleanup inventory measurements](WP4.md#share-cleanup-inventory-checks)
- Network top-k and module neighbours share the upper-triangle traversal.
  Hellcor and Kendall evaluate fewer tile entries. Kendall and Spearman
  matched their prior output digests, and Hellcor's new symmetric revision
  passed the pinned reference. [Symmetric tiles](WP4.md#share-the-upper-triangle-edge-traversal)
- Shape inspection and input parsing share a bounded digest reader. New
  digests are independently confirmed when the timestamp cannot distinguish
  a same-size rewrite. Seven catalog readers share cached optional-row handling.
  [Verified file and catalog readers](WP4.md#share-verified-file-and-catalog-readers)
  Metadata registration, refresh, frozen analysis inputs, and shared result
  receipts now reuse the verified streaming reader when copying. Registration
  hashes each input once and preserves its exact bytes.
  [Verified source copies](WP4.md#share-verified-source-copies)
- Project maintenance, resource coordination, and shared storage use one
  lock polling loop. Cleanup and shared storage use the same durable rename
  and directory sync. The batch removed 29 Rust lines.
  [Storage locking and durability](WP4.md#share-storage-lock-waits-and-durable-file-operations)
- Strict export request verification and shared analysis column validation
  each use one check. DE and correlation reuse the same corruption
  fallback fixture. The batch removed 40 Rust lines.
  [Analysis and export checks](WP4.md#share-analysis-request-and-fallback-checks)
- The correlation design and module admission tests share setup across
  cases. The batch removed 106 Rust lines and passed 27 focused tests.
  [Correlation test fixtures](WP5.md#share-correlation-design-and-module-admission-fixtures)
- Gene selection, adjustment, and network preparation share matrix inspection.
  With the fixture cleanup, the batch removed 24 Rust lines and passed nine
  focused tests, including all 45 exact output comparisons.
  [Correlation matrix inspection](WP4.md#share-correlation-matrix-inspection)
- Shared-result discovery and revalidation share one proof path. Shared
  blob maintenance and quantification fixtures have fewer wrappers and
  repeated calls. The batch removed 67 Rust lines and passed 113 tests.
  [Scientific result verification](WP4.md#share-scientific-result-verification)
- Strict export and survey share matrix identity checks. Design and request
  validation share correlation metadata preparation. This batch removed 57
  Rust lines and passed 41 focused tests, including exact scientific replay.
  [Export and survey validation](WP4.md#share-export-and-survey-validation)
- Scientific, export and storage checks share unique record lookup. Input
  bindings compare borrowed identities and preserve lane multiplicity.
  This batch removed 17 Rust lines and passed 143 focused tests.
  [Unique input and output checks](WP4.md#share-checks-for-unique-inputs-and-outputs)
- Benchmark options and sample-sheet writing are shared. The generator
  reuses its matrix buffers and reproduces the fixture digests. The batch
  removed 71 Rust lines and passed the exact scientific replay.
  [Benchmark fixtures](WP4.md#simplify-deterministic-benchmark-fixtures)
- Project and export reports share DE rendering. Portable reports stream
  edge summaries. The batch removed 24 Rust lines and reproduced the
  three checked Markdown reports byte for byte.
  [Report rendering](WP4.md#share-the-project-and-export-report-renderer)
- Analysis, export, and publication share the file identity check for
  inputs that must still match their recorded digests. This batch removed
  39 Rust lines and matched all 45 scientific tables.
  [File identity checks](WP4.md#share-file-identity-checks-before-publication)
- Ingest stages and benchmark fixtures share resource ownership construction.
  Download, preprocessing, and quantification share the transaction that
  records run failures. This batch removed 81 Rust lines and passed 32
  focused tests, including the exact scientific replay.
  [Ingest ownership and failure handling](WP4.md#share-resource-ownership-and-ingest-failure-recording)
- Quantification, preprocessing, extraction, reference selection, and
  analysis share the bounded user configuration check. The admitted
  reader checks the file identity and consumes the configuration through
  the same descriptor.
  [Configuration verification](WP4.md#share-bounded-configuration-verification)
- Preprocessing QC fixtures publish through the normal eligibility
  transaction. Removing the two test-only catalog methods cut 44 Rust
  lines. All 28 focused tests passed, including the exact scientific replay.
  [QC catalog cleanup](WP4.md#remove-test-only-preprocessing-qc-catalog-apis)
- Samplesheet generation borrows catalog values, and catalog and PCA callers
  share the production entry points. The batch removed 36 Rust lines.
  Six TSVs from a 48-run fixture matched byte for byte, and all 67 focused
  tests passed. [Samplesheet and catalog cleanup](WP4.md#borrow-samplesheet-fields-and-narrow-catalog-entry-points)
- Metadata refresh streams merge output to its staged files. On the 512-run
  fixture with a local edit, median peak RSS fell from 96.12 to 76.14 MiB.
  Payload digests matched and all 46 focused tests passed.
  [Metadata streaming measurements](WP4.md#stream-metadata-refresh-through-staged-files)
- Generation, retention, and worker tests share ownership and selection
  checks. The fixture changes removed 67 Rust lines and all 103 focused
  tests passed. [Fixture verification](WP5.md#share-generation-selection-retained-view-and-worker-ownership-fixtures)
- Extraction shares guarded launch across tool checks and decoding.
  Quantification and decoder tests share the growth and scratch-release
  callbacks. This batch removed 63 Rust lines and passed all 66 focused
  tests. [Ingest verification](WP4.md#share-extractor-supervision-and-fastq-admission-callbacks)
- Extraction and its isolated fixtures use the guarded supervisor. The
  older supervisor's cases now exercise the production observer and CLI.
  The batch removed 74 Rust lines and passed 77 focused tests.
  [Supervisor verification](WP4.md#retire-unguarded-subprocess-supervision)
- Project and export reports share a scanner for text tables. All three
  Markdown outputs matched byte for byte, and all five focused tests passed.
  [Report verification](WP4.md#reuse-the-report-table-scanner)
- Transfer, metadata recovery, input binding, and job history callers share
  their canonical paths. The batch removed 62 Rust lines and passed 135
  focused tests, including all 45 exact scientific tables.
  [Entry point verification](WP4.md#use-one-entry-point-for-transfers-and-metadata-recovery)
- Reports and exports share the native table role check. Status output for
  the empty and fitted projects matched byte for byte. The batch removed
  20 Rust lines. [Payload and status verification](WP4.md#share-native-table-and-publication-checks)
- Native writers share chunk buffering and text exports reuse a number
  buffer. All nine HDF5 digests and both TSV projections matched. The
  median debug export time fell from 589.8 to 570.8 ms.
  [Native I/O verification](WP4.md#share-native-chunk-buffering-and-numeric-export-formatting)
- Generations derive their stage from the owning attempt. Preprocessing
  fixtures and quantification probes share owned-attempt setup. The batch
  removed 26 Rust lines. [Ownership verification](WP4.md#derive-the-generation-stage-from-its-owner)
- Native export tests share a quantification fixture, count input parsing,
  and original read registration. The batch removed 95 Rust lines and all
  25 focused tests passed. [Fixture verification](WP5.md#share-native-count-and-read-fixtures)
- Preprocessing checks the size cap in the same catalog and file reads as
  its source and QC settings. A paired two-sample command saved ten SQLite
  statements and matched all six scientific payload digests. The batch
  removed 38 Rust lines. [Preprocessing settings verification](WP1.md#check-source-and-preprocessing-size-policy-from-one-configuration-read)
- Markdown reports stream sample metadata, module membership, and top
  enrichment rows. The large portable export fixture reduced median peak
  RSS from 162.6 to 16.1 MiB with byte-identical reports. The batch added 74
  Rust lines. [Report benchmarks and verification](WP4.md#stream-sample-and-module-summaries-in-markdown-reports)
- Storage crash tests share worker readiness and recovery assertions.
  The batch removed 73 Rust lines and all 105 focused tests passed.
  [Crash fixture verification](WP5.md#share-storage-crash-workers-and-recovery-assertions)
- Correlation admission measures the effective configuration once.
  The shared cache path passed 33 targeted tests, and all five correlation
  payloads matched across builds. The batch removed 14 Rust lines.
  [Correlation admission verification](WP4.md#measure-the-correlation-configuration-once-per-attempt)
- Cleanup and export share an atomic move that preserves existing destinations.
  Input cleanup checks only selected registrations and validates each count
  proof once per transaction. The batch added 49 Rust lines and passed 105
  focused tests. [Cleanup verification](WP4.md#share-exclusive-moves-and-narrow-input-cleanup-catalog-reads)
- Recovery tests share project setup, HTTP request assertions, and file
  cleanup commands. The batch removed 42 Rust lines and passed all 56
  selected integration tests.
  [Recovery fixture verification](WP5.md#share-recovery-projects-http-assertions-and-input-cleanup)
- DE, correlation and export avoid decoding unrelated run metadata during
  cohort selection and count validation. The micro-ci comparison saved six
  SQLite statements in DE and five to six in correlation. All nine native
  analysis payloads matched. [Catalog read verification](WP4.md#read-only-the-run-fields-needed-by-analysis-checks)
- Retained-view planning reads selected generation IDs directly, locates
  registered files without repeated scans, and shares one report setup.
  A single-generation preview saved two SQLite statements. All 191
  focused tests passed. [Retained-view verification](WP4.md#plan-explicit-retained-views-from-selected-generations)
- Benchmark generators share reference and sample-sheet setup, and
  fixture registration uses one catalog transaction. Both generated
  dataset manifests and the native export fixtures matched the previous
  build. [Benchmark fixture verification](WP0.md#share-benchmark-fixture-writing-and-registration)
- Analysis integration tests share normalized correlation fixtures,
  cohort selection, and metadata values. The batch removed 158 Rust lines
  and all 45 focused tests passed.
  [Analysis fixture verification](WP5.md#share-cohort-analysis-and-export-fixtures)
- Resource-admission tests share worker launch, claim checks, and typed
  cancellation and source-change assertions. The batch removed 129 Rust
  lines and all 32 focused tests passed.
  [Admission fixture verification](WP5.md#share-resource-admission-worker-checks)
- Quantification and retention tests share catalog assertions, preserved
  payload comparisons, and metrics readers. The batch removed 153 Rust
  lines and all 67 focused tests passed.
  [Ingest fixture verification](WP5.md#share-ingest-generation-and-payload-checks)
- Native matrix exports stream labels and reuse the cell buffer. The
  40,000-gene TSV benchmark took 5% less time with matching digests.
  All 53 focused tests passed. The batch added 12 Rust lines.
  [Matrix export verification](WP4.md#stream-native-matrix-labels-during-text-export)
- Matrix count and floating-point writes share validation, and native HDF5
  tests share table fixtures. The batch removed 43 Rust lines and passed
  all 44 focused tests. The before-and-after matrix payloads matched.
  [Writer verification](WP4.md#share-matrix-writer-validation-and-hdf5-test-fixtures)
- Gene selection and adjustment share the authenticated matrix reader.
  The batch removed 40 production Rust lines. All 74 focused tests
  passed, with byte-identical selected matrices from both input formats.
  [Matrix reader verification](WP4.md#share-bounded-matrix-reads-between-selection-and-adjustment)
- Input cleanup completes selected operations without rescanning history.
  Paired-read purge used 203 SQL statements, down from 352. All 107
  focused tests passed. The batch added 29 production Rust lines.
  [Cleanup verification](WP4.md#complete-selected-cleanup-transitions-without-rescanning-trash-history)
- Catalog readers and writers share session lifecycle code. The batch
  removed 19 Rust lines and passed 182 focused tests. Removing superseded
  compiler caches freed 5.02 GiB.
  [Catalog verification](WP4.md#share-catalog-transaction-scope-and-retain-the-latest-build-cache)
- Resource admission, shared-store, gene selection, and CLI recovery tests
  share fixtures and assertions. The batch removed 52 Rust lines. All 116
  focused tests passed, including exact replay of 45 scientific tables.
  [Fixture verification](WP5.md#share-resource-and-recovery-fixtures)
- Correlation reuses the inspected matrix plan and shares the network,
  annotation, and module TSV writer setup. The benchmark read 7.4% fewer
  native HDF5 metadata bytes and matched all three output digests. The
  batch removed 59 Rust lines and passed 125 focused tests.
  [Correlation verification](WP4.md#execute-correlation-from-one-inspected-plan)
- Strict export shares prepared metadata across its design and request
  checks. Paired exports used two fewer digest passes and three fewer
  catalog statements. All 17 payloads and their validation proofs matched,
  and all 22 focused tests passed. The batch added five Rust lines.
  [Export verification](WP4.md#reuse-prepared-sample-metadata-during-strict-export)
- Quantification uses shared view budgets and record checks, and plans
  final capacity from the producer's output witnesses. The batch removed
  ten Rust lines and passed 102 focused tests. The abundance digests
  matched across all six paired benchmark runs.
  [Quantification publication verification](WP4.md#share-quantification-view-budgets-and-record-publication)
- Reference, artifact and crash-worker tests share fixtures. The batch
  removed 49 Rust lines and passed 136 focused tests, including exact
  replay of 45 scientific tables. A superseded 86.5 MiB test executable
  was removed.
  [Fixture verification](WP5.md#share-reference-artifact-and-crash-worker-fixtures)
- Quantification startup batches active dependency discovery. After cohort
  discovery, capture uses at most two catalog statements. The batch added
  six Rust lines and passed six focused CLI tests and all 23
  scientific-reference tests.
  [Dependency discovery verification](WP4.md#batch-discovery-of-active-quantification-dependencies)
- Job observations, ownership checks and recovery use one typed stage.
  Export and survey derive their stage from the execution mode. The batch
  removed three Rust lines and passed all 45 focused tests.
  [Typed job stages](WP4.md#type-the-job-stages-read-from-the-catalog)
- Export recovery finalizes the directory record it observed. Registration
  and finalization each avoid two catalog statements. Atomic replacement and
  inspection-document reads use one entry point each. The batch added 63
  Rust lines, including expanded SQL and a stale-record assertion. All
  77 focused tests passed.
  [Export recovery verification](WP4.md#use-the-observed-export-record-through-recovery)
- CLI configuration and HTTP response fixtures share setup. The batch
  removed 44 test and fixture lines and passed 73 focused tests. CLI
  duplication measured 1.7%.
  [Fixture verification](WP5.md#share-configuration-and-http-response-fixtures)
- Ingest reads selected seals and input bindings together. Warm
  quantification used 423 catalog statements, down from 447. All four
  abundance digests matched across six benchmark invocations. The batch
  added 43 Rust lines and passed 66 focused tests.
  [Selected input verification](WP4.md#read-selected-generation-inputs-and-bindings-together)
- DE and correlation share reused-manifest publication and computation
  failure recording. DE reuses the producer's typed parameter schema.
  The batch removed 33 Rust lines and 42 superseded test executables.
  All 52 focused tests passed.
  [Analysis publication verification](WP4.md#share-analysis-manifest-publication-and-de-identity)
- Resource admission, resizing, and recovery share a catalog transaction.
  The batch removed nine Rust lines and passed 64 focused tests.
  [Resource transaction verification](WP4.md#share-resource-catalog-transactions)
- FASTQ retention and reversible cleanup use one catalog read for the count
  seal and binding per selection check. The batch added 17 Rust lines and
  passed 91 focused tests.
  [FASTQ cleanup verification](WP4.md#use-one-count-selection-during-fastq-cleanup)
- Download workers validate one run before claiming it. Median membership
  verification on a synthetic 512-run cohort fell from 13.04 to 2.62 ms.
  All 59 focused tests passed.
  [Download claim verification](WP1.md#check-only-the-queued-run-before-a-download-claim)
- Retention recovery reuses verified trash receipts for the run. Producer
  registry checks decode directly from bounded catalog rows. The batch
  removed six Rust lines and passed 140 focused tests.
  [Retention evidence verification](WP4.md#reuse-verified-input-trash-receipts)
- Reference history validates the seal and scientific request in one query.
  The 32-generation lookup took 1.82 ms median, down from 2.38 ms.
  All 49 focused tests passed.
  [Historical lookup verification](WP4.md#read-historical-candidates-and-request-records-together)
- DE and strict export share count validation. Export compares settings
  directly after loading the configuration. The batch added 46 Rust lines
  and passed 44 focused tests.
  [Export validation verification](WP4.md#share-count-validation-and-compare-export-settings-directly)
- HTTP transfer and resume fixtures use the same admitted path. Cache and
  history reuse share receipt validation. The batch removed 11 Rust lines
  overall and passed 53 focused tests.
  [HTTP transfer verification](WP4.md#use-one-admitted-http-transfer-path)
- QC and extraction reuse their observed producer records. The fresh-read
  QC fixture used four catalog statements, down from eight. All 107
  focused tests passed, including five extractor cases retried with two
  workers after deadline failures in the concurrent run.
  [Producer validation verification](WP4.md#reuse-the-selected-producer-during-qc-and-extraction-checks)
- Extractor tests share configured extraction and cache-miss assertions.
  CLI SRA tests share checks for retained count and extraction heads.
  [Extractor fixture cleanup](WP5.md#share-extractor-and-sra-test-fixtures)
- Download reconciliation and history screening reuse their selected seals.
  All 49 focused tests passed, including same-size corruption recovery and
  the exact scientific replay. Nine obsolete debug executables were removed.
  [Download selection verification](WP4.md#reuse-download-selections-during-reconciliation-and-history-screening)
- Catalog size planning groups table estimates. The cohort query uses one
  statement, down from seven. All 68 focused tests passed, including exact
  replay of the 45-table pipeline. The batch removed nine Rust lines.
  [Catalog sizing verification](WP4.md#read-related-catalog-size-estimates-in-one-statement)
- All 33 stage request construction sites share one schema envelope. The
  batch removed 177 Rust lines and passed 176 focused tests. The pinned
  request digest and all 45 scientific table digests matched.
  [Stage request verification](WP4.md#construct-stage-requests-with-one-schema-envelope)
- Resource and disk requests share constructors. The batch removed 145
  Rust lines and passed 116 focused tests, including exact replay of all
  45 scientific tables.
  [Resource request verification](WP4.md#share-resource-and-disk-request-construction)
- The xsra decoder reuses FASTQ line and header buffers. Ingest selection
  verifies outputs against the seals it already loaded. All ten synthetic
  archive runs produced matching requests and both FASTQ digests. All 108
  focused tests passed, including exact replay of the 45 scientific tables.
  [Extraction measurements](WP1.md#reuse-fastq-extraction-buffers-and-selected-input-seals)
- Ingest and project reporting read each selected inventory and output
  registry together. The six-sample report used 150 SQL statements, down
  from 190, and its Markdown digest matched. The batch removed 30 Rust
  lines and passed 32 focused tests.
  [Selected output verification](WP4.md#read-selected-outputs-in-one-catalog-statement)
- Reference planning uses the local digests captured at resolution. For
  recently touched HFS+ sources, fresh preparation saved four passes per
  input and reuse saved one. All 32 commands matched their reference
  requests and five payload digests.
  [Reference hashing measurements](WP1.md#carry-local-reference-digests-into-planning)
- Reference annotation writers supply the digests consumed by mapping
  validation and sealing. HFS+ fresh projects used 19 full digests, down
  from 23–25. All 16 trials matched the request, mapping summary, and five
  payload digests. [Reference output measurements](WP1.md#verify-reference-annotation-tables-using-their-writer-digests)
- Reference planning and annotation generation share one GTF parser.
  Ingest and storage share isolated subprocess fixture setup. The batch
  removed 23 Rust lines and passed 48 focused tests.
  [Parser and subprocess fixture verification](WP4.md#share-annotation-parsing-and-subprocess-fixture-setup)
- Native table export borrows IDs and reuses its numerical row buffer.
  Retained HDF5 tests read the fixture descriptor they verified. The
  batch removed 32 Rust lines and passed 39 focused tests.
  [Native table and fixture verification](WP4.md#reuse-native-table-row-buffers-and-retained-fixture-files)
- Preprocessing uses one authenticated source observation for reuse and
  fresh execution. It saved one hash pass over the 1.42 MB downloaded
  pair on HFS+. The APFS control matched the previous digest volume.
  [Preprocessing source measurements](WP1.md#verify-the-preprocessing-source-once-before-execution)
- SRA source selection reads the download head and archive registry in one
  catalog statement. Recovery, extraction scheduling, and the calibration
  probe share the lookup. The owned worker checks the same sealed source
  before execution and at publication. The quantification benchmark shares
  the ingest test fixture without importing preprocessing test code.
  [Archive selection verification](WP4.md#read-the-selected-archive-and-its-inventory-together)
- Quantification, count recovery and historical reuse carry the selected
  preprocessing seal through payload verification. Fresh counts keep the
  producer's original input provenance.
  [Preprocessing verification](WP4.md#verify-the-selected-preprocessing-seal-directly)
- Count validation reads the selected quantification seal and input binding
  together. The reconstructed request supplies the input identities for
  scientific comparison, including trimmed-only requests.
  [Count verification](WP4.md#verify-counts-and-their-binding-from-one-selection)
- Quantification compares payload shape after the capacity wait and
  verifies content immediately before preparing shared views. The HFS+
  control saved one hash pass over all six abundance files.
  [Quantification publication measurements](WP1.md#authenticate-quantification-outputs-once-before-shared-publication)
- The native count writers digest their output streams on HFS+. The
  six-library fixture avoided 24 full-file digest reads. APFS retains its
  existing digest-cache path. Run statistics now encode directly with
  the same fields and percentage precision.
  [Native output measurements](WP1.md#capture-native-count-digests-during-writes-on-hfs)
- Download and recovery fixtures share HTTP request tracking and publisher
  checksums. SRA tests share archive-binding and pruning assertions.
  These changes removed 60 Rust lines. The CLI fixture duplication rate
  is 1.6% at a six-line window.
  [Fixture verification](WP5.md#share-http-origin-and-sra-recovery-assertions)
- CLI subprocess tests use one worker for named trace boundaries and exit
  diagnostics. The batch removed 97 Rust test lines.
  [Worker verification](WP5.md#use-one-worker-for-cli-trace-boundaries)
- Shared DE and correlation views verify the digests already in their
  publication records. On HFS+, the two commands hashed 1.06 MB and 3.33 MB
  less, respectively. Both requests and all 13 scientific payloads matched.
  [Shared view measurements](WP1.md#verify-analysis-views-against-prepared-output-records)
- Generation tests share lease setup, DE fixture publication, and paired
  FASTQ cleanup assertions. The batch removed 19 Rust test lines and all
  91 generation tests passed.
- Sample-sheet refresh and analysis use the same run-keyed TSV parser.
  The batch removed 22 production Rust lines. The exact pipeline replay
  matched all 45 scientific tables.
  [Sample-sheet verification](WP4.md#share-run-keyed-sample-sheet-parsing)
- Filtered sample sheets capture their digest and bounds during the write.
  The settled HFS+ cohort read 1.18 MB less for DE and 0.79 MB less for
  correlation, with identical requests and all nine payload digests.
  DE used eight fewer SQLite statements on HFS+ and APFS.
  [Filtered-sheet measurements](WP1.md#capture-filtered-sample-sheet-bounds-while-writing)
- Fresh DE fitting and shared DE reuse carry the same sample-sheet plan
  through execution. Each avoided one complete sheet digest on HFS+ and
  reproduced the request and all six checked outputs. The batch removed
  nine Rust lines.
  [DE plan measurements](WP1.md#carry-the-sample-sheet-plan-into-de-fitting-and-reuse)
- Strict export verifies the filtered sheet while building the model. Full
  current-request export checks the DE model through request reconstruction.
  HFS+ design and request exports hashed 0.79 MB and 1.58 MB less,
  respectively. Their exported tables and validation records matched.
  [Strict export measurements](WP1.md#reuse-the-authenticated-sample-sheet-plan-in-strict-export)
- Full correlation export rebuilds the model from its original matrix and
  verifies the published sample order against the recorded design. On the
  HFS+ fixture it hashed 3.15 MB less and reproduced all three exported
  tables and validation records across three pairs.
  [Correlation export measurements](WP1.md#verify-adjusted-matrix-sample-order-during-current-request-export)
- DE, correlation, and shared-result preparation use one lookup for required
  request input roles. Generation tests share catalog and seal edits. The
  batch removed 56 Rust lines.
  [Request and fixture verification](WP4.md#share-required-request-inputs-and-generation-fixtures)
- Correlation request preparation and strict export carry the authenticated
  matrix digest into inspection. With a recently touched HFS+ external
  matrix, the fresh command and repeat hashed 2.21 MB and 1.26 MB less,
  respectively. Their request and all four output digests matched.
  [Matrix inspection measurements](WP1.md#carry-the-authenticated-matrix-into-correlation-request-preparation)
- Correlation requests, model preparation and export inspection take the
  matrix path and its admitted size together. A verified input carries its
  own size and digest. The batch removed 35 Rust lines.
  [Correlation input cleanup](WP4.md#carry-the-correlation-input-size-with-its-path)
- Correlation TSV header reads stop after the header when the opened file's
  digest can be reused. The same reader authenticates reference-file
  prefixes and keeps the full bounded scan on cache misses. The batch
  removed 92 Rust lines.
  [Prefix verification](WP1.md#stop-reading-after-the-authenticated-header)
- Export verifies the complete generation after acquiring write capacity.
  On an HFS+ fixture, the count export saved 1.11 MB of SHA-256 reads and
  strict correlation export saved 9.39 MB at the median. The exported files
  and validation records matched across all paired trials.
  [Export measurements](WP1.md#verify-the-generation-under-the-export-write-reservation)
- Historical and selected output lookups use one bounded catalog decoder.
  The historical path reads the seal and registry in one statement.
  [Output witness verification](WP4.md#read-historical-and-selected-output-witnesses-through-one-decoder)
- Download staging keeps copy planning, admission and fallback together.
  Consolidated tests cover short, grown and same-size changed sources.
  The batch removed 51 Rust lines.
  [Download staging verification](WP4.md#keep-download-staging-and-fallback-together)
- Generation cleanup uses recorded digests after moving the payload.
  For a recently touched HFS+ archive it saved about one archive-length
  SHA-256 pass during trash and two during restore and purge.
  [Retirement measurements](WP1.md#verify-retired-files-against-their-recorded-digests)
- Unpublished cleanup verifies files against its receipt and checks empty
  directories. Trash, restore, and purge each saved two SHA-256 payload
  passes on the recently touched HFS+ fixture.
  [Unpublished cleanup measurements](WP1.md#verify-unpublished-cleanup-against-its-receipt)
- DE creation and reuse share model preparation. Correlation execution and
  strict export share the sample-sheet writer. The batch removed 11 Rust
  lines overall.
  [Analysis preparation verification](WP4.md#share-model-and-sample-sheet-preparation)
- Analysis publication keeps the admitted view paths through producer
  verification and commit. Historical lookup takes the stage from the
  scientific request. The batch removed 12 Rust lines.
  [Publication handoff](WP4.md#carry-admitted-output-paths-into-analysis-publication)
- Reference reuse and publication share the prepared settings, and the
  owned builder takes the catalog and attempt ID from its lease. The
  batch removed 57 Rust lines.
  [Reference preparation](WP4.md#carry-one-reference-preparation-through-reuse-and-publication)
- Retired payload verification checks recorded membership in the inventory
  walk. CLI recovery fixtures share quantification arguments. The batch
  removed 26 Rust lines.
  [Retirement verification](WP4.md#check-retired-payload-membership-during-verification)
- Analysis request descriptors share a typed JSON document. DE reuse and
  publication share one output list. The batch removed 30 Rust lines.
  [Analysis request and output declarations](WP4.md#share-analysis-request-and-output-declarations)
- Standalone storage and ingest builds omit the optional numerical kernels.
  Their macOS ARM64 dependency graphs dropped to 102 and 253 packages,
  respectively. The batch added 16 Rust lines.
  [Standalone builds](WP4.md#build-storage-and-ingest-without-the-analysis-kernels)
- QC reads the quantified cohort's count heads together and pins their
  paths for each pass. Read-only capture and publication use the same
  eligibility check. The batch removed 11 Rust lines overall.
  [Cohort QC verification](WP4.md#share-qc-eligibility-checks-and-pin-cohort-count-paths-together)
- HDF5 matrix export and row reads share the same bounded cell windows.
  Table inspection reuses the first numerical dataset, and projection
  checks string endpoints during its complete offset scan.
  [HDF5 reader checks](WP4.md#share-matrix-row-windows-and-avoid-repeated-table-inspection)
- DE and normalization assess QC and validate eligible counts under one
  run lock. Counts removed from the quantified cohort stay out of its
  frozen decision and generation maps.
  [Combined admission](WP1.md#check-qc-and-count-inputs-under-one-run-lock)
- External abundance declarations reuse one transcript hash map. The
  48-library fixture reproduced all declaration digests and reduced median
  validation time by 10.5% for the 47 runs after reference loading. Native
  HDF5 sample comparisons use borrowed column labels.
  [Abundance and matrix measurements](WP4.md#reuse-transcript-lookup-and-compare-borrowed-matrix-columns)
- Metadata and correlation planning share lexical formula scans. Publication
  crash tests share their stage setup and completion fixture across five
  stages while exercising all four publication boundaries.
  [Formula scanning](WP4.md#share-lexical-formula-scans)
  [Crash fixtures](WP5.md#share-publication-crash-fixtures-across-stages)
- Shared result manifests use a typed provenance envelope. DE and correlation
  read the scientific design through the validated request type. Quantification
  moves producer execution details into the shared provenance.
  [Shared manifest validation](WP4.md#type-shared-result-provenance-and-design-validation)
- File checksums use one generic entry point for SHA-256 and MD5. Correlation
  sidecars and biotype selection share one bounded, reusable record buffer.
  [Checksum and annotation APIs](WP4.md#share-checksum-and-annotation-entry-points)
- DE matrix writers share the gene, sample and annotation labels for raw
  counts, normalized counts and VST. File retirement, permanent pruning and
  reuse bindings check the same seal fields for their quantification proofs.
  [DE labels and retention proofs](WP4.md#share-de-matrix-labels-and-quantification-proof-checks)
- Artifact copies and JSON reads share consumption and final verification.
  Retained views share the ownership predicate used by publication and recovery.
  Project reports keep only the quantification fields used by rendered runs.
  [Copy verification and report records](WP4.md#share-copy-verification-and-build-report-records-directly)
- SRA tests share completed-run fixtures and verify that an archive alias
  binds to the selected download in both the execution and evidence paths.
  [Archive extraction and recovery fixtures](WP5.md#share-archive-extraction-and-recovery-fixtures)
- Download history, publication resource limits and active-storage tests
  share the project and HTTP fixture. Active-storage refusals use the same
  typed failure assertion.
  [Download fixtures](WP5.md#share-download-history-and-storage-admission-fixtures)
- Shared publishing borrows the ingest witnesses. DE and correlation share
  the last use of a frozen analysis request, and the archive scheduler uses
  the runs returned by its scoped source-refresh lookup.
  [Publication and scheduler cleanup](WP4.md#share-the-final-frozen-request-read-and-borrow-blob-inputs)
- Publication tests share the cancellation, output-change and catalog-change
  setup where they exercise the same wait. Formula-budget tests check both
  native matrices with one set of bounds. The batch removed 12 Rust lines
  and passed the independent scientific references and exact pipeline replay.
  [Publication and formula fixtures](WP5.md#share-publication-wait-and-formula-bound-checks)
- Commit and retirement use one bounded verification walk. Trash and restore
  still require the complete receipt, and an interrupted purge checks each
  surviving file. The retirement path reuses its receipt without collecting
  and sorting another inventory.
  [Shared payload verification](WP4.md#share-commit-and-retirement-payload-verification)
- Four ingest producers persist authenticated digests through the common
  generation commit. Restoring and saving cached digests share the sealed
  file metadata check. [Ingest digest publication](WP4.md#persist-ingest-digests-at-generation-commit)
- Shared collection reuses one catalog connection under each blob lock
  and skips writes for reconciled owners. The 520-blob replay preserved
  collection decisions and all 1,024 project views. Preview opened 57%
  fewer SQLite connections. [Shared collection scale](WP6.md#qualify-shared-collection-with-520-blobs)
- Generation collection checks lineage on the connection that reads the
  committed seals. Preview of 603 generations prepared 22 SQL statements
  instead of 1,226. All decisions and published exports matched.
  [Generation collection scale](WP6.md#reuse-lineage-statements-during-generation-collection)
- Local reference publication defers source authentication to sealing.
  Controlled fresh HFS+ builds saved one read of both source files and
  reproduced all five outputs. HFS+ retirement verifies the recorded
  seal digest directly and refuses same-size edits or replacement.
  [Coarse-timestamp verification](WP1.md#trim-coarse-timestamp-reads-during-reference-publication-and-retirement)
- Trimmed FASTQ publication builds registrations from the witnesses as it
  captures them. JSON writes use the open staging descriptor, and native
  analysis tests reuse the generation verifier assertion.
  [Publication cleanup](WP4.md#reuse-trimmed-read-witnesses-and-json-staging-descriptors)
- Atomic publication uses one staging-file API. Archive extraction uses the
  common hashing writer, and six native paired-archive trials matched every
  request and count and read digest.
  [Staged publication](WP4.md#share-the-staged-file-and-extraction-digest-writer)
- Input trash and restore authenticate the two names of a new hard link
  through the same file. Each trial skipped one complete read of a
  28.9 MB archive and kept the count and archive digests.
  [Linked input cleanup](WP1.md#authenticate-both-cleanup-names-through-one-inode)
- Cross-filesystem input cleanup authenticates the bytes during a bounded
  copy. Five APFS and HFS+ pairs restored the same archive registration and
  preserved native counts, with similar elapsed times.
  [Cross-device input cleanup](WP1.md#authenticate-cross-device-cleanup-while-copying)
- Metadata recovery and refresh authenticate the saved data during parsing or
  copying. The paired APFS and HFS+ refreshes preserved the installed and
  historical tables with similar timing and digest volume.
  [Metadata recovery and refresh](WP4.md#authenticate-metadata-during-recovery-and-refresh)
- Two forced stops of a disposable Ubuntu ARM64 guest exercised eight shared
  copy handoffs and six collection handoffs. Ext4 replayed its journal and
  the reopened catalogs passed integrity checks. RNAA preserved the
  unrecorded staging file and recovered each managed copy, trash, restore,
  and purge operation.
  [Abrupt guest shutdown](WP6.md#recover-shared-storage-after-abrupt-ubuntu-guest-shutdown)
- The December 1 worktree passed formatting, strict workspace Clippy, and
  1,146 instrumented tests on macOS ARM64. The analysis crate recorded
  96.45% line coverage. All 282 CLI integration tests passed.
  [Workspace coverage](WP5.md#measure-coverage-on-the-december-1-worktree)
- Sealing finds required outputs with the inventory's existing sort order.
  The lookup-only benchmark improved across three to 8,192 files. The
  missing, empty, and equivalent-path cases and the exact scientific replay
  passed. [Generation output lookup](WP4.md#find-required-generation-outputs-in-the-sorted-inventory)
- Fresh archive publication verifies the complete payload after its source
  check and records the seal in the publication transaction. HFS+ archive
  SHA-256 passes fell from three to two. APFS needed one pass throughout.
  [Archive verification](WP1.md#authenticate-fresh-archives-once-after-the-source-check)
- Twelve current release downloads measured one SHA-256 pass for APFS
  generations and two for HFS+ generations with either transfer-cache
  placement. HFS+ file observations stayed equal through same-second
  rewrites, including four with the user immutable flag set. Both
  publication rewrite regressions passed on HFS+.
  [Archive placement and rewrite measurements](WP1.md#measure-archive-verification-across-cache-and-generation-volumes)
- Registry, lineage and payload verification reuse the seal's sorted
  paths directly. All 603 collection decisions and six catalog digests
  matched. [Sorted seal verification](WP4.md#reuse-seal-order-for-registry-lineage-and-payload-verification)
- The CLI shares status assertions and injected registration failures.
  Thirty-one focused tests passed, including the exact scientific replay.
  [CLI fixture cleanup](WP5.md#share-cli-outcome-assertions-and-publication-failure-fixtures)
- Scientific policy checks reuse the recorded project root from the
  same bounded query as the settings. Strict export of the 200-library
  project used 1,018 fewer SQLite preparations at the median and
  reproduced all 19 files. [Catalog settings query](WP4.md#read-project-settings-and-their-recorded-root-together)
- Verified payloads retain seal order for lookup, historical reuse, and
  retirement. Collection reports matched for 128 live candidates and
  again for their 128 retirement receipts. All trashed payloads matched
  their original digests. [Ordered payload verification](WP4.md#return-verified-payloads-in-seal-order)
- Strict export checks each run under its lock during current request
  verification and again in the publication transaction. This saved
  801 SQLite statement starts at the median on 200 libraries and
  reproduced all 19 files. [Run policy verification](WP4.md#verify-strict-export-run-policies-under-the-run-lock)
- A prepared seal owns its scientific request through rollback and
  retry. Retirement checks share a cached query, and disk admission
  no longer builds a list for each destination subset. Cohort, export
  and reference tests share more fixture code.
  [Seal and fixture cleanup](WP4.md#keep-the-scientific-request-with-its-prepared-seal)
- SRA and dependency recovery tests share catalog, seal and resource
  assertions. All 44 focused integration tests passed.
  [Recovery fixture cleanup](WP5.md#reuse-sra-and-dependency-recovery-assertions)
- Complete ingest bundles share the final payload verification after
  their source check. Fresh HFS+ reference builds hashed 1,478,924 fewer
  bytes and reproduced all five reference outputs.
  [Ingest publication verification](WP1.md#authenticate-complete-ingest-bundles-after-the-source-check)
- The final ingest publication check authenticates inputs with the
  payload. Fresh HFS+ reference builds skipped a digest pass over the
  993,045 input bytes and matched all five reference outputs.
  [Ingest input verification](WP1.md#authenticate-ingest-inputs-in-the-final-publication-check)
- Historical witness lookup skips the inventory scan for paths outside
  the verified payload. Storage and CLI checks passed, including exact
  scientific replay. [Historical witness lookup](WP4.md#keep-historical-witness-lookups-within-the-verified-payload)
- DE moves its imported counts and labels into the fitting matrix and
  reuses its effective-length buffer when making offsets. The 96-sample
  comparison used 10.39 MiB less peak RSS and matched all five HDF5
  outputs. All 70 focused tests passed, including the 45-table replay.
  [DE working buffers](WP2.md#reuse-the-imported-count-and-length-buffers)
- Publication and retirement verify paths against the sorted seal
  inventory. Five paired trials retired 128 generations each, with
  identical inventory and output digests. The crash test also verifies
  refusal and recovery for a corrupted partial-purge receipt.
  [Retirement verification](WP4.md#verify-retirement-and-publication-against-the-sorted-file-inventory)
- Temporary project setup, measured CLI commands and job-attempt
  assertions share the test fixtures. The changes removed 110 Rust
  test lines. Repeated six-line windows cover 0.6% of the CLI tests.
  [CLI fixture cleanup](WP5.md#share-temporary-projects-and-measured-cli-commands)
- Live seal reads check retirement in the same query. In paired 200-library
  transcript exports, median SQLite statements fell from 2,544 to 2,144.
  All 400 payloads and seven catalog tables matched. Median wall time was
  3.272 seconds before and 3.290 seconds after.
  [Live generation seals](WP4.md#check-retirement-when-reading-live-generation-seals)
- File cleanup uses explicit project, run, and source receipt scopes with
  a common verifier. The batch removed eight Rust lines. All 124 focused
  tests passed, including recovery and the exact scientific replay.
  [File cleanup receipts](WP4.md#make-file-cleanup-receipt-queries-explicit)
- Resource admission and storage crash tests share their fixtures. The
  batch removed 80 Rust test lines. All 121 focused storage tests passed.
  [Reservation and recovery fixtures](WP5.md#share-reservation-and-crash-recovery-fixtures)
- Shared-result copies use the common authenticated artifact publication
  path. The source handle supplies the JSON bound after a resume. All
  188 focused tests passed. The batch removed eight production Rust lines.
  [Shared-result artifact I/O](WP4.md#reuse-witnessed-artifact-io-for-shared-results)
- CLI tests share project setup and configuration edits. CLI workers and
  storage recovery fixtures share a bounded wait. The batch removed 37 Rust
  lines overall. All 250 focused tests passed.
  [CLI setup and waits](WP5.md#reuse-cli-setup-configuration-edits-and-waits)
- HTTP transfer reuses an existing durable checkpoint at the same offset.
  The HFS+ probe reproduced identical file observations after same-size
  rewrites. The final archive digest check rejected the rewrite.
  [HTTP checkpoints and HFS+ evidence](WP1.md#keep-durable-http-checkpoints-at-the-same-offset)
- The CLI dependency graph resolves three fewer packages on each release
  target. Metadata still negotiates gzip and payload transfers use identity
  encoding. The stable registry audit reports zero mismatches.
  [Dependency measurements](../../validation/dependencies/README.md)
- Disk-pressure tests and shared analysis use common fixtures. Artifact
  copying and source metadata sizing reuse the existing publication paths.
  The batch removed 16 Rust lines and 18 superseded debug executables.
  [Fixture and copy validation](WP5.md#share-disk-pressure-and-shared-analysis-fixtures)
- Correlation publication carries its admitted producer digests forward.
  The HFS+ fixture hashed 9.5% fewer bytes, and all 12 APFS and HFS+ trials
  produced identical HDF5 output digests. Late rewrites still fail in both
  local and shared publication.
  [Correlation publication measurements](WP4.md#reuse-admitted-correlation-output-digests)
- Selected preprocessing and quantification manifests are read under the
  verification pin. Preprocessing recovery skips its second retirement
  lookup, and producer identity checks use the common manifest schema rule.
  [Manifest verification](WP4.md#read-selected-manifests-under-the-verification-pin)
- Publication batches scalar catalog sizes and caches history queries.
  The six-library preprocessing and quantification workflow used 233 fewer
  median SQLite statement starts, and DE used 24 fewer. All tested scientific
  request and output digests matched.
  [Publication catalog measurements](WP6.md#batch-publication-catalog-size-queries)
- The download service and transfer batches share cancellation and joining.
  Batches share their project inputs and cap threads by queued runs. The
  consolidation removed 39 Rust lines.
  [Download worker validation](WP4.md#share-download-worker-shutdown)
- Correlation admission and reference planning tests share more setup.
  Removing nalgebra's unused macro crate takes one package out of the CLI
  graph on each release target. All 58 focused tests passed.
  [Fixture validation](WP5.md#reuse-correlation-admission-and-reference-planning-fixtures)
- Configuration parsing shares the CLI's method and mode names. The
  quantification scheduler uses the existing archive preference check and
  skips its idle probe while external work remains pending. The batch
  removed 32 production Rust lines. All 117 focused tests passed.
  [Parser and scheduler validation](WP4.md#share-method-parsers-and-extraction-queue-checks)
- Artifact and HTTP streams classify files once for digest metrics.
  Downloads reuse the selected remote list. All six loopback trials
  matched their request, payloads, and digest counters.
  [Download measurements](WP1.md#classify-digested-files-once-per-stream)
- Recovery tests share restart assertions, fixtures for sources with and
  without publisher checksums, and deliberate payload overwrites. The
  batch removed 55 Rust test lines.
  [Recovery fixture validation](WP5.md#share-restart-assertions-and-recovery-setup)
- Artifact writers share the conversion from an encoded byte digest to a
  manifest witness. Current-file checks share their typed error path.
  External abundance declarations use one entry point and the eight-run
  contrast fixture loads its reference index once.
  [Manifest and declaration validation](WP4.md#share-manifest-witnesses-and-external-count-declarations)
- Native HDF5 readers reuse validated layout metadata. The 400,000-row
  trials kept identical decoded fingerprints. Direct offset reads were
  slower for both formats, so numeric windows still use the library reader.
  [Native HDF5 layout validation](WP4.md#reuse-validated-native-hdf5-layout-metadata)
- Catalog transactions, generation verification and input restore checks share
  one maintenance-lock helper. Input-binding verification holds one lock for
  all producer checks. The change removed 19 production Rust lines.
  [Generation lock validation](WP4.md#reuse-the-generation-lock-for-binding-verification)
- Publication, retirement, and reuse share one file-presence tracker over
  their sorted inventories. Live verification uses one byte of tracking per
  file on ARM64. Retirement alone collects the present witnesses it records.
  [Payload inventory validation](WP4.md#share-sorted-payload-presence-tracking)
- Reference scans share compiled annotation patterns and preserve the first
  valid transcript mapping. Analysis and quantification share store opening.
  The batch removed 17 Rust lines.
  [Reference and publication validation](WP4.md#reuse-reference-annotation-patterns-and-store-opening)
- Adjustment delegates ID and finite-value validation to its matrix writer.
  Six paired dev-profile trials reproduced the adjusted matrix and design
  bytes, with median wall time 7.7% lower and peak RSS 15.8% lower.
  [Adjustment validation](WP4.md#validate-adjusted-matrix-rows-once-before-publication)
- Selected-generation lists enforce their row and byte budgets. Strict
  export pins current count paths for the eligible cohort when checking DE
  requests. [Generation inspection](WP4.md#apply-inspection-limits-to-selected-generation-lists)
- Top-k selection counts undefined cells during edge selection. The
  optimized-crate build ran 0.7% faster for Pearson and 2.8% faster for
  Bicor in paired 3,000-gene trials with identical output digests.
  [Top-k tile measurements](WP2.md#count-undefined-coefficients-during-top-k-selection)
- DE request construction derives the formula and samples from their existing
  sources. Producer and catalog verification avoid repeated request hashing
  and sorting. The batch removed 33 Rust lines.
  [DE request construction](WP4.md#derive-de-requests-from-the-effective-configuration)
- Typed benchmark and test fixtures use the production publication runner.
  The batch removed 18 Rust lines across the workspace.
  [Publication fixture validation](WP4.md#publish-typed-fixtures-through-the-stage-runner)
- Reference selection reuses the catalog's validated analysis fingerprint.
  Fresh and reused reference requests construct input identities by role.
  [Reference fingerprint validation](WP4.md#reuse-the-validated-reference-fingerprint)
- Historical download reuse shares sealed file lookup with verified readers
  and relies on the registry already checked against the seal.
  [Reuse screening](WP4.md#reuse-seal-and-registry-checks-during-download-screening)
- Shared view copies and Linux reflinks sync their staged file once before
  installation. Manifest copies share the verified streaming copy.
  [Shared view staging](WP4.md#sync-shared-view-staging-once-before-installation)
- Correlation annotation and reuse share the typed sidecar contract. DE and
  correlation pass typed outputs through manifest writing.
  [Sidecar contract](WP4.md#share-the-typed-correlation-sidecar-contract)
- Resumed input cleanup syncs the destination directory before removing the
  source and uses the existing shared-inode check for a surviving hardlink.
  [Input move recovery](WP4.md#complete-durable-input-moves-during-recovery)
- Four model tests share typed metadata and model preparation, removing 68
  Rust test lines. [Design fixture](WP5.md#share-the-typed-design-test-fixture)
- Cargo's targeted feature selection removed four packages from the lockfile.
  The annotation benchmark uses the typed sidecar contract.
  [Dependency and benchmark checks](../../validation/dependencies/README.md)
- DE and correlation use the same output contracts for local and shared
  reuse. [Analysis reuse contracts](WP4.md#share-the-analysis-output-contract-across-reuse-paths)
- Native preprocessing and quantification plan FASTQ decoding from their
  request witnesses. [FASTQ planning](WP4.md#plan-fastq-decoding-from-the-request-witnesses)
- FASTQ lane validation retains input positions through decoder opening.
  [Lane lookup](WP4.md#open-fastq-lanes-by-their-validated-input-positions)
- Native read stages move captured witnesses into their manifest data.
  The fasterp sinks borrow their shared disk reservation.
  [Read stage ownership](WP4.md#transfer-fastq-witnesses-and-preprocessing-reservations-directly)
- Quantification uses the prepared state directly through the lifecycle.
  [Quantification stage state](WP4.md#carry-quantification-state-through-the-stage-runner)
- Preprocessing transfers the original trimmed-read witnesses into publication.
  Raw and trimmed input selection share their witness lookup.
  [Read witnesses](WP4.md#publish-the-original-trimmed-read-witnesses)
- Correlation uses its prepared request through the stage runner and releases
  metadata scratch before execution.
  [Correlation stage state](WP4.md#prepare-correlation-requests-within-the-owning-stage)
- DE and normalization build and reconcile requests from their selected cohort
  and publish directly from their lifecycle phase.
  [DE request ownership](WP4.md#prepare-de-requests-from-the-owned-cohort)
- Reusing the selected reference took one fewer SQLite statement in the
  20-transcript probe. [Reference selection](WP4.md#validate-an-unchanged-reference-selection-once)
- Extraction history checks the original artifact roles and opens child lock
  descriptors only for fresh decoding. [Extraction reuse](WP4.md#check-extraction-roles-before-starting-a-decoder)
- Kallistors 0.6.3 shares hdf5-pure 0.48.0 with RNAA and reads concatenated
  gzip FASTA directly on one CPU. The replay matched five payload digests
  and eliminated decoded staging. [Direct indexing](WP1.md#use-the-released-single-cpu-gzip-index-builder)
- A checksum-free completed-range response must match the saved strong
  ETag and effective URL. [Resume verification](WP1.md#require-current-version-proof-for-completed-range-responses)
- Analysis stages get engine identities from storage. The standalone
  stages graph fell from 346 to 216 normal and build packages on macOS
  ARM64. [Dependency evidence](../../validation/dependencies/README.md)
- Extraction source verification, QC assessment and input restore share
  the role-filtered registration query used by progress reporting.
  [Role-filtered reads](WP4.md#select-run-registrations-by-artifact-role)
- Preprocessing and quantification carry typed requests through publication.
  The catalog probe reproduced the request encoding and removed two quant
  wrappers. [Read-processing requests](WP4.md#carry-typed-read-processing-requests-through-publication)
- Analysis registration uses the producer's output digests and sizes shared
  views once per admission. [Publication witnesses](WP4.md#register-analysis-outputs-from-the-producer-witnesses)
- Download-state reconciliation, FASTQ selection and count admission read
  their required catalog roles. [Ingest registration reads](WP4.md#limit-ingest-and-count-admission-to-the-required-artifact-roles)
- Retained-view migration shares the live-view disk estimate and adds
  allowances for its receipts and owner records.
  [Disk sizing](WP4.md#share-disk-sizing-for-live-and-retained-views)
- Retained-view planning counts compact JSON within the descriptor cap
  using the same encoder as publication.
  [Metadata sizing](WP4.md#measure-retained-view-metadata-in-the-bounded-encoder)
- Named HTTP resume authenticates and appends through one descriptor,
  with replacement tests on APFS and journaled HFS+.
  [Checkpoint resume](WP1.md#hold-the-authenticated-descriptor-through-named-http-resume)
- HTTP transfers reuse connections on each download thread while the
  origin and effective timeouts match.
  [Connection reuse](WP1.md#reuse-http-connections-across-downloads)
- A first TSV correlation inspection captures shape and SHA-256 in one
  scan. Journaled HFS+ saves one full digest.
  [Matrix inspection](WP1.md#inspect-correlation-shape-while-authenticating-a-new-tsv)
- Retention and cleanup carry forward the input binding digest verified
  by the catalog reader. [Binding receipts](WP4.md#reuse-authenticated-input-binding-digests)
- Cleanup verifies count and producer payloads per run group. A 32-file
  HFS+ preview used 94.5% fewer SHA-256 bytes.
  [Cleanup run proof](WP1.md#verify-generation-payloads-once-per-cleanup-run)
- Cleanup verifies each producer registry once when planning a run. The
  32-file APFS preview used 179 SQLite statements, down from 434.
  [Cleanup catalog proof](WP1.md#verify-the-cleanup-catalog-once-per-producer)
- Durable cleanup receipts share generation and binding catalog checks.
  Status for 32 APFS receipts used 17 SQLite statements, down from 265,
  and restore reproduced all original registrations and file digests.
  [Durable cleanup receipts](WP1.md#share-catalog-verification-across-durable-cleanup-receipts)
- Cleanup planning shares one count selection per run and stamps the
  descriptors with the verified producer digests. The 32-file APFS
  preview used 84 SQLite statements, down from 179.
  [Cleanup planning](WP1.md#plan-cleanup-from-one-count-selection-per-run)
- Shared ownership validation reuses the project snapshot reader. The
  64-owner APFS preview used 1,228 SQLite statements, down from 1,420,
  with identical collection decisions.
  [Shared ownership snapshots](WP4.md#validate-shared-ownership-in-one-project-snapshot)
- Applied shared collection reuses the locked blob connection through
  recovery. In the 64-blob APFS replay, trash and purge each opened 67
  SQLite connections, down from 259 and 323, with matching file and catalog
  outcomes. [Shared collection transitions](WP4.md#reuse-the-locked-blob-connection-through-collection-and-recovery)
- Quantification loads the index from the worker group's frozen witness.
  The four-worker benchmark reproduced the same abundance digest and
  index load counts. [Frozen index](WP4.md#load-the-frozen-index-directly-from-the-quantification-group)
- Count verification uses the selected count paths and reference witness
  for admission, recovery, and strict export.
  [Count verification](WP4.md#use-the-selected-paths-and-reference-in-count-verification)
- Download publication carries forward one set of output witnesses. The
  28.9 MB archive replay reduced the retained admission allowance by about
  12 KiB, with matching archive digests and one SHA-256 pass on APFS and
  two on journaled HFS+.
  [Download publication](WP1.md#carry-download-witnesses-directly-into-publication)
- Deadline fences take a typed error source. Direct closure constructors are
  available to test builds through the runtime's test-support feature.
  [Cancellation and deadline API](../../docs/adr/0053-use-typed-cancellation-and-deadline-sources.md)
- Correlation admission and preprocessing contention tests share fixture
  setup. All 42 focused tests passed, including the format tests.
  [Fixture consolidation](WP5.md#share-correlation-admission-and-preprocessing-pressure-fixtures)
- FASTQ admission reuses validated mate assignments and a single codec
  sizing probe. Three required file checks use the common witness method.
  [Read planning and witness verification](WP4.md#size-fastq-inputs-from-the-validated-lane-layout)
- External abundance verification checks the declared index against the frozen
  reference selection and shares the stage-manifest request operations.
  [Reference binding and verification](WP4.md#verify-external-counts-against-the-selected-index)
- Per-run count paths and the input binding come from one catalog selection.
  The six-library replay used 12 fewer SQLite statements in strict DE export
  and six fewer in warm DE and quantification, with matching selected heads
  and table digests. [Count selection](WP4.md#read-count-paths-and-input-binding-in-one-selection)
- Native export and shared DE validation use one schema mapping. External
  abundance uses a typed declaration record, and grouped-import tests share
  table fixtures. [Schema checks and scientific replay](WP4.md#share-native-analysis-schema-checks)
- Unpublished cleanup reuses the inventory tracker and checks each receipt's
  terminal owner and published references in one query. A 32-container
  preview used 58 SQLite statements, down from 90, with identical reports.
  [Unpublished cleanup verification](WP4.md#verify-unpublished-cleanup-receipts-with-the-shared-inventory-tracker)
- Retention binding checks reuse the cleanup graph's consumer seals and
  read permanent pruning edges in one query. A six-binding preview used
  52 SQLite statements, down from 59, with identical reports.
  [Retention graph verification](WP4.md#reuse-the-cleanup-graphs-committed-seal-for-retention-bindings)
- Generation cleanup reuses producer inventories and seal digests from its
  verified graph. The 15-generation preview used 50 SQLite statements,
  down from 58, with matching reports and refusal of altered producer claims.
  [Producer lineage verification](WP4.md#verify-producer-lineage-from-the-captured-cleanup-graph)
- TSV and HDF5 selection verify decoded rows through one digest, and
  known passthrough scans omit row hashes. TSV selection fell from 810
  to 648 ms on the 16,384-row fixture with matching output digests.
  [Gene-selection replay](WP4.md#share-verified-gene-selection-rows-across-tsv-and-hdf5)
- Download, FASTQ registration, and count reconciliation share one file record.
  The six-library replay matched 12 scientific request digests, 24 payload
  digests and the FASTQ decode and hashing counters.
  [Ingest file records](WP4.md#use-one-file-record-through-ingest)
- Download publication uses the installed file records and verifies their
  completed HTTP receipts. Paired FASTQ and archive replays matched request
  and payload digests, and a changed receipt refused publication.
  [Download receipt verification](WP4.md#bind-transfer-receipts-to-the-installed-download-records)
- Run metadata uses bounded groups of SQL parameters. Inserting 48 fields
  for each of 200 runs took 806 SQLite statements, down from 10,206,
  with exact catalog readback.
  [Run metadata replay](WP4.md#batch-catalog-inserts-for-run-metadata)
- Sample planning merges technical runs into one row per biological sample
  using the catalog's identity rules. The 2,400-run replay produced an identical plan and
  lowered median time from 63.88 to 27.24 ms and peak RSS from 66.56 to
  28.46 MiB. [Sample grouping replay](WP4.md#merge-technical-run-metadata-while-reading-sample-sheets)
- QC admission requires a selected sealed preprocessing report. Reports use
  the current DE provenance record and the CLI uses canonical spellings.
  The cleanup passed 103 focused tests across the verification runs,
  formatting, and strict Clippy for the affected crates.
  [Compatibility removals](../../docs/adr/0055-require-current-qc-evidence.md)
- Design-only export reuses the authenticated DE model check used by
  correlation. The 200-library replay matched all five file digests and
  proof records. [Design validation](WP4.md#share-validated-de-design-checks-with-export)
- A 101-coefficient model exposed determinant range loss in published
  rsdeseq2 0.7.0. An isolated upstream patch completed the 200-library
  workflow and matched all eight scientific table digests on the 16-level
  control. [Wide-design qualification](WP3.md#coxreid-determinant-range-in-wide-designs)
- Native and shared DE write one final manifest using producer digests.
  The `matrix-ci` replay reproduced the scientific request and ten
  exported file digests in all 12 trials. The batch removed 123 Rust lines.
  [DE manifest replay](WP4.md#write-the-complete-de-manifest-once)
- Removed the unused `NEW` run state, the implicit legacy seal version,
  a redundant active-cohort reader, and four unused initialization directories.
  [Current catalog cleanup](WP4.md#remove-unused-run-and-lineage-compatibility)
- Native and shared correlation write their final manifest once. All
  12 paired replay exports matched 11 scientific file digests, and the
  median correlation run used one fewer whole-file digest pass.
  [Correlation manifest replay](WP4.md#write-the-complete-correlation-manifest-once)
- Local and shared analysis reuse require agreement between the typed input
  witnesses, request descriptor, producer manifest, and sealed outputs.
  Eight strict replay exports matched all 11 scientific file digests.
  [Reuse evidence](WP4.md#verify-the-same-analysis-records-for-local-and-shared-reuse)
- External abundance verification accepts alternate paths to the same run
  directory. Five strict exports matched all 11 scientific file digests.
  The single borrowed TSV row parser dropped two direct runtime
  dependencies from `rnaa-formats`.
  [External abundance replay](WP4.md#verify-declared-abundances-through-project-aliases)
- Single-run and pooled DE import use their already selected abundance
  receipts. Eight strict exports matched the request and all eight scientific
  file digests. The batch removed 52 Rust lines.
  [Import receipts and replay](WP4.md#pass-selected-receipts-through-transcript-import)
- Transcript import keeps one normalized ID per transcript and frees the
  transcript-to-gene map before decoding the remaining samples. Peak RSS
  fell from 47.9 to 41.9 MiB in the 24-library debug benchmark. Median
  import time was 783 ms before and 794 ms after.
  [Transcript index measurements](WP4.md#store-each-transcript-id-once-during-import)
- DE jobs execute directly and capture receipts in the collection used for
  their final manifest. The batch removed 37 Rust lines. All 91 focused
  tests, formatting and strict Clippy for the affected packages passed.
  [DE job and publication](WP4.md#execute-the-de-job-directly)
- Analysis publication plans use existing receipts for local metadata and
  private request files. In the HFS+ replay, DE and correlation hashed less
  data. Eight strict exports matched both requests and 13 scientific files.
  [Publication inventory measurements](WP1.md#size-analysis-publication-from-frozen-receipts)
- Sealing and commit reuse the authenticated inventory for copied inputs
  with exact path, size and digest matches. Median HFS+ SHA-256 volume fell
  by another 3.22 MB for DE and 2.20 MB for correlation. Eight strict exports
  matched both scientific requests and all 13 scientific file digests.
  [Sealing and commit measurements](WP1.md#authenticate-copied-inputs-through-the-payload-inventory)
- Sparse edge adjustment uses fixed-width scratch records. Two Pearson
  threshold fixtures cut median debug runtime by 9.5% and 13.1%. Eight
  strict exports matched both requests and all 13 scientific files for
  their respective workloads.
  [Sparse edge measurements](WP2.md#write-fixed-width-scratch-records-for-sparse-edge-adjustment)
- Sparse correlation reserves the fixed-width scratch bound and enforces
  it at the writer. A 1,988-gene network completed on a volume with
  2.27 GB available after its reservation fell from 2.67 to 1.86 GB.
  Its strict export matched both requests and all 13 scientific files.
  [Disk admission replay](WP2.md#admit-the-fixed-width-edge-scratch-bound)
- Threshold correlation accounts for coefficient width from the cutoff.
  At cutoff 0.6, the 1,988-gene fixture's HDF5 estimate fell 69.7% and
  passed admission under a 640 MiB cap. Strict export matched both
  request digests and all 13 scientific file digests.
  [Output cap replay](WP2.md#bound-coefficient-text-for-threshold-output)
- Sparse edge annotation now uses native HDF5 throughout. Its TSV
  and CSV exports still preserve decoded fields and exact values.
  [Annotation cleanup](WP4.md#retire-annotation-of-tsv-era-sparse-edge-payloads)
- FASTQ lookup uses the active registry. A restore of superseded extraction
  files leaves them outside that registry. Reuse of six count generations
  used 18 fewer SQLite statements and matched all six abundance digests.
  [Registry replay](WP1.md#read-the-active-fastq-registry-directly)
- Cross-device input cleanup verifies the installed copy and uses the
  receipt state during path validation. Actual HFS+ and APFS trash and
  restore each removed one full digest pass over a 28.9 MB archive.
  [Copy verification replay](WP1.md#verify-the-installed-cross-device-cleanup-copy)
- Report and export planning use joint head and output snapshots. The
  200-library report matched exactly and used five fewer SQLite statements.
  Both strict export modes matched their request and file digests.
  [Paired replays](WP4.md#read-report-and-export-receipts-with-their-generation-heads)
- Reference mapping validation stores one key per normalized transcript.
  At 12,000 transcripts, median validation fell from 65.65 to 53.57 ms
  with identical mapping summaries and reference payload digests.
  [Paired reference builds](WP1.md#store-one-transcript-id-during-reference-mapping-validation)
- Removed three unused ingest states from the scheduler, readers and
  catalog. RNAP version 2 requires a fresh project. The 106 focused tests
  covered current workflows and rejection of earlier catalogs.
  [Ingest state cleanup](WP1.md#remove-unused-ingest-states)
- Module detection uses the retained neighbour lists directly. Connected
  components no longer build a second adjacency list, and Louvain borrows
  the initial graph. Both modes matched all scientific payload digests
  in paired CLI replays.
  [Paired module replays](WP2.md#reuse-the-retained-module-neighbours)
- Correlation annotation writes directly to the staged TSV or HDF5
  writer. All three sidecar digests and their admission bounds matched.
  [Annotation writer replay](WP4.md#write-correlation-sidecars-directly-to-their-staged-outputs)
- Removed fixture-only generation and resource pool verification wrappers.
  The fixtures use exact generation heads and production bundle admission.
  [Shared verification paths](WP4.md#verify-the-selected-head-through-the-production-api)
- Generation publication encodes each inventory once for both the catalog
  and the seal file. The 12-library replay matched the scientific requests
  and every scientific payload digest.
  [Seal replay](WP1.md#write-the-catalog-inventory-directly-to-the-seal-file)
- Verified lineage shares each validated seal between the report and the
  payload check. Full history used 84 fewer SQLite statements across 15
  generations, with byte-identical JSON and the same hashing work.
  [Paired lineage runs](WP4.md#reuse-validated-lineage-during-payload-verification)
- Progress reads run fields and the declared identity in one query.
  Both status workloads used three fewer SQLite statements and matched
  their prior JSON output.
  [Paired progress runs](WP1.md#read-progress-and-biological-identity-in-one-query)
- Removed the unused standalone resource-pool recovery and airway-only
  concordance entry points. All 27 resource tests passed. The documented
  concordance report produced byte-identical JSON on the airway fixtures.
  [Removed entry points](../../docs/adr/0063-remove-unused-recovery-and-concordance-entry-points.md)
- Retired download-state inference from registered files. Status preserves
  failed transfers and their diagnostics. The batch removed 101 Rust lines
  and saved five to six statements on the paired status fixtures.
  [Recorded download outcomes](WP4.md#keep-the-download-outcome-recorded-by-its-owner)
- Count reuse verifies the manifest input list against its recorded request
  once. Local and shared checks no longer clone and sort both input lists
  separately. Formatting, strict Clippy for the touched crates, and 87
  focused tests passed, including the exact tiny-pipeline replay.
  [Count storage contract](../../docs/quant-storage.md#format-and-identity)
- Count reconciliation reuses the QC decision it just recorded. Historical
  selection uses the request digest already matched by lookup. The replay
  saved 48 SQL statements per repeat run and verified all 96 count
  requests and 288 payloads. The batch removed 36 Rust lines.
  [Paired count reuse measurements](WP1.md#reuse-the-current-qc-decision-and-historical-count-request)
- Reference and run policy checks read settings with the records they
  validate. The replay matched 96 request digests and 144 payloads. Median
  SQLite statements fell by 462 in fresh quantification and 145 on repeat
  invocation. Fresh median wall time increased by 0.706 seconds.
  [Paired catalog measurements](WP1.md#read-current-reference-and-run-settings-in-one-snapshot)
- Giving counts priority when their ready queue exceeds the worker limit
  reduced median queue wait by 44% on 48 libraries and 55% on 96 libraries.
  Each trial loaded the index once. All 288 request digests and 432
  scientific payloads matched.
  [Paired dispatch measurements](WP1.md#prioritize-counts-when-the-queue-exceeds-the-worker-limit)
- Preprocessing uses spare CPU when the count queue is empty. Median
  wall time fell from 9.515 to 8.509 seconds on 48 libraries. The pinned
  200-library pair fell from 297.285 to 288.381 seconds, with more CPU
  time and 140 index loads compared with 67. All 496 request digests
  and 744 payloads matched.
  [Paired capacity measurements](WP1.md#use-spare-cpu-for-preprocessing-before-counts-are-ready)
- The count index stays available across short gaps in local preprocessing.
  Memory pressure can release it. In two 24-library pairs, index loads
  fell from 12 and 11 to 1 and 3. All 48 request digests and 72 payloads
  matched. Wall-time ranges overlapped.
  [Paired index retention measurements](WP1.md#keep-the-index-across-short-gaps-between-count-jobs)
- The pinned 200-library local replay completed in 279.481 seconds with one
  index load and 800 FASTQ decode passes. All 600 abundance and trimmed-read
  files matched their earlier SHA-256 digests. The 400 requests changed
  only in their engine provenance. [200-library replay](WP1.md#replay-index-retention-on-the-pinned-200-library-cohort)
- Two pairs of fresh release-profile workflows per cohort measured median
  download-to-export times of 96.78 → 91.14 seconds on 200 libraries and
  11.14 → 9.25 seconds on eight yeast libraries. All 208 abundance files and
  the previously qualified scientific exports matched. The 200-library
  quantification median rose from 40.73 to 44.02 seconds. Download in both
  cohorts and 200-library correlation and strict export exceeded the 8×
  memory ceiling in the current optimized build.
  [Paired workflow measurements](WP6.md#compare-both-download-to-export-workflows-in-release-builds)
- The four-worker download replay brought peak reservation to 7.21–7.40×
  RSS on the same two cohorts. All 208 request digests and 408 FASTQ digests
  matched. [Download memory measurements](WP6.md#size-download-memory-for-four-active-workers)
- The analysis catalog allowance brought 200-library correlation and strict
  export to 4.76–4.78× and 6.87–6.98× RSS across four paired runs. Both fresh
  optimized workflows passed all six memory bounds and matched the scientific
  output baselines. [Analysis and workflow memory](WP6.md#size-analysis-catalog-memory-on-the-pinned-cohorts)
- Two paired 200-library release trials found that one preprocessing
  thread used 23% more CPU, with overlapping wall times. A 512 KiB batch
  took 48.43 seconds versus 36.86 seconds for its 256 KiB control and used
  more peak memory. All six trials matched 400 requests and 600 abundance
  and trimmed-read payloads. The workflow retains two preprocessing threads
  and the code retains the 256 KiB limit.
  [Release preprocessing comparisons](WP1.md#compare-preprocessing-threads-and-batch-size-on-200-libraries)
- Moving the resource pool unlock ahead of the reservation directory sync
  raised median 200-library wall time from 40.14 to 46.53 seconds in two
  pairs. All 400 requests and 800 checked payloads matched in every trial.
  The change was discarded.
  [Resource release measurements](WP1.md#profile-resource-release-on-the-200-library-replay)
- Buffering compressed preprocessing writes reduced median 200-library
  wall time from 46.50 to 42.27 seconds and cumulative fasterp time from
  91.07 to 73.60 seconds. All 400 requests and 800 checked payloads matched
  in each trial. The Kallistors 0.6.4 replay matched the payloads and five
  reference files, loaded one index, and passed strict export.
  [Buffered output and dependency replay](WP1.md#buffer-compressed-preprocessing-output)
- The buffered build met the pinned 200-library timing target. The two
  archive comparisons reduced median preprocessing and quantification from
  44.23 to 40.00 seconds. The six-command median fell from 97.47 to 93.12
  seconds. A current yeast run and both current 200-library runs passed
  strict export, matched all qualified scientific outputs, and met all 18
  memory bounds.
  [Workflow qualification](WP6.md#qualify-buffered-workflows-on-both-pinned-cohorts)
- The revised Cox–Reid candidate matched two more wide-design closed
  forms within 10⁻¹⁰, covering subnormal final and intermediate products.
  All six prior direct values matched exactly. The 25 targeted tests and
  strict library Clippy passed against the patched 0.7.0 source.
  [Wide-design qualification](WP3.md#coxreid-determinant-range-in-wide-designs)
- Count reconciliation restores the original registrations and their
  shared ownership. Repairing 24 registrations saved 1,632 SQLite
  statements and reduced median time from 2.056 to 0.399 seconds, with
  every count request and abundance file preserved.
  [Paired count registration measurements](WP4.md#restore-original-registrations-during-count-reconciliation)
- DE covers cancellation and input or catalog changes in the shared
  publication wait. Correlation covers its manifest allowance, rollback
  lifetime, and shared-view rewrites. Seven publication tests and the
  scientific output replay passed after removing the repeated wait cases.
- Single-run ingest reads use the existing projection. Cohort and listing
  queries load sample annotations. Module execution validates its inputs
  through the same admission path after removal of the standalone validator.
- Retention proof reads pair each immutable binding with its consumer seal
  and hash the stored JSON. The bound-read probe used eight SQLite statements
  per lookup, down from ten, and all 3,072 results matched.
  [Paired receipt measurements](WP4.md#read-retained-binding-proofs-from-their-stored-receipts)
- Workspace size is 142,969 Rust lines across 597 files versus 143,170
  across 625 files at `eefa547`. Both totals count Rust files under
  `crates/` and `bench/`, including tests and new files in the current
  worktree. The separate `rnaa-stages` production count above includes the
  effect of moving modules into other crates. The workspace is 201 lines
  below baseline. Files under `tests/` or named `tests.rs` or `*_tests.rs`
  account for 50,846 lines, down from 63,040.
  Other Rust files, including inline tests and `test_support.rs`, account
  for 92,123 lines, up from 80,130. Denis Demin accepted this source
  reduction and the measured duplication results as completing the
  code reduction work for this approach.
  [Duplication audit](WP5.md#audit-duplicated-rust-blocks-across-the-workspace)
- The six-line duplication audit measured 0.7% across all current Rust
  sources and 0.6% in CLI integration tests, below the 5% test target.
  The current 12-line scan found zero matches.
  [Duplication audit](WP5.md#audit-duplicated-rust-blocks-across-the-workspace)
- README on two pages: met.

## Known load-sensitive tests

The download-worker tests now run in the main integration binary. The
publication fixture holds capacity during inspection and blob exclusion
through refusals. The unpublished-trash test now waits for maintenance
access, and the extractor retarget test releases the decoder over a FIFO.
The shared-copy test that previously hit its one-second admission deadline
now releases competing capacity in response to the observed denial.

The earlier restricted environment blocked loopback, process control and
resource coordination. Its 112 failures also occurred before the changes.

The 20 November digest-cache changes passed formatting, strict workspace
Clippy and all 988 workspace tests on macOS. The restart test covered warm
quantification, explicit lineage verification and same-size index replacement.
The release `micro-ci` quantification and DE counter gates passed. The earlier
release build reproduced all eight abundance digests in the public yeast
scheduler baseline and passed both matrix-reader snippets.

On Linux ARM64 with ext4, five fresh release runs passed the quantification
and DE counter gates after sharing the ownership polling interval and
checking the kernel's timestamp tick before accepting a recent digest.
Each run reproduced the six macOS abundance digests.
[Linux counter results](../../bench/baselines/2026-11-23-linux-arm64-counter-gate.json)

The typed analysis outputs, module PCA and prepared lease query passed
formatting, strict workspace Clippy and all 989 workspace tests. Release
`micro-ci` quantification, DE and module scenarios passed, as did quick memory
calibration. The tiny pipeline retains all 45 rounded digests. The new version
changes only the exact eigengene digest, with a maximum difference of
4.9 × 10⁻¹⁵.

The native DE fence migration passed formatting, strict workspace Clippy and
all 992 workspace tests. The exact scientific output-identity test passed.
The 250,000-row import fixture observed cancellation within its 200 ms limit.
Release `micro-ci` counter checks passed for quantification and DE.

The FASTQ fence migration passed formatting, strict workspace Clippy and all
994 workspace tests, including exact scientific output identity. Synthetic
release workloads reproduced all six abundance digests per workload across
the before-and-after trials. The release `micro-ci` counter checks passed in
quantification and DE. See [WP1.1](WP1.md#wp11-throttled-cancellation-probe).

The native matrix fence migration passed formatting, strict workspace Clippy,
all 995 workspace tests and both matrix-reader snippets. The exact scientific
output-identity test passed. The cancellation fixtures were rerun after replacing
exact probe counts with checks of the returned errors and incomplete output.
Release `micro-ci` counter checks passed for quantification and DE. Dense
correlation and TSV export reproduced the same output digests on both
benchmark datasets. See [WP1.1](WP1.md#wp11-throttled-cancellation-probe).

The result-table fence migration passed formatting, strict workspace Clippy,
all 996 workspace tests and both reader snippets. The exact scientific
output-identity test and release `micro-ci` quantification and DE counters
passed. The typed encoder cancellation regression verifies that a failed
probe stops further writes and returns its original error. DE and TSV export
reproduced the same output digests on both release benchmark datasets.
See [WP1.1](WP1.md#wp11-throttled-cancellation-probe).

The transfer fence batch passed formatting, strict workspace Clippy, all 997
workspace tests and the exact scientific output-identity test. Download
recovery passed after restoring lock-protected post-commit cleanup. Release
loopback runs reproduced the same payload for fresh and resumed transfers.
The first quantification counter check reported 196 whole-file digests against
a limit of 190. Four interleaved repeats per build reported 129–164 before and
136–170 after, and the quantification and DE gates passed on rerun. The later
reference-planning batch passed 26 reference tests and 11 FASTQ tests in
focused runs. See [WP1.1](WP1.md#wp11-throttled-cancellation-probe).

The SRA extraction fence passed 29 focused adapter and owned-stage tests,
three runtime fence tests, and 24 CLI SRA workflow tests. These cover timed
resource admission, cancellation during decoding, source retargeting,
generation reuse, and restart after a killed worker. Formatting and the
exact scientific output-identity test passed. See [WP1.1](WP1.md#wp11-throttled-cancellation-probe).

The resolver fence batch passed 26 resolver tests, nine samplesheet publication
tests, and three CLI metadata refresh tests. The exact scientific output
check reproduced all committed tiny-pipeline digests.
See [WP1.1](WP1.md#wp11-throttled-cancellation-probe).

The correlation preparation fence passed 63 focused stage tests, three CLI
contention tests, formatting and strict Clippy for the two changed packages.
The updated long-field fixture bounds the bytes consumed before cancellation.
The sidecar fixture proves a cached probe cannot authorize a rename. The
exact tiny-pipeline scientific digests matched. See [WP1.1](WP1.md#wp11-throttled-cancellation-probe).

The module enrichment fence passed 25 focused tests, formatting, and strict
Clippy for the changed packages. Module reference fixtures matched R, and the
tiny pipeline reproduced the committed scientific digests. The publication
fixture confirmed that cancellation after all outputs had been staged left
all seven prior files intact and removed staging.
See [WP1.1](WP1.md#wp11-throttled-cancellation-probe).

Combined release correlation and module trials reproduced all 13 scientific
output digests on both datasets. Catalog cancellation calls dropped by
72–88%. SQLite ownership queries and median wall time rose in both cases.
See [the release comparison](../../bench/baselines/2026-11-20-corr-module-fence.json).

The analysis request fence passed 55 focused tests, formatting, and strict
Clippy for the changed packages. The tests cover exact JSON and
floating-point round trips, cancellation during a cache read and before
replacement or removal, and shared and historical generation reuse. The
encoding fixture confirms the write serializes once and returns the
published bytes' SHA-256. The exact tiny-pipeline scientific digests
matched. See [WP1.1](WP1.md#wp11-throttled-cancellation-probe).

The sample metadata fence passed 50 focused core and stage tests, 13 CLI
tests, formatting, and strict Clippy for the changed packages. Coverage
includes late samplesheet cancellation, bounded native formula planning,
producer and custom matrix verification, and shared DE reuse. The tiny
pipeline reproduced the committed scientific digests.
See [WP1.1](WP1.md#wp11-throttled-cancellation-probe).

The payload publication fence passed 68 focused core and stage tests, 11
CLI tests, formatting, and strict Clippy for the changed packages. Coverage
includes cancellation immediately before blob installation and view
replacement, resumable copy prefixes, shared SRA views, and download and
reference publication. The tiny pipeline reproduced the committed scientific
digests. See [WP1.1](WP1.md#wp11-throttled-cancellation-probe).

HDF5 reads stopped reserving disk for private input copies. DE now reserves
memory for pooling, and output writes keep their disk allowances. Matrix
rows combine adjacent chunks, and quantification reads transcript identifiers
in bounded batches. Formats and retained HDF5 fixtures, focused stage and CLI
checks, and strict Clippy passed. The tiny pipeline matched its scientific
digests. The release `matrix-ci` benchmark reported zero private-copy bytes
for DE and top-k correlation. See [WP1.5](WP1.md#wp15-hdf5-read-in-place).

HDF5 authentication and parsing now share one descriptor. Readers carry its
identity through the final decoding check. The handoff and last-row mutation
tests, retained HDF5 fixtures, and 10 CLI tests passed as part of 53 focused
checks. Formatting and strict Clippy passed, and the tiny pipeline reproduced
the committed scientific digests. See [WP1.5](WP1.md#wp15-hdf5-read-in-place).

Quantification index preflight and admission, edge statistics, and download
storage scans now take the job's fence. Verification passed 62 focused stage
tests, 14 CLI tests, formatting, and strict Clippy. Cancellation released both
bundled index claims, and the tiny pipeline matched the committed scientific
digests. The release benchmark measured two FASTQ decode passes per file,
and its ownership query totals include forced and transactional checks.
See [WP1.1](WP1.md#wp11-throttled-cancellation-probe).

Fresh trimmed FASTQ now writes gzip. Plain retained generations still reuse
their existing files. The release cohort wrote 84% fewer trimmed payload
bytes and reproduced all decoded reads and quantification digests. Median
wall time rose from 1.943 to 2.289 seconds. Retention `none` left zero trimmed
files. Focused tests covered all-rejected QC, retained FASTQ and shared views.
See [WP1.4](WP1.md#wp14-compressed-trimmed-reads).

Quantification now joins and normalizes FASTQ lanes in bounded memory. The
paired CRLF benchmark eliminated 52.9 MB of temporary writes, preserved all
six abundance digests, and lowered median wall time from 1.089 to 0.997
seconds. Gzip decode volume stayed the same. Forty-four focused tests,
formatting, and strict Clippy passed. See [WP1.3](WP1.md#wp13-single-pass-fastq-validation).

Quantification uses one FASTQ decode per file when its streaming estimate
fits and reads are within the admitted length range. The paired LF and CRLF
benchmarks halved decode bytes and preserved all abundance digests. Exact
admission covers longer and shorter reads and tighter memory allowances.
Fifty focused tests, formatting, and strict Clippy passed.
See [WP1.3](WP1.md#wp13-single-pass-fastq-validation).

The single-pass yeast sweep halved decode volume and reproduced the eight
abundance digests across 24 trials. The default four-worker, two-thread split
rose from 7,201 to 7,750 samples per hour. The eight-worker, one-thread split
slowed from 6.026 to 6.941 seconds. Job lease renewal and crash recovery now
use an injected clock and process readiness. Verification passed 281 targeted
tests including exact pipeline output identity, formatting, strict Clippy for
the changed packages, and the tightened release counter gate.

Scheduler source observations and generation head reads are batched. Release
trials used 3.8% fewer SQLite statements on `micro-ci` with preprocessing and
5.2% fewer on public yeast. All 14 abundance digests matched. Formatting,
strict Clippy for the affected packages, and 51 targeted tests passed. The
archive tests include cancellation of a tracked source owner and recovery
after a killed owner's lease expires. See [WP1.6](WP1.md#wp16-scheduler).

Correlation revision 9 computes exact Benjamini–Hochberg q-values over every
defined unordered pair. Pearson and Spearman matched R's `p.adjust` within
4 × 10⁻¹⁶. The 2,000-gene benchmark kept all edge identities, coefficients,
and raw p-values unchanged. Median wall time rose from 0.482 to 0.631 seconds
and peak RSS fell from 81.3 to 45.5 MiB. Ninety focused tests, formatting, and
strict Clippy passed. See [WP3.5](WP3.md#exact-edge-adjustment).

Download publication verifies the copy stream and uses expected digests
through FASTQ validation and inventory checks. All six release trials
published the same FASTQ bytes. The digest volume fell from 19 to 10 times
the payload size. Formatting, strict Clippy for the affected crates, and
150 targeted tests passed, including exact tiny-pipeline output identity.
See [WP1.2](WP1.md#wp12-hash-each-file-once).

FASTQ publication now parses and copies the same verified stream before
installing the complete run directory. The follow-up loopback benchmark
reduced hash volume from 10 to 8 times the payload size with identical
download bytes and catalog digests. Formatting, strict Clippy for the
affected crates, and 54 focused tests passed. The tests include partial
staging cancellation, same-size mutations and exact scientific identity.
See [WP1.2](WP1.md#wp12-hash-each-file-once).

Newly sealed Unix generation payloads are read-only. Tests cover writable
hardlink rejection, directory substitution, and same-size corruption after
changing permissions. Six loopback trials preserved bytes and SHA-256 while
confirming the new modes. Formatting and strict Clippy passed. Verification
covered 287 core tests, 268 stage tests, and 247 CLI integration tests across
the suite runs and focused reruns. The tiny pipeline kept its exact scientific
digests. See [WP1.2](WP1.md#wp12-hash-each-file-once).
