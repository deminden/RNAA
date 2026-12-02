# Shared-blob ownership and collection

Set `storage.shared_root` in `rnaa.toml` or `RNAA_SHARED_ROOT` to enable a shared
store. Configured relative paths are resolved against the project root, including
when `--root` is used from another directory. A `storage --shared-root PATH`
override is interpreted from the invoking directory and can inspect a store
without opening a project database.

Fresh owned native and cross-project-reused quantification publish HDF5 outputs
into content-addressed storage under `blobs/sha256/AA/BB/DIGEST`, then materialize
read-only project views. macOS uses `fclonefileat` and Linux uses `FICLONE` where
the filesystem supports them. HFS+ and cross-device publication use a bounded
verified copy where cloning is unavailable. Every view has its own inode. No
writable hardlinks join project files to blobs or other projects. Making an isolated view writable and
changing it invalidates that generation without changing its peers or the blob.
Fresh publication verifies both HDF5 and run-statistics bytes against their
recorded producer manifest before preparing any shared blob. Scoped final
configuration and manifest reads refuse growth beyond the admitted limits.
The quantification completion event records the actual `shared_view_method` as
`reflink` or `copy`. This is an execution observation, not a scientific cache key.

Fresh owned native and shared-result normalization/DE publication also creates
these read-only views for raw/normalized counts, transformed expression, size
factors and every contrast table. The `analysis shared views prepared` event records
the actual method per file. Equal payloads share one blob exclusion, acquired in
hash order with other blobs, while retaining a distinct durable owner for every
project file. Guards survive through the complete project commit and ownership
handoff. Numerical values and scientific cache keys do not change.

Fresh native/shared correlation publication uses the same verified view mechanism
for adjusted and optional selected matrices, dense/top-k/threshold networks,
annotations and optional module tables. It captures projection hashes inside their
selection/annotation allowances, checks network/module producer witnesses before
resealing, and retains final source/work and blob guards through commit. A selected
matrix has the `SELECTED_MATRIX` artifact role; the older sealed private form can
still be consumed without modifying its source. Use the matching current binary
for projects that publish new roles; retain a project backup for a downgrade.

A separate verified [scientific request handoff](shared-results.md) reuses complete
native count, normalization/DE and correlation results across projects. It verifies
complete sealed generations, copies all required numerical/statistics/report files
and publishes current local metadata and lineage with producer receipts. Fresh
count and normalization/DE HDF5 and correlation numerical publication materialize
immutable shared views. Fresh reference generations publish the five reference
payloads through the same independent-inode contract. Existing committed
generations keep their original representation until explicitly migrated. Retained
input, reference and numerical history can be migrated as described below.
Fresh downloaded, extracted and trimmed inputs also use these shared views.
Source-independent complete shared results remain open.
Reconciliation of old outputs preserves the existing representation.

## Reference payload views

When a shared store is configured, newly built references publish read-only local
views of transcript FASTA, GTF, native index, transcript-to-gene mapping and gene
annotations. The shared blobs and each project's files have independent inodes;
native clone is preferred with a complete verified copy fallback. Each path has its
own durable owner, including identical content used by multiple paths or projects.
Source files supplied by the caller and the scientific reference request keep
their original identities. Sharing does not change index options, annotation
rules, numerical engines or the reference's supported index format.

Final publication releases native-build capacity first. A measured, bounded
zero-CPU control allowance survives capacity or blob contention; a separate full
allowance covers catalog/configuration reads, all local copy fallbacks, unique
shared payloads, staging and ownership metadata. Every distinct blob exclusion is
acquired in digest order before any incoming owner, shared copy or local
replacement. A busy batch releases its full allowance and exclusions, then
revalidates payload bytes/inodes, destination directories and storage settings
after readmission. Capacity and blob waits share one budget. The final work
allowance and blob owners remain live through sealing, atomic reference selection,
registration and handoff completion. Conservative estimates are not hard RSS or
filesystem quotas.

A healthy existing reference still reuses its original head before opening the
resource pool or store. Enabling sharing does not silently rewrite that history:
use `storage migrate-views` to retrofit its eligible payloads explicitly. Sharing
does not authorize deleting original project paths or external input files.
Source-independent cache authority, large-history/combined
resource qualification and power-loss acceptance remain separate work.

## Fresh input payload views

When sharing is configured, newly downloaded FASTQ/SRA, extracted FASTQ and
preprocessed trimmed FASTQ publish as verified read-only views with independent
inodes. Each original typed path has its own owner, including byte-identical
paired members. Manifests and preprocessing/QC reports remain private. A bypass
has no trimmed payload to share; empty outputs from a failed QC gate are not
promoted to shared read data. Sharing preserves scientific request keys, numerical
engines and the existing failed-QC/bypass outcomes.

On APFS, a fresh blob can be cloned from a protected download with a
qualified checksum. The project keeps that original read-only file when
both independently named files still match their recorded identities.
The shared store verifies the installed blob through the same recovery
protocol as a streamed copy.

The input producers use the same final publication protocol as references.
Download copy/native extraction or preprocessing work ends before waiting for
final capacity or blob exclusion. Only measured zero-CPU control frames and the
extraction source's separately admitted small witness remain resident. The full
final allowance covers fresh documents, catalog work, local/global copy fallbacks
and source reinspection together. Extraction-source verification consumes that
allowance without acquiring another CPU slot, including on one-CPU consumers.
Files, directory identities, source/tool policy and shared placement are checked
again after waiting; all blob exclusions precede any shared copy or replacement.
Final work and blob guards remain live through sealing, atomic registration and
ownership completion. These estimates are not hard RSS or filesystem quotas.

Healthy existing input generations retain their original representation and reuse
rules. Enable sharing before fresh work, or explicitly migrate eligible retained
history below. Equal bytes in a store do not replace download authority, skip
source/tool verification or authorize pruning original inputs. Normal count-backed
trash, restore and purge rules continue to apply to newly shared inputs too.

Controlled tests compare a private native FASTQ workflow with two shared projects:
read bytes, scientific requests and native abundance HDF5 bytes match, repeated
reuse preserves heads/inodes, and local corruption cannot reach peers. A separate
single/paired extractor-protocol fixture exercises native trimming/counts on one
CPU and file trash/restore/purge while preserving cached counts.
The separate [optimized native record](../validation/retained-views/input-views.md)
qualifies actual single/paired SRA decoding against every pinned ENA sequence and
quality on macOS/Linux ARM64, alongside private/shared FASTQ parity, one-CPU native
trimming/count publication, actual download process death and lawful lease retry.
It also covers verified purge ownership, authentic published-0.3.1 raw/trimmed
FASTQ migration and current-producer real-SRA archive/extracted/trimmed migration.
Descriptors are seeded and references synthetic; large/combined workloads,
source-independent authority/pruning and physical power loss remain open.

## Migrate retained input, reference and numerical files

`migrate-views` previews byte-preserving shared views for retained generations
from a current project. The command preserves their scientific requests,
inventories, seals, lineage and selected heads. Use a project catalog created
by the current build and a schema 6 shared store. Use the producing release
to export results from earlier catalogs.
[Upgrade guide](releasing.md#upgrade-from-an-earlier-release)

```sh
rnaa --root /path/to/project storage --shared-root /path/to/store migrate-views
rnaa --root /path/to/project storage --shared-root /path/to/store migrate-views --apply
```

Omit `--shared-root` when the store is configured. Repeat `--generation UUID` to
select exact committed generations; the default includes all eligible retained
history. The command supports registered downloaded FASTQ/SRA, extracted FASTQ,
trimmed FASTQ, the five reference payload kinds above,
sealed abundance HDF5/TSV, count/normalized/transformed
matrices, size factors, DE tables, correlation networks, annotations and module
tables. Older unregistered correlation data needs its exact original sealed
witness; the report calls this `SEALED_AUXILIARY` without changing its scientific
registry. Manifests, preprocessing reports, supporting metadata and unregistered
input/reference files are preserved without being assigned scientific roles.
Generations without eligible present payloads are reported as skipped. Restore retired generations
before migrating them. Unmanaged or unsealed files need verified provenance through
their existing import workflow first.

Preview verifies the retained project files and lists proposed associations;
it creates no shared store, payload views, owners or migration associations.
The usual project catalog upgrade can still occur when the command opens it.
Apply also verifies shared content and reports each file's `blob_id`, `shared_path`
and actual `reflink` or `copy` method. It reserves the complete copy fallback,
staging and metadata allowances before execution. Resource waits release decoded
plans and project exclusion, then recheck catalog, configuration and file witnesses.
Active project workers or readers return a busy report and a failed command.

Apply keeps original input/reference/numerical bytes and format. It atomically replaces each
verified local file with a read-only independent-inode view, preserving or tightening
its access permissions. An intact repeated application reports `already_shared`
and keeps the existing inode and receipt. This command does not convert scientific
data or create new scientific generations.

An interruption can leave a completed prefix and pending per-file receipts.
Rerun the same apply command after the project becomes idle. Durable project intent
and global ownership precede replacement; resume verifies the original authority
and current project bytes. A missing shared copy can be rebuilt from the unchanged
authenticated project file. A corrupted project file is never repaired from a
healthy blob. Ambiguous copies, unexpected hardlinks or damaged receipts stop
migration and preserve evidence for diagnosis. Valid incoming ownership can cancel
a pending shared collection without discarding other projects' owners. Migration
does not claim an atomic transaction across all files and both catalogs.

Migrated historical files retain global owners through project retirement and
restore. Verified full-generation purge can release those owners; input files
also support the separately verified per-file purge described below.
Missing project catalogs or changed association/original-authority witnesses keep
the last known ownership protected during collection.

### Retained input cleanup

Input views preserve each original registered read/archive role and its complete
sealed provenance. They do not grant new cleanup authority. Normal count-backed
`storage files clean`, restore and expired purge rules still apply to complete run
groups. Shared owners remain protected through retained trash and restoration.
After verified permanent input-file purge, global collection can release only the
matching file's owner. It authenticates the independent cleanup receipt, original
producer, count consumer/binding and both filesystem absences in one read-only
catalog snapshot, while retaining project exclusion. Missing, changed, oversized
or incomplete evidence and substituted paths keep ownership protected.

The migration report's `skipped_files` names inputs held by trash, restore or purge
operations. Finish pending operations and restore retained trash before migration.
Permanently purged inputs are not recreated by sharing, including byte-identical
files manually put back at old names. Recover physical inputs through their normal
download/extraction workflow when a new scientific request needs them. Existing
count reuse continues to require its original verified absence/consumption proof.
Fresh producers use the input publication contract above; migrating retained
history remains an explicit operation and grants no additional cleanup authority.

The [old-producer upgrade record](../validation/retained-views/qualification.json)
checks 24 real private numerical files on macOS/Linux ARM64, created by preserved
schema-22 executables and migrated with new release builds. Eighteen strict exports
remain byte-identical on each platform; repeated apply preserves inodes/receipts,
and applied collection retains every owner. macOS observed reflinks and Linux
used verified copy fallback. Controlled tests separately cover resource and
corruption boundaries, auxiliary data, retirement and seven actual process kills,
including a partially written shared copy. This does not qualify large histories,
format conversion, every filesystem or power loss.

## Publication handoff

`catalog.sqlite3` is a store-wide SQLite catalog, separate from each project's
database. It records expected blob sizes/states, project database identities,
artifact paths, generation ownership and pins.

Opening the store takes a bounded OS initialization lock before opening SQLite,
selecting WAL mode and applying transactional schema upgrades. This covers the
journal-mode race that SQLite's ordinary busy timeout does not reliably serialize.
The lock is released before blob publication or collection locks; process exit
releases it automatically. A paused initializer can cause a clear busy/retry error
after 15 seconds rather than another opener racing journal setup.

New publication works in this order:

1. Acquire exclusive blob exclusion and persist a `PREPARED` ownership reservation.
2. Copy the payload atomically and verify its consumed SHA-256 and size, checking
   cancellation during streaming. For fresh owned count and DE publication, verify that
   the current producer output still matches, harden the sole-inode blob, and
   stage an independent reflink or verified copy outside the generation payload.
   Verify the staged bytes, make the view read-only, sync its actual file, recheck
   the producer output and atomically replace it before sealing. Sync the parent
   directory. A blob with unknown external hardlinks is refused without changing
   their permissions.
3. Commit the project generation, artifact registry with direct shared links, and
   successful attempt through the normal project transaction.
4. Verify that project publication and finalize store ownership as `COMMITTED`.

This is a recoverable handoff between two databases, rather than a claim that their
commits are one distributed transaction. If the process dies before finalization,
the durable reservation remains. Collection obtains blob exclusion and reads a
consistent, read-only project snapshot. A committed result retains its owner;
an aborted unreferenced publication can become an orphan. Missing, replaced,
unreadable or corrupt project metadata keeps the last known owner protected and
appears in diagnostics. A committed generation whose ownership witness changes
cannot be retired by treating that fault as absence.

Historical generation registrations retain ownership after their active registry
entries are superseded. Managed sources record their generation before copying,
so collection does not need a full history scan for normal committed owners.
Active registrations remain ownership evidence. Existing payloads first encountered
without catalog ownership get a conservative `legacy_hold`. Collection
preserves those held blobs and any files that still lack a catalog entry.

Fresh count publication inspects payloads and scalar catalog sizes under a
separate 64 MiB claim, drops that claim before capacity waits, then atomically
admits complete publication and any suspended foreign-source metadata. The work
allowance includes a full local copy fallback, global copy/catalog writes, local
metadata/SQLite writes and current SRA source verification. Plans are rechecked
after waiting. Final reference-binding edits are capped and written under that
allowance. Idle index eviction is attempted only on an actual memory wait,
preserving one shared index across unconstrained worker waves. Sealing and source validation share ownership of the same work
claim until both finish, so a one-CPU consumer does not wait for itself. These
are cooperative estimates; larger retained histories and combined workloads need
separate measured qualification.

## Pins and concurrent work

A publication holds exclusive OS exclusion until after the handoff. The library's
`SharedStore::pin` returns a reader that verifies the payload and holds a shared
lock plus an inspectable durable pin until it is dropped. Multiple readers can
coexist. Collection skips busy blobs, including a paused writer or reader; a
heartbeat timeout alone cannot override that exclusion. The implementation uses
Rust's [file locking API](https://doc.rust-lang.org/std/fs/struct.File.html#method.try_lock_shared).

A killed process releases its OS exclusion. Durable reader rows can be retired
only after collection acquires exclusive blob exclusion. Lock files under `.locks/`
are coordination files and are never unlinked. Reader pin rows may therefore
remain visible after a crash until an applied collection reconciles them.

## Operator commands

All storage commands print JSON. Within a configured project:

```sh
rnaa storage status
rnaa storage gc
rnaa storage gc --apply
rnaa storage restore sha256:DIGEST
rnaa storage gc --apply --purge-expired
```

For explicit store access, use `rnaa storage --shared-root /path/to/store status`
and the equivalent `gc` or `restore` subcommand. A blob's bare lowercase SHA-256
also works with `restore`.

`status` reports catalog bytes, state, owner count, prepared owner count, durable
reader count, legacy protection, migration receipt ID and trash timestamps/deadline. These are catalog
quantities, not measured total filesystem usage. Unindexed payloads and abandoned
temporary copies are preserved and are not included as reclaimable bytes.

`gc` defaults to a dry run. It checks ownership and reports the intended action
without reconciling stored owner/pin rows or moving/removing payloads. `--apply`
reconciles ownership and moves verified unowned blobs to `trash/DIGEST.blob`.
Results distinguish `held_owned`, `held_busy`, `held_legacy`, `held_external_links`, `held_error`, `trash`,
`purge`, pending recovery and empty aborted publications. Ownership diagnostics
can keep a blob held even when its project is unavailable. Encountered per-blob
payload verification or store-transition errors retain the file, appear in the
report's errors and cause the CLI to fail after printing that report.

The trash deadline is recorded when a blob is moved. New trash uses
`quant.trash_days` (seven days by default), or `gc --trash-days N`. Later settings
cannot shorten a blob's already recorded deadline. `--purge-expired` is required
to remove expired trash and still defaults to preview unless `--apply` is present.
Restoring verifies the retained payload and moves it back into the live store.

Trash, restore and purge record their intent before filesystem changes. They
flush affected directories and finish their catalog state after moving/removing
the file. An applied retry resumes the same pending operation; ambiguous copies
or unexpected bytes stay protected for diagnosis. A new publication can restore
a matching trashed blob before recording ownership.

Shared payload publication also records private staging ownership before copying
bytes. A retry authenticates the incoming source again and resumes only the same
owned file with a matching prefix. Staging sits beside the destination blob so
installation stays on its filesystem, including separately mounted blob directories.
Creation binds ownership to the file actually created; prefix writes verify the
opened file before modifying it. Identity is checked again after hashing. Matching
bytes do not authorize a substituted staging inode, even during a retry.
Managed shard ancestors are flushed before recording ownership of their children.
Installation does not overwrite an existing
file. Collection reports `held_copy` while a copy is unfinished or an unindexed
staging directory exists; corrupt copy metadata produces a held error. These
files stay protected even if a publishing process was killed before its project
registered the output. Unknown files, changed prefixes, substituted paths and
the gap before a new staging file's identity was recorded are preserved for
diagnosis rather than adopted or deleted. Retrying the original command resumes
authenticated handoffs; an ambiguous staging directory requires inspection.

## Validation and remaining scope

Core tests cover two-project ownership, orphan handoff, dry-run immutability,
writer/reader exclusion, stale pins, interrupted move/restore intent, retained
deadlines, purge, corrupt payloads, unavailable projects, legacy holds, symlink
boundaries and eight simultaneous publishers. Real process-kill tests cover
uncommitted/committed handoff and reader pin recovery. Native CLI tests cover
generation ownership after head replacement, failed project registration/retry,
concurrent projects, corrupt ownership witnesses, project-relative configuration,
preview, trash and restore.

The two-project scale replay covered 520 blobs and 1,024 committed owners.
Preview and apply preserved the same decisions with live reader locks and an
external hard link. Restore and explicit purge preserved every owned payload
and both projects' registered views.
[Scale and contention results](../review/reports/WP6.md#qualify-shared-collection-with-520-blobs)

This collector handles shared blob copies. [Project generation retirement](generation-cleanup.md)
now provides dependency/binding/pruning-proof reachability, maintenance pins,
reversible generation trash and purge. The shared collector releases generation
ownership only after a matching completed purge receipt and active-reference checks;
project trash retains ownership. FASTQ/SRA-specific `TrashCleaner` behavior is
implemented in the separate [input cleanup](input-cleanup.md) workflow.
Tracked unpublished diagnostics have their own [cleanup](unpublished-cleanup.md).
Shared schema 6 records result discovery separately from blob ownership.
Storage usage classifies recoverable copy intents as `shared_blob_staging`
and other staging files as `unindexed_shared`. On APFS, HFS+, and Linux ext4,
new copy intents record the staging inode and creation time with the volume
identity. A retry resolves the current device from that volume before checking
the directory and file. A receipt without a durable volume and creation time
requires the original device number.
[Device renumbering qualification](../review/reports/WP6.md#resume-recorded-copies-after-device-renumbering)

An abrupt Ubuntu guest shutdown followed by device renumbering exercised
eight copy handoffs and six trash, restore, and purge handoffs on ext4.
Physical power-loss qualification is deferred. The repository fixture
now runs the same handoffs on a dedicated Linux host with a disposable
ext4 volume.
[Guest recovery evidence](../review/reports/WP6.md#recover-shared-storage-after-a-crash-and-device-renumbering) ·
[Power-loss fixture](../validation/shared-storage-durability/README.md)
Producer admission, additional payload views, broader semantic equivalence,
unsealed result adoption, and transfer or support file cleanup remain
separate work.


The [dependency-upgrade workflow record](../validation/cli/stable-dependencies-qualification.json)
checks these count views in a fresh public SRA/preprocessing/native-analysis run
on macOS/Linux ARM64. All four count payloads are read-only independent inodes,
with actual macOS reflinks and Linux copy fallback. This adds small full-workflow
evidence; it does not implement views for other payload types or retained migration.


The [analysis-view workflow record](../validation/cli/analysis-views-qualification.json)
verifies count, normalization/DE and correlation views together in a fresh public
SRA/preprocessing workflow on macOS/Linux ARM64. Seventeen independent read-only
files, including earlier retained DE outputs, have exact committed owners over
thirteen global blobs; applied collection preserves them all. This is small-workflow
release-profile evidence, not retained migration, every workflow mode or power-loss
qualification.
