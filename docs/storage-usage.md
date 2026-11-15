# Observed project and shared-store usage

```sh
rnaa storage usage
rnaa storage usage --details
rnaa storage usage --include-shared
rnaa storage usage --include-shared --shared-root /data/shared
```

The command prints JSON with scan timestamps, roots, category totals, hardlink
counts, activity flags and errors. `--details` adds individual path observations.
An explicit shared root requires `--include-shared`. Otherwise the shared root
comes from the project configuration/environment using the normal storage rules.
Inspection does not create a missing shared store or delete any data.

## Logical paths and allocated inodes

`logical_bytes` sums the sizes of observed regular-file paths. Category totals use
this quantity and add up to the reported logical total. Two hardlinked paths each
contribute their logical size, because each is a visible file reference.

On Unix, `inode_allocated_bytes` sums allocated blocks once per distinct
`(device,inode)`, including directory and symlink metadata. Hardlinks inside a
project and across included shared storage therefore count once. Sparse files use
their reported allocation rather than their apparent length. Filesystem compression,
copy-on-write clones and shared extents can make reclamation differ from these
inode totals; this value is not a filesystem free-space measurement.

`observed_hardlink_aliases` records extra observed paths to regular-file inodes.
`unobserved_hardlinks` records regular-file link counts beyond the scanned paths;
it does not identify those other owners or authorize collection. Platforms without
the required inode/allocation metadata return null for those quantities.

Canonical overlapping project/shared roots are traversed once. Symlinks are
observed as entries and their targets are not followed. Repeated directory inode
aliases are skipped to prevent traversal cycles, with an explicit counter.

## Categories and consistency

Categories distinguish committed generations, abandoned or unfinished generation
payloads, unindexed generation directories, generation/input/unpublished trash,
transfer caches, support/temporary files, registered legacy files, project metadata, shared blobs,
shared blob trash, pending shared copy prefixes (`shared_blob_staging`) and other
unindexed data. Shared staging without a matching intent is `unindexed_shared`.
Codec output has `codec_scratch`, `codec_scratch_trash` and
`codec_scratch_metadata` categories, including unknown files under those paths.
Categories describe catalog/path
associations and are **not collection eligibility decisions**. Active attempts can
own unfinished files; unindexed paths can still be needed by legacy results.

The scan holds a project reader pin so project retirement/trash cannot remove a
generation underneath it. Workers may continue writing. `catalog_changed`,
`shared_catalog_changed` and `active_attempts_observed` qualify that observation;
external filesystem changes also remain possible. This is not an atomic filesystem
snapshot or a CPU/RAM/disk admission reservation.

Traversal errors and inode changes appear in `errors` and set `complete: false`.
The CLI returns failure after printing that incomplete report. Unreadable or
unsupported catalogs can prevent a report from being produced. Concurrent files
may require another observation after work finishes.

Core tests compare hardlinks across separate/nested roots, symlink exclusion,
logical category totals, allocated inode deduplication and unfinished states.
Native CLI coverage measures input trash, retired generations and abandoned/
unindexed payloads while verifying that those bytes and current counts survive.

## Active-size gate

`storage.max_active_size` and `download`/`run --storage-limit` gate fresh owned
downloads, including pruned-input recovery through `quant`. Verified download
history that needs no new payload copies is checked first and can be reused above
the limit. An empty download queue does not wait for storage.

Each attempt uses `resources.wait_seconds` (default 300) for inspection admission,
cooperative traversal and threshold waiting together. A timeout records
`DOWNLOAD_FAILED`, preserves previous generations and retained files, and returns a
failing finite command status. Its error names the limit, last fully observed usage
(or the lack of a complete inspection), and cleanup/retry guidance. The first wait
event records the observed categories. Source selection and owned-job fences are
rechecked after the wait before HTTP. Cancellation stops the attempt. A forever
service remains running and retries terminal failed attempts after its usual
30-second pause.

The gate sums logical regular-file paths under `raw`, `quant`, `de`, `corr`, `refs`,
`metadata`, `.rnaa_support`, `.rnaa_generations` and `.rnaa_transfers`. It also
counts `.rnaa_codec_scratch/live`, its `records`, namespace header and coordination
file. Codec trash is excluded. A substituted codec namespace fails inspection.
Hardlinked paths each count; other trash and control/log/pool files outside these
roots do not.
This differs from the full observational report above. Symlinks are not followed;
a symlink at a scanned root fails inspection instead of authorizing an incomplete
observation. Other inspection errors and trees deeper than 64 directory levels also
fail. Files removed concurrently by cleanup can disappear from the next observation.

Each scan admits one CPU and a 16 MiB traversal allowance through
`download.storage-inspect`, with at most eight open directory handles. It checks
cancellation/deadline between entries and roots. Scan claims and traversal buffers
are released before the 200 ms threshold wait; only scalar progress survives.
Large retained-history RSS and filesystem-specific traversal qualification remain
open. Kernel I/O and catalog-lock delays retain their own operating limits.

This is an observed-size admission check, not a hard quota or an atomic filesystem
snapshot. Concurrent writers, future copies and later metadata can exceed the
threshold after admission. Shared CPU/memory/disk reservations independently cover
in-flight writes and actual available disk space. Cleanup is never implied merely
by exceeding a size limit: inspect usage, apply the appropriate ownership-aware
cleanup, or raise the limit and retry.

Unresolved legacy ownership, unsealed adoption and ownership-aware
unindexed/transfer/support cleanup remain separate storage work.
[Shared legacy import](shared-legacy-import.md) and
[tracked unpublished cleanup](unpublished-cleanup.md) are separate
from this observational report.

New retained-conversion scratch uses its own [ownership-aware diagnostic
cleanup](codec-scratch-cleanup.md). Successful conversion removes only known payload
bytes and leaves small completed journals. Older unindexed scratch remains held.
