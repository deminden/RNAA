# Codec scratch cleanup

New retained-format conversions record their temporary HDF5 output under
`.rnaa_codec_scratch/`. Successful or cooperatively cancelled conversions remove
their owned payload and leave a small completed journal. If the process dies,
the output can be inspected and moved to reversible diagnostic trash:

```sh
rnaa storage scratch status
rnaa storage scratch gc
rnaa storage scratch gc --apply
rnaa storage scratch restore OPERATION_UUID
rnaa storage scratch gc --apply --purge-expired
```

Use `--root` for the project. These commands reject `--shared-root`; they do not
collect global blobs. Preview is the default. Reports are JSON, and busy or
unverified operations produce a failing command status. `complete` describes the
requested scan, not completion of the overall storage roadmap.

New scratch trash keeps its recorded deadline for seven days by default. Use
`gc --trash-days N` to set retention for newly trashed operations. A later command
cannot shorten an existing deadline. Only trash that existed at the start of an
invocation can be purged by that invocation, even with `--trash-days 0`.
Restoring and explicitly trashing the restored data starts a new recorded window.
`--purge-expired` without `--apply` only previews eligible deletion. Restore is
idempotent while the recorded data remains intact and purge has not begun.

## Authority and interruption

The private namespace has a checksummed header, permanent coordination file and
separate `records`, `live` and `trash` directories. Writers capture the project and
staging locations before capacity admission and revalidate their canonical paths,
devices and inodes afterward. Directory ownership is recorded before creating
output. The actual private, single-link output descriptor is recorded and flushed
before its first header byte. The live owner borrows the resource reservation and
holds shared kernel exclusion until output cleanup finishes.

Maintenance requires exclusive namespace exclusion. A live writer produces
`busy: true`; lease expiry is not permission to override it. Never remove the
coordination file. Scratch maintenance can coexist with unrelated project work
because it does not edit the scientific database or acquire result-adoption
authority. Read-only legacy project inspection does not backfill scientific
metadata or upgrade the project schema.

Before trashing, maintenance verifies the recorded directory and file identities,
private permissions, link counts and exact allowed entry set. It records current
diagnostic bytes and their checksum. Trash, restore and purge intents precede
filesystem mutation. Parent directories and files are flushed at handoffs.
Trash and restore use atomic no-replace directory moves on qualified macOS/Linux
filesystems. An unexpected empty destination is preserved too; unsupported moves
fail without an overwrite fallback. Interrupted operations resume from those
records. Partial purge may remove only
the remaining known bytes. Unexpected files, symlinks, extra hardlinks, substituted
inodes, changed trash contents or corrupt journals stay preserved with reasons.

Restored scratch is **diagnostic data**. It does not become a quantification,
conversion, scientific generation or cache hit. Retry the original conversion
command to regenerate and independently verify its candidate before publication.
Matrix/abundance readers and generation input bindings reject live/restored scratch,
including aliases. Low-level format readers remain available for diagnosis.
Original scientific requests, source files, manifests and seals are unchanged by
scratch cleanup. Committed local/global conversions retain their own separate
publication and ownership protocols.

## Resource and operating limits

Inspection uses fixed buffers and a scalar catalog digest. Full execution and
report memory, bounded journal writes and output staging are admitted separately.
The decoded journal inventory is rebuilt after capacity waits and revalidated
under exclusive access. Only an admitted thin control frame survives a wait,
with zero CPU and one cumulative capacity-wait budget. Reports retain their
reservation through serialization. SIGINT/SIGTERM request cooperative cancellation.
Estimates are cooperative promises, not allocator or RSS quotas.

`storage usage` reports live scratch, scratch trash and journal metadata separately;
these observational labels grant no cleanup authority. The active-size gate
counts live scratch and its journal/control metadata, and excludes scratch trash.
Completed journal tombstones remain small operational history. Very large retained
histories and combined-workload throughput/RSS need separate qualification.

This protocol covers newly recorded retained-conversion output. Older
`retained-format-*` directories, arbitrary scratch, missing ownership records,
ambiguous initialization and unindexed metadata-write remnants remain held.
The collector does not infer ownership from names or fabricate it from current
contents. Filesystem I/O and metadata serialization have their existing platform
limits. Process-kill recovery tests do not establish physical power-loss recovery.
Other input formats, source-independent complete cache authority and pruning of
original scientific payloads remain separate work.
