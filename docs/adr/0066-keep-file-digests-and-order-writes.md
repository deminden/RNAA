# ADR 0066 Keep file digests between commands and order writes

Each analysis command authenticates every registered input. Digests were
cached only within one process, so every DE, correlation or repeated
quantification command read the whole raw cohort again. RNAA now keeps
digests of files of at least 1 MiB in `digests.sqlite` in the project
directory. An entry counts only while the file has the device, inode, length,
modification time and change time it had when its bytes were read, which is
the rule of the process cache and of
[ADR 0006](0006-verified-reference-index-digest.md). The file is a cache.
RNAA hashes the input when the entry or the whole file is missing or
unreadable. `rnaa lineage --verify` always reads payload bytes, and is the
command that detects damage which leaves the file's identity unchanged.

On macOS a full file sync waits until the drive has emptied its cache.
Publishing one run did so at least seven times. Files inside a generation are
now written in order with `F_BARRIERFSYNC`, and sealing the generation ends
with one full sync before the catalog records it. A power loss can still lose
an unsealed attempt, never part of a sealed one. Full syncs remain where
another copy is removed afterwards or another volume is involved: trash, the
shared store, downloads and configuration. Linux keeps ordinary syncs.

Resource reservations describe running processes and have no meaning after a
restart, so their catalog and lock files are no longer synced at all.
[Reservations from before a restart](../resource-reservations.md) are
discarded by boot identity unless their lock is still held.
