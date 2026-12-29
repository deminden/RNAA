# Glossary

RNAA's storage and scheduling code uses a small vocabulary consistently. One
sentence each; user-facing messages should prefer the plain words in brackets.

**Admission** (reservation). Asking the host resource pool for the CPU threads,
memory and disk a phase will use before starting it, and waiting or refusing if
they are not free.

**Authority** (ownership). The right to write a project's catalog or a stage's
outputs, held by one job attempt at a time and proven by its fencing token.

**Claim** (reserved resources). One admitted reservation in the resource pool,
owned by a job attempt and released when the phase ends or the process dies.

**Classes** (equivalence classes). How many reads fit each set of transcripts;
all that estimating counts and drawing bootstraps needs of the reads. Kept in `classes.kec`.

**Fence** (cancellation check). A probe that a long-running job is still the
current owner of its work and has not been cancelled; work stops at the next
probe after cancellation. Probes are rate-limited (`RNAA_CANCEL_PROBE_MS`), and
every catalog write re-checks ownership inside its transaction.

**Fencing token.** A number that increases each time a resource changes owner;
writes carrying an older token are rejected.

**Frozen** (private copy). A request or input captured once, with its digest,
so that later steps use exactly those bytes even if the original changes.

**Generation.** One immutable, complete set of outputs for a stage and key (a
run, a project or a reference), stored under its own directory; a stage writes a
new generation and then moves the head to it, so readers never see a partial
result.

**Head.** The catalog pointer to the current generation for a stage and key.

**Lease.** A job attempt's time-limited ownership of a resource, renewed by a
heartbeat; an expired lease can be taken over by another process.

**Representation.** An alternative physical encoding of the same retained
scientific content (for example HDF5 instead of the original TSV), verified
against it and recorded with its own digest.

**Retained.** Kept from an earlier release or earlier generation and still
readable, possibly through a representation, rather than recomputed.

**Seal.** The step that records the digests of every file in a generation and
makes it immutable; a sealed generation can be verified and published.

**Shared store.** An optional content-addressed store, outside a project, from
which several projects can reuse identical results.

**View.** A read-only reference from a project to a sealed payload elsewhere
(another generation or the shared store), checked against its digest when used.

**Witness** (recorded digest). The kind, path, size and SHA-256 of a file at the
moment it was consumed or produced; later steps compare the file with its
witness to detect changes. Unchanged files are answered from a per-process
digest cache keyed by file identity.
