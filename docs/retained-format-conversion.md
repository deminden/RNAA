# Retained format conversion development

The library can authenticate retained text, convert it to canonical HDF5 and
publish a separate read-only local representation. Additive project schema 24
records its original source authority, conversion/build provenance, owned inode and
publication state. Original files, scientific requests, registries, seals, engine
versions and heads remain unchanged. This is a library maintenance operation;
there is no format-migration CLI yet. Sealed `export` and `survey` can select
committed conversions through the read path below; other scientific consumers
still use their existing original-file contracts.
Committed local conversions can also be shared through the admitted library API
described below. Remaining scientific shared-view selection, complete source-independent cache
authority, explicit original-file pruning and unsupported legacy formats remain open.

The existing `storage migrate-views` command preserves identical bytes and formats;
it cannot authorize a converted file under an original TSV checksum.

## Conversion contract

`rnaa-retained-text-to-hdf5-v1` identifies the parsing and value contract. A receipt
records the converter version, dependency-lock and compile-time build hashes, original artifact witness,
derived artifact witness, kind, dimensions, annotation flag and semantic digest.
The admitted project maintenance session authenticates the original full seal,
raw registry/inventory, sealed head columns, native producer and recorded scientific
requests. It preserves unindexed or opaque historical evidence without inventing
a current request. A corrupt indexed request is refused even when the producer
manifest is intact. Conversion is a representation operation, not a new scientific
fit or evidence that old results were produced by a newer engine.

Supported roles are transcript abundance (`ABUNDANCE_TSV`), raw counts, normalized/
transformed/adjusted/selected expression matrices, dense correlation, DE results and
size factors. Sparse reports and RDS have no conversion contract here. Input is
UTF-8 TSV, or CSV for size factors, with the existing CSV parser's quoting, BOM,
CRLF and final-record behavior. Numerical fields use Rust's `f64` parser without
trimming. Canonical numerical column names are required for abundance and tables.
Matrix sample/gene axes retain their original names and order.

Annotation layout is an explicit caller choice that must come from authenticated
producer evidence. It is never inferred from `gene_symbol`/`gene_biotype` header
names: those can also be valid sample IDs in a plain matrix. Annotated sources
require the original `gene_id`, `gene_symbol`, `gene_biotype` prefix. A plain
matrix can have a numerical column called `gene_id`; only its numerical axis
names must be unique. Row IDs must be nonempty and unique at conversion.

The semantic digest uses length-framed UTF-8 labels, ordered rows/columns, kind,
annotation presence, explicit validity and the exact parsed f64 bits. It binds
the parsed text values, not unknown pre-serialization engine bits. Independent
canonical readers check the HDF5 values without a decimal export/parse round trip.

- Counts must fit u32 exactly. Fractional/negative/overflow values and negative
  zero are refused rather than rounded or silently normalized.
- Expression values must be finite. Dense correlation permits IEEE undefined
  values and requires square dimensions with identical ordered gene axes.
- DE preserves present nonfinite values and signed zero. Only optional result
  fields treat empty text or `NA` as missing; `baseMean` is required. A present
  `NaN` remains distinct from a missing value.
- Size factors must be positive and finite.
- Abundance requires all five original columns, in any order, including positive
  integral physical lengths that fit u32. It preserves fractional counts, TPM
  and effective lengths. Missing physical lengths and TPM are never synthesized
  from another file or reconstructed from other values. Existing legacy import
  support for abundance without physical length remains separate.

Original TSV lexical bytes remain authoritative and untouched. Different valid
decimal spellings can map to the same parsed value, and canonical text export may
spell them differently. The receipt does not promise byte-identical text export.

## Admission and failure behavior

Every phase takes an actual project resource reservation. Initial inspection
authenticates a complete anonymous source copy and measures decoded record/field
bounds with fixed buffers. A compact extent survives the next admission wait.
Planning reauthenticates the source and streams values to determine dimensions,
label storage and semantic digest. No decoded matrix or label collection survives
the execution wait. Conversion reauthenticates again, streams matrix cells through
the bounded chunk writer, then reads a separately authenticated private copy of
the output to compare the semantic witness. Narrow quant/DE table writers buffer
their binary columns under an explicit working-memory estimate.

CPU, record/field parsing, labels, writer/index/reader memory, complete private
source/output copies and staged output are included. Private source decoding ends
before the independent output copy begins, so temporary space covers their larger
extent while staged output has its own allowance. Checks require each destination
and their combined eligible promises; one ancestor allowance cannot be spent twice.
The verified staging owner borrows the reservation for its entire lifetime.

Errors remove owned codec staging; a durable publication intent and any owned or
ambiguous persistent prefix remain available for recovery. A successful conversion return
rechecks both original and staged byte witnesses. These are cooperative bounds,
not operating-system memory quotas. Focused tests cover value contracts, chunk
boundaries, long quoted Unicode, ambiguous headers, corruption, changed sources,
cancellation and incomplete allowances. They do not qualify larger cohorts,
power loss, larger old-producer upgrade workflows or the full roadmap.

## Local publication and recovery

`VerifiedConversion::publish` retains the same complete project allowance used by
conversion. Callers must reserve metadata, codec work and a full persistent copy
before starting. The original generation directory and project catalog have separate disk promises.
Per-destination and subset checks prevent one ancestor promise from covering several
simultaneous copies or crossing a filesystem boundary. Publication does not wait for capacity
or blob locks while holding CPU work. No global blob is created by this local API.

A `PREPARED` catalog intent precedes the operation directory and data file. The
file and directory are synced and their device/inode identities recorded as
`WRITING` before the first payload byte. Recovery accepts only an authenticated
prefix of the newly verified candidate on that same owned inode. Read-only output
is installed without overwriting an existing name; the brief two-name installation
is recoverable only when both names identify that exact authenticated inode.
Unknown directories, files, hardlinks, symlinks or altered prefixes are preserved
and refused. An interruption before creation ownership is recorded can leave
ambiguous evidence; it is not silently adopted or deleted.

The immutable descriptor is bounded to 128 KiB. It binds the original producer and
source witnesses, parsed-value contract, derived byte witness, dependency lock,
compile-time source/compiler/settings fingerprint and the observed executable-file
witness. The build fingerprint distinguishes code changes under the same RNAA
version and remains meaningful if an executable path is later replaced. Stored
paths are normalized only for the new physical representation. The original
logical artifact path, role and checksum stay intact. A `RepresentationView`
borrows genuine maintenance authority and exposes that original/physical pair;
a deserialized descriptor or conversion receipt alone is not a live capability.
Publication requires a trusted live codec implementation that still owns its
verified staging and the very same complete allowance; receipt DTOs cannot enter
that interface. A compile-fail regression protects this distinction.

Pending intents protect their original generation and its ancestry from collection.
Completed representations retire with the whole generation container. Retirement
snapshots bind their catalog descriptors and owned identities; restore checks
original and derived bytes. Purge permits missing known files only after a durable
purge intent, and rejects unexpected or changed evidence. Existing shared-byte
ownership reconciliation also checks the representation retirement snapshot before
releasing an original generation's ownership.

Controlled storage tests exercise these failure paths separately from numerical
codec tests. An actual process-death test kills a child at six publication handoffs,
including a partially written copy, and checks recovery without changing scientific
authority. A separate real HDF5 test checks plain and annotated sources, exact text
projection, re-opening and readability after temporary staging has been dropped.
These checks do not establish a normal CLI migration, automatic global view selection,
physical power-loss recovery or full biological/scale qualification.

## Share a durable conversion

After dropping private codec staging and its maintenance session, callers can use
`Database::share_representation(operation_id, shared_root, resources, check)`.
It authenticates the committed local conversion and its original scientific
authority again. Project schema 25 records a separate sharing intent before any
global owner or payload write. Global schema 5 explicitly distinguishes derived
representation owners from ordinary artifact owners and binds each to its exact
project sharing descriptor. Old native owners retain their artifact classification.

Full metadata, copy memory and simultaneous data/global-catalog/project-catalog
disk promises precede publication. Destinations can be on different filesystems;
their actual filesystem identities are checked again after admission and throughout
copying. A busy blob releases decoded descriptors, project exclusion and full work
before waiting with zero CPU and a fixed small allowance. A successful return holds
only the report's memory allowance, which ends when the returned owner is dropped.
The original local representation keeps its independent read-only inode; sharing
does not replace or relabel original scientific TSV files or change producer versions.

The operation commits its project association before finalizing the global owner.
Retrying verifies those durable records and resumes the authenticated native copy
on the same inode. Collection keeps pending owners pending; it can finish the global
commit when the project commit is already durable. Missing, corrupt, misclassified
or unsupported metadata keeps ownership protected. Pending project intents root
ancestry and persistent triggers block an older writer's retirement intent.
Completed sharing records join versioned retirement snapshots; global ownership
can be released only after verified full-generation purge. Schema 24's older local
snapshot form remains readable. Removing migration markers is not a downgrade.

Protocol tests include cancellation and eight actual killed-process handoffs, blob
contention with released maintenance/CPU, damaged mandatory authority and retirement.
Separate real HDF5 tests reopen pinned global copies of plain and annotated matrices
after codec staging is gone. This is library sharing of an existing conversion;
the migration CLI, remaining scientific reader routing and source-independent complete scientific
authority remain required for the full storage pivot.

## Export published conversions

Sealed `export` and `survey` select the newest committed compatible conversion
when one exists for an original logical artifact. A committed shared association
selects its global blob under an actual shared OS pin. A pending sharing operation
can still use its already committed local conversion. Project read exclusion
protects the generation for the complete read; readers can coexist and do not gain
writable maintenance authority. They do not initialize, migrate, repair or create
global payloads or owners. Missing or corrupt mandatory descriptors, owner records,
catalogs, locks or bytes are errors rather than reasons to silently select a healthy
alternative. Original scientific files and their full source authority must remain
intact; this does not implement source-independent cache authority or pruning.

Logical paths, roles, checksums, output filenames and plain/annotated meaning stay
those of the original artifact. An older separate annotated TSV remains one logical
annotated export. The optional `representation` manifest field records the selected
physical witness, operation and descriptor digests, format and exact parsed-value
witness. A content-addressed blob has no filename extension; the verified format
contract selects its decoder. Independent canonical readers check values, validity,
axes, annotations and signed-zero bits against the conversion before projection.
Existing current-cohort, admission, design and scientific-request checks remain
separate. Reading an older DE result never attributes it to a newer engine.

Inspection fingerprints the selected representation and physical destinations,
drops decoded state and read pins before larger admission, then reconstructs and
checks that choice. Full execution includes metadata, decoder memory, simultaneous
catalog destinations, complete private copies and output expansion. Private copy
space is reused sequentially across tables. Filesystem witnesses are rechecked and
the created private file is checked before its first payload write. Blob contention
releases full work and every project/blob pin, then waits with zero CPU and bounded
location/hash state. Cancellation and source/descriptor changes cannot publish an
export or repair changed evidence from another healthy copy. Ordinary exports keep
their existing capacity-wait behavior when no conversion is selected.

These are cooperative conservative bounds, not OS quotas or measured production
scale. Protocol tests cover concurrent readers, maintenance/collection exclusion,
busy blobs and missing/corrupt authority. Real HDF5 tests cover plain/annotated
projection after staging is gone; command tests cover local/global routing, exact
logical outputs, cancellation and changed evidence while waiting. Broader native
workflow and final platform qualification are recorded separately. The format
migration CLI, other scientific consumers, unsupported legacy formats and the rest
of the original roadmap remain required.
