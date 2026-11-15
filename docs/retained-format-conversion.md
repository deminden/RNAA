# Retained format conversion

The library can authenticate retained text, convert it to canonical HDF5 and
publish a separate read-only local representation. Additive project schema 24
records its original source authority, conversion/build provenance, owned inode and
publication state. Original files, scientific requests, registries, seals, engine
versions and heads remain unchanged. The command below connects this
maintenance API to explicit preview/apply operations. Sealed `export` and `survey` can select
committed conversions through the read path below. Correlation header/model
preparation, gene selection and adjustment read converted matrices directly.
Normalization/DE also consumes converted retained native transcript abundances.
Other scientific consumers retain their existing original-file contracts.
Committed local conversions can also be shared by the command and admitted library API
described below. Remaining scientific shared-view selection, complete source-independent cache
authority, explicit original-file pruning and unsupported legacy formats remain open.

The existing `storage migrate-views` command preserves identical bytes and formats;
it cannot authorize a converted file under an original TSV checksum.

## Preview or apply retained format conversion

From a source build containing this command:

```bash
rnaa --root /data/project storage migrate-formats
rnaa --root /data/project storage migrate-formats --generation GENERATION_UUID
rnaa --root /data/project storage migrate-formats --apply
rnaa --root /data/project storage migrate-formats --apply --shared-root /data/shared
```

Preview is the default. Repeat `--generation` to select exact committed history;
invalid, duplicated or unknown selections fail. With no filter the command inspects
all committed generations, including historical generations that are not current
heads. Preview opens the project read-only, authenticates complete original seals
and producer evidence, parses supported text, and reports dimensions, annotation
layout, semantic digest and the original proof digest. It does not install project
migrations, publish converted payloads or create a missing shared store. Anonymous
private copies and the configured resource pool are used during verification.

`--apply` publishes separate read-only HDF5 files and preserves originals. An older
known project catalog may receive only operational migrations 23–25 under genuine
exclusive maintenance; generic metadata backfills are not run. Unknown, future or
substituted catalogs are rejected before opening a writer. A local conversion can
be published without a shared root. An explicit root, configured `storage.shared_root`
or `RNAA_SHARED_ROOT` enables a separate sharing phase; relative roots resolve from
the project directory. An existing committed sharing association must retain its
original store identity.

Existing committed conversions are reused only after fresh original parsing,
matching contract/dimensions/layout/semantic digest and independent canonical HDF5
verification under the required local/global read authority. Reuse does not require
the current executable to match the earlier converter. Damaged mandatory authority
fails rather than triggering a replacement conversion. A catalog fence rejects
competing publication across the admission gap. Matching unfinished encoder intents
can resume their owned inode; an unfinished intent from another encoder is preserved
and requires explicit recovery with that encoder.

JSON reports retain per-file outcomes (`pending`, `skipped`, `held`, `would_convert`,
`converted`, `reused`, `shared`) and operation identities. `pending_operations`
records the operations observed before processing that original. Unsupported RDS,
already-HDF5 originals and sealed but unregistered files have explicit skip reasons;
those labels do not validate their content or assign missing scientific roles.
`complete` means the requested scan finished, including its reported skips. It does
not claim every legacy format has been migrated. A failure reports completed earlier
files and `complete: false`; `failed: true` identifies the affected file while its
last successful local/shared status is preserved. An incompatible unfinished encoder
is reported as `held` with an explicit recovery reason during preview, before any
attempt to convert it. The batch is not a single atomic transaction.

The command retains an admitted thin report/plan allowance across phases, releases
decoded proofs, pins and CPU before capacity/exclusion waits, and includes private,
staged, persistent and catalog disk promises. SIGINT/SIGTERM request cooperative
cancellation. This maintenance command does not create an ordinary worker job lease;
`jobs cancel` is not its cancellation interface. Completed files and owned durable
intents survive cancellation or process death for retry. Conservative resource
estimates are not measured peak-memory guarantees. Initial configuration loading has
a 1 MiB bootstrap bound and reads only storage/resource settings. Unrelated scientific
settings do not need migration. If `rnaa.toml` is missing, the saved project policy
supplies the pool and shared root. Invalid operational settings, unsupported declared
configuration versions and symlinked files are refused. This policy snapshot stays
fixed for the command; full initial host admission remains a separate roadmap item.

Project, private-copy, staging and generation directory/device identities are
captured before waits and checked after admission and during IO. Actual created
private/output descriptors are validated before the first payload/header byte.
Codec staging directories are created with private permissions. Authenticated
output descriptors receive private permissions before their first header, and IO
checks reject later permission broadening without following a replacement path.
A substituted staging directory is preserved during cleanup. The library exposes
`ConversionIo` for callers to capture before a resource wait: use
`request_with_io`, `capture_with_io` and `convert_with_io` with that same snapshot.
Planning retains its original input-location witnesses. The simpler convenience
entry points remain available to callers already operating within one admitted phase.

Controlled command tests cover schema-22 preview and apply without backfills,
idempotent local/global conversions, filters, insufficient memory, corrupt required
sharing authority, operational-only and saved settings, real directory substitutions
during capacity waits, and actual process cancellation/death/source mutation at a blob
wait. The [native qualification record](../validation/retained-views/format-migration-qualification.json)
covers optimized macOS/Linux ARM64 builds and authentic published-0.3.1 projects:
27 supported conversions, operational-only schema upgrades, sharing, repeat runs
and 18 unchanged original baseline export files per platform. Both platforms
recovered real nonempty HDF5 publication prefixes on the recorded operations and
inodes; codec staging remained private (`0700` directories, `0600` files).

Admitted export writers reuse a query-only connection while checking live job
ownership, lease and cancellation on every callback. A matched warm count-export
sample took 25.34 to 2.92 seconds on macOS and 15.37 to 1.10 seconds on Linux, with
all five count/provenance files identical. These single samples describe this small
cohort; they do not establish general throughput or combined memory bounds.
New codec output now has durable pre-header inode ownership and a separate
[reversible scratch cleanup workflow](codec-scratch-cleanup.md). Successful or
cooperatively cancelled conversions remove their owned payload and retain completed
journals; killed writers leave separately inspectable diagnostic output. Older
unindexed codec scratch and ambiguous metadata remain preserved without invented
ownership. The recorded native runs and timings above describe their original
source snapshots; current scratch lifecycle qualification is separate. Broader
production, other formats and power-loss gates remain open.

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

Errors remove codec staging only while its directory identity remains ours; a
substituted directory is preserved. A durable publication intent and any owned or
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
The separate native command record above covers CLI migration and export selection.
Physical power-loss recovery and full biological/scale qualification remain open.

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
after codec staging is gone. The command above uses inspected sharing with privately
constructed admitted maintenance authority. Remaining scientific reader routing and
source-independent complete scientific authority remain required for the full storage pivot.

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

## Scientific matrix consumption

When correlation preparation, selection or adjustment reads an original committed matrix path with a
published conversion, it selects that conversion automatically. The scientific
request continues to identify the original path, size and checksum. Numerical rows
come directly from an authenticated private HDF5 copy, with genuine project/blob
read authority retained through decoding. Content-addressed names do not select
the format. Canonical value, shape, axes, annotation-layout and signed-zero checks
precede numerical consumption. Original and operational authority are rechecked
before output replacement. Missing or damaged required conversion records cannot
silently select healthy original bytes instead.

Discovery validates local and shared catalog keys against their descriptors before
filtering by generation or original path, within one read-only database snapshot.
Reassigned source/generation columns and missing required tables are errors.
The admitted catalog envelope is checked before decoding; unrelated shared stores
need not be available merely to validate their catalog metadata.

Inspection, model-input planning and execution receive separate combined allowances
for catalog decoding, the matrix decoder/private copy, native model expansion and
output. Returned model/cohort data retains its own allowance until consumed.
Only fingerprints and an
admitted request/header/control frame remain during capacity or blob contention;
full compute and decoded proof are released. The control allowance includes the
job-check connection and its bounded cache. Phase-local query sessions reuse
connections while reading current cancellation, ownership and lease rows on every
check; they retain neither authorization decisions nor read snapshots. Readers
reacquire and compare the
original conversion and complete input/model/selection plan after waiting. Capacity
and blob waits share one cumulative deadline. Cancellation or source
changes preserve earlier output. Operational correlation events record the consumed
conversion separately from the scientific request.

Header preparation uses genuine HDF5 sample labels for plain and annotated inputs.
Gene selection preserves the existing policy/ranking rules; an explicit annotation
sidecar takes precedence over embedded biotypes. The small healthy-cache path is
checked before compute-pool access. Interpreting an annotated legacy header may
still need admitted decoding before a second exact cache check. Original scientific
files remain necessary for validation; this is not source-independent cache authority.

Controlled plain/annotated local/shared tests compare actual adjustment HDF5 and
model metadata byte for byte. Whole-command coverage uses native counts plus an
explicitly controlled sealed legacy matrix, then local/shared migration, fresh
correlation computations, unchanged reuse and damaged-authority refusal. The separate
[historical native qualification](../validation/retained-views/scientific-input-qualification.json)
covers the adjustment-only `1f15f15` implementation, using optimized macOS/Linux ARM64 builds on independently produced, authentic
published-0.3.1 projects. Each performs six fresh correlations with exact matrix/model
parity across original/local/shared reads and preserves all 91 original payload
files and scientific records without DE/quantification refitting. It does not qualify
the subsequent header/model/selection changes, which require separate native and
platform checks. The subsequent [preparation/selection qualification](../validation/retained-views/correlation-input-qualification.json)
records sixteen fresh correlations per macOS/Linux ARM64 platform on new authentic
published-0.3.1 projects. Original plain/annotated values are independently compared
before local/shared consumption. With topvar:64, selected/adjusted HDF5 and model
metadata match the original-reader baseline exactly; consumed header/model/selection
authority is verified for each converted selected-gene request. Separate all-gene
original/local/shared cases verify direct converted adjustment and its model bytes
against the corresponding original-reader baseline. Original payloads and scientific
records remain unchanged, with no DE/quant refit. The final annotated repeat reuses
its head without model fitting or selection; header admission may still occur.
The subsequent abundance-consumer qualification is described below. Other
scientific consumers and independent complete cache authority still need
integration. Originals remain required and cannot be pruned on this
read capability alone. These resource estimates are not measured RSS guarantees.

## Normalization and DE abundance inputs

The normal commands select committed quantification conversions while retaining
the original `ABUNDANCE:<run>` witnesses and scientific keys. A typed quant view
chooses the HDF5 decoder independently of the physical filename. Import modes,
fractional pooling, offsets, rounding and fitting algorithms are unchanged.
Every required source view must be ready before decoded design/import state is
retained. Admission combines native work, decoder/private-copy work, simultaneous
pins and output promises. Source and resource plans are rebuilt after waits.

Both abundance and converted-matrix readers retain only a bounded selection digest
and admitted zero-CPU control frame across blob retries. That frame remains owned
when a released blob is followed by catalog-capacity contention. A disappeared or
changed selection fails; it cannot silently become original-file computation.
Capacity and blob waits use the same cumulative budget. Cancellation and changed
originals preserve the previously published result.

Supported legacy TSV data reading is separate from current quantifier-cache reuse.
The original dependency lock remains provenance; data reading compares count
settings, algorithm, engine, reference/index and input identities and checks all
registered source/pruning evidence. It does not rewrite original requests or claim
that an old producer used current libraries. See [quant storage](quant-storage.md).

The [abundance input record](../validation/retained-views/abundance-input-qualification.json)
binds both optimized builds to the same 707 compiler inputs. Three independently
executed authentic published-0.3.1 projects per platform provide original/local/
shared cases. Fifteen fresh native calculations per platform cover three import
modes, a real contrast and pooling of fractional native estimates. Corresponding
scientific keys and numerical HDF bytes match exactly; all original scientific
rows, four run records, four quant heads, 91 payloads and seals remain unchanged
per project. Repeating the final request reuses its head, and strict count export
passes. Controlled CI storage fixtures are separate from this actual old-executable
evidence. Full-source checks remain separate from compiler-input binding.

## Export identity and admission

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
workflow and platform qualification appear in the record above. Other scientific
consumers, unsupported legacy formats and the rest of the original roadmap remain
required.
