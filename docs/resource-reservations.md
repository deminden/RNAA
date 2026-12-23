# Shared resource reservation protocol

`rnaa_storage::resources` provides a persistent, cooperative CPU/memory/disk admission
ledger for independent processes using the same pool directory. The host-local
backend requires reliable SQLite and kernel-lock semantics; it is not a distributed
scheduler. Fresh owned downloads, preprocessing and quantification use phase
requests, including download publication copies and shared resident indexes.
Reference acquisition, planning and complete build/publication now use the same
pool. CLI normalization/DE, correlation and export/survey inspection/write phases
also participate, with the limits below. Remaining analysis and publication phases
still need integration and qualification.

## Reservation contract

Each request names its project, attempt and stage, optional run, CPU threads,
working-memory bytes and future disk writes. A single catalog transaction admits
all dimensions together or leaves the request unadmitted. Requests exceeding their
own CPU/memory capacity fail immediately. Capacity contention returns a structured
wait reason; the blocking API checks the supplied ownership/cancellation fence
before each retry and again before returning an admitted guard. Waiting holds no
catalog transaction. The capacity wait has a caller-specified timeout; catalog
exclusion has a separate bounded 15-second wait. Admission has no FIFO guarantee.

Callers supply capacities. Among live reservations, the smallest CPU and memory
limits and largest disk headroom apply to new admissions. A caller cannot relax
another live caller's contract. A tighter proposal waits if existing usage already
exceeds it, even when the proposed request uses zero of that resource. Limits are
not permanent host configuration: once reservations end, later callers can use
their own limits. Producers must choose a common pool and consistent host policy;
the backend does not discover host limits or select a default pool location.
The `ExecutionResources` policy layer supplies that default for references, downloads, preprocessing and quantification;
see the integration contract below.

The returned guard holds the reservation until explicit release or drop. Resize
checks the entire replacement request atomically. A failed growth leaves the old
reservation unchanged. CPU and memory must remain reserved until their allocations
and workers have ended; a shared index needs a guard that lives with its group,
independently of individual runs. These are accounting promises, not operating-system
memory ceilings or proof that an engine's allocations fit a supplied estimate.

`try_reserve_bundle` and `reserve_bundle` admit multiple claims in one transaction.
Their summed CPU/memory/disk promises must fit before any row is inserted. Every
claim receives an independent owner guard after commit, allowing lifetimes to
diverge. A failed insert rolls back the whole bundle; unlocked empty owner files
are recovered by the existing orphan protocol. Rollback never invokes a releasing
guard while the admission transaction holds the catalog lock.

Disk bytes mean additional writes still promised, not existing occupied storage.
Reduce that promise only after corresponding writes are physically visible, so
free-space observations account for them. Releasing the promise after completion
does not manufacture free disk: later admissions inspect current free space.
Future output paths resolve to their nearest existing filesystem ancestor.

Disk admission sums outstanding promises across the pool and subtracts them plus
headroom from available space at every new destination. Separate paths and device
identifiers can share backing storage, including APFS volumes and overlays. The
conservative sum prevents treating such paths as independent copies of free bytes;
it can also underuse genuinely independent filesystems. This does not implement
project active-size quotas, reserve space against unrelated applications or replace
the filesystem's own full-disk errors. Consumers must reserve before writes and
bound staging/output growth. Free-space probing currently supports Unix hosts and
uses `statvfs` available blocks, respecting filesystem availability to the caller.

## Ownership and recovery

`catalog.lock` serializes catalog initialization, WAL selection, admission, resize,
release and recovery. SQLite commits without waiting for the disk, since a
reservation means nothing once the host stops. Each admitted row
also has its own UUID-named, empty owner lock file, held exclusively by the guard.
The descriptor binds that file's device and inode. Project/run input or scientific
catalogs are not changed by resource admission.

A live, paused or slow owner retains its kernel lock. No clock, PID lookup or lease
expiration can reclaim that reservation. Opening a second handle probes the exact
recorded file identity and tries to acquire its lock. Only an available lock proves
the original owner is gone. The row is then retired transactionally before the old
empty lock is removed. New admissions and snapshots recover such abandoned rows.
The final kernel reference releases a lock even when Rust destructors do not run.
Explicitly supervised external work can inherit an owner description. Once an
owner exports it, release drops its own reference under catalog exclusion and
probes a fresh description before deleting the unchanged row. An inherited child or concurrent
pre-exec fork keeps capacity held until its last reference closes. Default
close-on-exec behavior remains in place for descriptors not explicitly passed.

Missing, replaced, aliased or symlinked ownership evidence is held as an error;
absence does not establish an owner's death. The exception is a reservation admitted
in an earlier boot of the host. Its owner cannot have survived the restart, so the row
is retired even if a power loss separated it from its lock file. A lock that is still
held keeps its reservation in every case. Changed descriptors and unsupported
catalog schemas also fail explicitly. An ordinary owner that never exported its
description can still retire its own unchanged record even if the pathname was
removed/replaced; it does not unlink a substituted file. Exported owners retain
the row when fresh ownership proof is missing or changed.

`ResourcePool::recover` additionally inspects the private owner directory for
empty, unlocked, canonical UUID lock files with no catalog record, such as files
left before a failed catalog commit. It preserves active locks, unknown names,
nonempty diagnostics and unrecognized evidence. Recovery operates only on pool
coordination metadata and never deletes project payloads. This local crash protocol
does not establish power-loss qualification.

## Evidence and remaining integration

Export and survey retain no inspection inventories or guards while waiting for
their write reservation. After admission, they rebuild the plan and compare its
selected-generation/file fingerprint and resource request before creating outputs.
This adds a verification pass so a stale inspection cannot silently authorize new
work. The initial claim is now sized from selected generation and scientific-request
JSON lengths before decoding. Scoped catalog reads and disk witnesses enforce
the admitted JSON byte budget, and payload verification streams against the sealed
inventory with entry/depth limits. It preserves artifact kind, hash, size, unexpected
file and authorized-absence checks. Native allocator overhead still needs complete
qualification.

Native transcript tables reserve the bounded HDF5 cache, numeric windows,
and identifier buffers. For DE results and size factors, export reads the
authenticated string offsets during inspection. The write claim covers one
row's longest identifiers and annotations, including buffer growth, plus fixed
reader and output buffers. The disk allowance continues to cover the complete
text projection.

Strict-export planning now includes cohort/selector/run metadata, and those
catalog collections enforce byte/row budgets before cloning or decoding values.
Active cohorts fetch selected members without materializing inactive history.
Sample-sheet parsing is limited to its admitted byte size, verifies consumed
checksums and stable file observations, and checks cancellation within reads.
Strict-export configuration reloads now reserve decoding memory from the observed
file size and enforce that admitted size through checked reads. Metadata planning
follows reachable producer edges and bounds the largest producer-document working
set. Initial configuration loads precede export admission. Table projection and
source verification check cancellation within bounded reads and writes, including
inside long records.

Fresh CLI `normalize` and `deseq2` requests use separate metadata inspection,
planning and native request-preparation claims. Formula source/depth and term/
column expansion are checked before native construction. Measured metadata,
cohort and input observations, contrast encoding and model expansion bound
request preparation. The frozen request is streamed under a separate disk
limit. A project with local history also reserves room to decode prior
manifests and descriptors. The decoded design is dropped before shared
producer or execution waits, then reloaded under the execution allowance.
Small healthy local cache proofs use a fixed allowance without opening the pool.

When no complete shared analysis matches, an atomic compute claim covers
the single fitting thread, estimated import/fitting/transform memory, output disk
and transcript-pooling scratch on the system temporary filesystem. Scalar plans
use authenticated external TSV bounds or exact native HDF5 shape and identifier
bounds, biological sample count and contrasts. The estimate includes decoder costs
and simultaneous read pins. Native import retains decoded state after all required
source views are ready. The compute allowance
lasts through output sealing and freezing the publication request; final generation
publication has its own admission. The model `native-de-import-fit-publication-v4`
is recorded in the `abundance input resources admitted` event. It is calibrated
against measured runs (`python3 bench/calibrate.py --de`): 64 MiB plus eight
times the largest input, 128 bytes per transcript, 32 per transcript-sample, 64
per mapping-row-sample and 1,024 per mapping row; output disk follows the native
HDF5 layout of the three matrices and one table per contrast.

Converted abundance and matrix retries drop every decoded input plan and read pin
before waits. A small zero-CPU control reservation remains owned across blob
contention and subsequent catalog-capacity readmission. A bounded selection digest
refuses changed/disappeared mandatory conversions. Capacity and blob waits use
one cumulative allowance; resource configuration stays outside scientific keys.

Verified current or historical reuse precedes fresh execution. A request waiting for
memory holds no CPU claim; cancellation interrupts admission. After waiting, RNAA
rechecks inputs, scientific settings, eligibility and reference selection before
starting fresh work. Failures leave the previously published generation selected
and release the claim. Resource configuration does not change scientific keys.

Complete [shared normalization/DE reuse](shared-results.md) instead admits source
metadata, bounded header inspection, current request/metadata decoding and all
future numerical/provenance/publication copies. Combined retained source and copy
allowances must fit the configured memory policy. The source remains pinned and
verified through local publication; waits for a producer retain no CPU or decoded
design. Cancellation or changed inputs preserve the previous selected generation.

This is cooperative estimated admission, not an allocator-enforced ceiling. Initial
catalog/configuration and other documented small cache envelopes remain outside
these claims. Third-party fitting/transform allocations and the request/copy
estimates still need larger-cohort qualification and prompt internal cancellation.
Direct library calls to `DeseqJob::run` use the caller's resource allowance.

DE output serialization borrows native numeric buffers for data-only HDF5 tables
and matrices, avoiding three additional gene-by-sample matrices. Text projections
are generated under export admission rather than retained as duplicate outputs.
The normalized buffer is released before computing the transform. Annotation
parsing keeps only the gene-to-symbol/biotype map, rather than retaining another
complete string table. Numerical engine allocations still determine the fitting
peak; these changes reduce output-phase duplication without establishing an
allocator-enforced limit.

Tests cover atomic multi-resource admission, independent handles, restrictive
policies, zero-dimension policy changes, resizing, disk growth, rollback, orphan
maintenance, missing/replaced ownership proof, cancellation before/after admission,
timeouts and unsupported schemas. Eight competing threads and six separate child
processes pass multiple waves through the same memory budget. A real child is killed
while holding capacity; a live child remains protected and the dead owner's row and
lock are recovered before replacement admission.

The remaining producer changes must reserve from this backend before heavy preparation,
not merely before the final numerical call. They must cover raw validation and
FASTQ decoding, reference/index ownership, worker-local caches and counts,
remaining request/design preparation, other network/module
phases and final publication. Reuse should avoid unnecessary heavy claims. Actual
supported-host measurements remain necessary to qualify those estimates and the
combined workflow. The complete operational resource milestone remains open.

Quantification and preprocessing reserve from the shared pool and use a
checked FASTQ reader to enforce their bounds during decoding. Native
preprocessing acquires a credit for each batch and holds it through queueing,
execution and ordered-result writing. Paired input is read together within
that window. See [FASTQ preparation](fastq-preparation.md) for the limits.

## Current preprocessing integration

`[resources]` defaults to the common per-user directory
`$HOME/.cache/rnaa/resources/v1`, available CPU parallelism, 75% of detected memory
capacity, 1024 MiB disk headroom and a 300-second capacity wait. A configured pool
must be absolute. Use a local directory shared by the participating processes;
different pool paths do not coordinate. This is per user, not cross-user admission.
The home directory default assumes local storage. CPU worker budgets continue to
limit each command separately.

Automatic memory detection supports macOS and Linux. Linux also intersects the
standard cgroup v2 `memory.max` and v1 `memory.limit_in_bytes` locations when present.
Set `memory_mb` explicitly for other/nested mount layouts or a different operating
system. Capacity is not currently free RAM; unrelated applications and unconnected
RNAA producers are outside this ledger. Configured limits are cooperative contracts,
not operating-system controls.

Preprocessing first reserves one CPU and memory for capturing its inputs.
It releases that claim before acquiring a larger engine reservation. The
engine request covers worker threads, memory, compressed outputs and metadata.
If the streaming reservation cannot grow, preprocessing can release it and
retry with a claim for the observed prefix and a single compact batch.
The engine guard covers native thread joins, source verification and report
and manifest writes.

The engine claim includes a 64 KiB compressed output buffer per mate.
Each file write drains through the disk admission check. Final flush
errors prevent publication and preserve their typed resource condition.

The estimate covers the input blocks between threads, one batch in all its
forms, per-cycle statistics and report curves, the reads held for adapter
detection, decoder and writer buffers, and stacks. The claim grows before a
record that exceeds it is passed on. While it waits for memory, preprocessing
lends its idle CPU threads. If growth is refused, it releases the claim,
reserves the observed shape and reads the input once more.
[Trimming engine](fastq-preparation.md#trimming-engine)
The reader enforces the admitted decoded bytes, record count, and record
sizes. The report and
manifest share a checked metadata byte cap. Current trimming defaults
preserve or shrink normalized FASTQ bytes. Enabling UMI or header expansion
would require revisiting the estimate and write contract.

Memory constants remain conservative estimates requiring supported-host RSS
qualification, including allocator overhead. They do not establish a process ceiling.
Disk promises remain conservative until the engine returns; visible writes are
not progressively subtracted. Healthy historical/current reuse precedes admission,
including when the pool is unavailable. Typed admission errors cannot become an
engine-error bypass. Ownership checks cancel capacity waits and streaming reads.

The ingest scheduler now cancels and joins remaining workers when its driver exits
with an error. It does not detach them and return while their allocations or owned
attempts remain live. A native computation may still delay that join until it ends.

## Current quantification integration

Owned CLI quantification performs healthy historical/current reuse before opening
the pool. Fresh work admits fixed-buffer memory and one CPU before
index inspection and FASTQ witness capture. It releases that claim before waiting for heavy
capacity. Mapping threads are clipped to the shared policy's CPU capacity
before estimating memory and cache tables. Admission precedes output directory
creation and the mapper reads normalized buffers directly.

Cold loading atomically admits two claims: the index and the first run. The total
memory promise covers the larger of loading plus retained setup, or resident graph
plus run state. The first run's allowance remains unused during loading and covers
part of that transient peak. Once loading ends, the index claim shrinks to its
resident estimate. This avoids holding an index while waiting to admit its first
run. Later runs reserve their own CPU, memory and output allowance.

The graph owns its memory guard and is freed before the guard drops. Active runs
retain the graph through an `Arc`; each has an independent run guard. The index
claim may name an already finished first attempt: its kernel lock, rather than
the attempt's status or a clock, establishes allocation ownership. A group cannot
mix different pools or admitted and unadmitted loads.

On a memory wait, a group may evict its own idle graph when the pool has no CPU
owners left to make progress. Preprocessing in the same scheduler can also evict
the idle graph when a memory request or resize is denied. It releases the graph
after the pool lock is free. Active runs keep their graph references through
mapping, and only memory denials trigger pressure relief.

Between count jobs, the scheduler can keep the graph while local preprocessing
feeds the next wave. It sets an idle deadline of up to two seconds and at most
half the configured resource wait. The scheduler releases the cache when that
deadline expires or the local pipeline stops feeding it. Waits check
cancellation and ownership, report the first capacity reason, and honor the
configured timeout. Each process allocates its own graph.

The `kallistors-streaming-mapping-em-v2` model keeps a fixed 64 MiB process
allowance with the shared index reservation. Each run reserves its packed-read
queues, EC keys/counts, sparse EM state, target arrays, lookup caches, worker
stacks, decoder buffers, and output promises. Paired parallel mapping groups
parser batches into logical jobs of approximately 8 MiB of sequence data. The
minimum decoded sequence length bounds how many preallocated batches can
coexist. Readers enforce the admitted sequence,
line, record, fragment-count and total-byte bounds before engine batch allocation.
During unstranded sequence-only mapping, paused readers can return consumed
or over-reserved decoder scratch before waiting for growth. Both mates
use the new allowance at their next refill even if growth is refused.
If a live claim cannot grow, a single retry can reserve the observed prefix and
reopen the verified inputs. Unsupported 32-bit counter/span requests fail explicitly.

The engine restores an 8 MiB default thread-local match table on scope exit even
when a smaller budget was requested. The estimate includes that restored capacity;
mapping runs in a joined scoped thread so those private caches die before the run
guard releases. Reader buffers, mapping/EM allocations and engine output writes
also finish under that guard. `parameters.resource_execution` records the estimate
and index/run reservation descriptors without changing scientific request identity.

EC class/member estimates use conservative subset envelopes of decoded index
classes and observed fragments. Shade references use a target-union envelope.
Complex ambiguity can therefore reject a workload whose actual observed EC
diversity would fit. These constants need supported-host RSS and production-scale
qualification; they do not establish a hard process memory ceiling. The compatible
library API without an `ExecutionResources` context retains per-job preflight and
does not enforce shared run admission. Production owned CLI work supplies context.

Real-index tests cover shared ownership, active-run protection, cancellation during
loading, idle eviction and mapping parity. Six independent processes contend with
two-claim bundles without exposing partial admission. Two actual CLI processes
share one pool: cancellation during a confirmed capacity wait releases no partial
claim and the surviving project finishes. A constrained preprocessing/quantification
workflow finishes all worker waves. Shared-blob copying, generation sealing,
remaining quant retention and analysis still need their own
admission. Prompt interruption inside active engine calls remains separate work.

## Current download integration

Fresh owned downloads, including `recover_inputs`, use the same host policy and
pool as preprocessing/quantification. Historical/current reuse precedes opening
the pool; verified checksum-backed history remains reusable even with an
unavailable pool or a newly lowered memory limit.
Reference-source HTTP uses this admitted transfer protocol as part of the
reference workflow described below.

When an active-size limit is configured, a fresh owned download first uses
`download.storage-inspect`, which reserves one CPU and 64 MiB for read-only inspection.
The scan keeps directory iterators open through its 64-level depth limit, with
at most 66 directory handles including the root and the boundary check.
The scan and its shared-capacity wait use the same `resources.wait_seconds` deadline
as the subsequent active-size wait. It releases claims and traversal buffers between
observations; cancellation and source revalidation remain required. Inspection
errors cannot authorize an understated observation. See the
[active-size contract](storage-usage.md#active-size-gate) for included roots,
symlinks, logical byte semantics, timeout behavior and qualification limits.

Phases release their claims before waiting for the next phase:

1. Private-cache verification reserves one CPU, descriptor-dependent bounded
   receipt memory and metadata writes. Receipts are read through a byte cap and
   still need their original source/digest/version evidence.
2. Resume planning reserves one CPU, 48 MiB and 4 MiB of future coordination
   writes. It checks prefix identity/hash and only trusts the durable checkpoint,
   not a partial file's raw length. Prefix hashing checks ownership/cancellation
   every approximately 8 MiB; cancellation cannot reset a valid prefix.
3. Transfer reserves one CPU, 48 MiB for bounded streaming/client/hash state and
   future file writes plus 4 MiB of metadata. A known total reserves only bytes
   after the proven prefix. Unknown totals start with an 8 MiB write window and
   check capacity before extending it; this is not a total download-size limit.
4. Completed private files are verified and receipted under a fresh verification
   claim. A complete FASTQ group then obtains the same bounded-line scan request
   used by preprocessing and quantification. SRA payloads do not claim FASTQ
   validation or extraction; extraction has its own owned phase contract below.
5. Publication reserves one CPU, a 48 MiB base plus inventory-dependent memory,
   and the full extra copy plus metadata bytes before beginning a generation.
   Larger decoded FASTQ lines can raise the staging allowance. Disk requests
   name the generation directory and the project catalog so each destination's
   available space is checked, including on separate filesystems. The backend's
   conservative shared-backing sum still applies. After staging and manifest
   writing, a smaller control claim covers retained state while the final
   catalog and shared-view allowance is acquired for sealing and registration.
   The data-copy reader cannot write beyond its preflight byte promise;
   truncation/growth or cancellation discards its temporary output. Source hashes
   and the existing source/cohort/attempt fences remain required before commit.
   Publication uses the file records produced by staging and checks each HTTP
   receipt against its staged file and selected source. Transfers and their
   receipts retain catalog order so a retry can reuse files that completed
   before a later transfer failed.

When headers reveal a total that cannot fit the existing window, the response and
all CPU/memory/disk guards unwind before readmission waits for the complete size.
The next request runs under that full allowance. If a server ignores Range, the
private prefix is reset and its real storage reclaimed before reserving the full
replacement. Known-size promises shrink after flushed checkpoint progress.
Unknown-size growth uses a nonblocking resize: refusal checkpoints the proven
prefix and exits with a typed admission error, releasing all claims. It does not
wait while retaining a response or treat capacity refusal as another network retry.
Retrying later uses the original validator-aware resume protocol.

Request/retry buffers finish before a capacity wait or network backoff. Capacity
waits honor both the configured pool timeout and the transfer deadline, as well as
the current job fence. The generic blocking admission path logs its first wait
reason. HTTP checkpoint JSON is capped at 1 MiB; invalid resume evidence cannot
authorize reuse. A premature EOF, source change or failed admission cannot publish
a partial generation.

`parameters.resource_execution` records download publication estimates/ownership
and per-file transfer observations. Resource settings remain outside download
request revision 2. Publication capacity failure preserves the existing head and
the private verified cache; a larger-capacity retry can publish without refetching.
These are conservative allocation/write models needing supported-host RSS and
combined-workflow qualification. Download copies still coexist with their transfer
cache until commit, and their disk promise is conservatively retained for the whole
publication phase. Unrelated processes and unadmitted producers remain outside the
ledger; complete analysis admission and other producer publication remain open.

## Correlation resource coordination

Analysis catalog planning budgets 16 bytes of workspace per admitted JSON
byte. The JSON, row, and tree limits derive from the fourfold compact-to-witness
expansion. Model preparation, native readers, and output publication have
their own allowances. [Measured analysis claims](../review/reports/WP6.md#size-analysis-catalog-memory-on-the-pinned-cohorts)

Larger upstream producer/custom metadata uses `corr.metadata-inspect` for scalar
sizing and `corr.metadata-prepare` for bounded table/header/configuration/catalog
work and capped metadata writes. Source witnesses and catalog/configuration plans
are rechecked after admission waits. Producer validation authenticates the sealed
DE descriptor and compares current normalized columns/membership and replication
constraints with its frozen model; it does not rebuild a native DE design.
Small metadata uses the explicitly bounded startup envelope documented in
[model preparation](correlation-model-preparation.md#producer-and-custom-matrix-metadata).

Small verified cache proofs use a bounded startup baseline before opening the work
pool. They authenticate the exact descriptor bytes and consumed sources without a
native fit. Larger cache validation uses separate `corr.cache-inspect` and
`corr.cache-validate` claims, including model/catalog decoding and bounded metadata
observation copies. It can reuse the existing generation without fitting again.

Fresh request preparation uses one CPU in `corr.compute`, `corr.model-plan` and
`corr.model-prepare`. Input planning discards decoded tables before waiting for
native fitting. The fitting claim covers input/native/serialization/catalog memory
and bounded metadata/private-request writes together. Generation creation happens
after fitting admission. The request is frozen into owned unpublished work and its
decoded model released before selection or any later wait. See
[model preparation](correlation-model-preparation.md) for estimates, cache bounds,
source/configuration revalidation and library responsibility.

Filtered selection performs its separately admitted work described below, then
releases its allowance before adjustment inspection. Adjustment inspection uses
one CPU, 64 MiB plus frozen-request reload memory, and fixed matrix buffers. It
loads the authenticated model only after admission, fingerprints its encoding,
then drops the model and inspection claim before execution admission. Execution
requests one CPU, working/reload memory and space for the adjusted matrix and
exact model-design JSON encoding together, then reloads the model under that claim.
After admission it checks the model/schema, consumed shapes/digests and source
witnesses, streams rows, caps both outputs and releases the claim after dropping
the returned ID collections. Output estimates assume worst-case floating-point
formatting and can reject work whose actual output would fit. See
[adjustment admission](correlation-adjustment.md) for API scope and limits.

Before network computation it releases the intervening CPU claim and requests
CPU, the engine's estimated working memory plus 64 MiB, and the engine's estimated
primary output size together. The engine repeats preflight and refuses a changed
estimate after admission. Its output writer refuses to exceed the promised byte
count. Capacity waits observe the job cancellation fence and do not hold CPU
while waiting for memory. Network execution also checks cancellation between
input-preparation steps and periodically between tiles; an individual read,
preparation step or tile is not interruptible. Cancellation preserves the prior
published generation. The primary output promise is released after it is written;
subsequent disk checks see the space actually consumed.

These are cooperative estimates, not operating-system limits. Initial catalog/
configuration loading, retained startup objects, nested upstream count-validation
readers and the bounded small metadata/cache envelopes remain outside complete
shared admission. No decoded correlation scientific design survives network, module or
annotation waits. The network output promise covers only the primary network
table. Final manifests and publication have their own claim, including request
reload memory; private request work is removed before sealing.
Other analysis/publication phases still need complete coordination; CLI
normalization/DE admission is described above.

The `corr.prepare-network` claim covers fixed-buffer inspection of the adjusted
matrix and, when configured, the GMT. The plans share the adjusted matrix witness
and use the frozen request's pathway digest. The `corr.modules` claim covers input
validation and computation with the estimated memory, resolved CPU threads and
future output disk space. Matrix dimensions, record sizes, identifier bytes and
GMT field bounds are enforced before allocating parsers receive the bytes. Every
consumed input must match its SHA-256 witness. Module data and its claim are released
before the network work claim. The six module tables and manifest share an
enforced write allowance. Final publication has its own claim.
The job fence is checked within reads/parsing, between graph tiles, PCA rows,
modules and enrichment calls, and within output writes. A single native ranking,
eigendecomposition or enrichment call still needs internal cancellation support.
See [module enrichment](module-enrichment.md) for API and qualification limits.

Annotation sidecars now have independent `corr.annotation-inspect` and
`corr.annotate` claims. Inspection uses one CPU, 64 MiB and fixed-buffer TSV scans.
Execution reserves one CPU, estimated annotation-map/parser memory and future
sidecar writes before decoding. Waits retain neither decoded annotation data nor
an earlier CPU claim. Bounded parsers verify the exact consumed source bytes;
record/ID/dimension growth fails before allocating readers see it. All sidecars
share one output allowance and publish each file only after input verification.
The phase checks cancellation within reads/writes and row batches, preserving
the previous complete generation on failure. Healthy reuse precedes admission.
See [correlation annotation](correlation-annotation.md) for the estimate model,
format compatibility and qualification scope.

Final publication uses `corr.publication-inspect` (one CPU and 64 MiB) followed
by `corr.publish` (one CPU, estimated decoded metadata memory and future local
metadata/SQLite writes). Inspection bounds its payload inventory to 4096 entries,
depth 64 and 16 MiB of encoded witnesses. Scalar SQLite byte lengths include
reference/QC, retained-history, binding and cleanup proof metadata; the request is
counted without allocating another JSON value. Decoded inventories do not survive
the capacity wait. After admission the plan and payload fingerprints must match.
The generation owns the claim through final validations, sealed metadata lifetimes
and the atomic commit or rollback. Catalog rows, consumed documents, configuration
and generated JSON enforce their admitted limits. Disk estimates include file
metadata plus conservative SQLite/index/WAL overhead, rather than a hard SQLite
write cap. These estimates still need larger-history qualification; they do not
cover earlier request discovery or give OS memory limits. See
[correlation resources](correlation-resources.md) for exact scope and cancellation.

Filtered gene selection uses `corr.selection-inspect` (one CPU, 64 MiB and fixed
buffers) followed by `corr.select` (one CPU, estimated identifier/parser/selection
memory and future selected-table writes). No decoded set or previous claim survives
the wait. Consumed bytes must match the admitted witnesses; TSV shape guards run
before allocating parsers. Selected rows retain field digests for bounded rereads,
and output has a hard byte allowance with atomic file replacement. `all` bypasses
selection and leaves validation to adjustment. Selection revision 1 corrects
data-row BOM identifier handling, so earlier filtered requests recompute; resource
changes still preserve reuse within the revision. See
[gene selection](correlation-selection.md) for estimates, input proof and limits.

For an external matrix, sample selection reads its header rather than loading the
numeric matrix before reuse. A size-bounded file witness is checked against the
scientific request and again before reuse or publication. These observations detect
ordinary input changes; they do not lock out an external writer. With an `all`
gene set, adjustment performs the first full streaming validation, avoiding
an earlier numerical matrix allocation. Filtered selections scan and validate one row at a
time, retaining gene identifiers and selected row positions rather than a full
numerical matrix. Top-variance selection keeps at most the requested number of
ranked positions; it preserves stable ties and output order. Adjustment streams the selected rows; later correlation loads the selected
matrix, and the identifier set grows with input rows. Selection still precedes the adjustment claim; later network
and module work have their own allocation behavior.

## Current reference integration

Fresh owned reference work acquires source verification/transfer, decoded planning
and native build/publication claims. Healthy current/historical reuse happens
before opening the pool. Bounded provider discovery and local source hashing still
precede reference identity/ownership; provider listings/checksum catalogs have a
1 MiB decoded cap. This metadata work does not establish a process-wide resource
ceiling. The preparation callback checks both the parent analysis owner, when
present, and the independent reference attempt.

`refs.max_source_line_mb` defaults to 1 MiB per decoded FASTA/GTF line.
`refs.max_decoded_mb` defaults to 0, with no aggregate cap; a positive value applies
across the full decoded FASTA and GTF group. New work requires UTF-8 headers/GTF and
ASCII sequence symbols. Long unwrapped sequences need an appropriate line setting.
The scan counts sequences, bases, names, k-mer positions, annotation rows/strings,
decoded hashes and largest lines without retaining all sequences or annotations.

FASTA planning counts distinct clean canonical k-mers exactly using bounded sorted
runs. Case and U/T normalization match the native builder; windows containing other
symbols contribute a conservative additional cardinality allowance. Poly-A trimming
can lower the builder's actual count. The planner retains a 4 MiB key buffer,
merges at most 32 runs at once and compacts levels online. It reserves one CPU,
64 MiB plus sixteen line allowances, and checked 16 MiB future-write windows plus
4 MiB metadata on the generation filesystem. Buffered bytes flush before renewing a
window. Refused scratch growth fails without retaining CPU in a capacity wait;
all owned temporary files and buffers drop before the guard. Final graph/cardinality
observations escape, not the sorted runs. GTF planning uses a separate bounded claim.

The build reservation is calibrated against measured kallistors builds
(`python3 bench/calibrate.py --refs`): 64 MiB plus 32 bytes per unique k-mer
and per k-mer position, 8 per decoded byte, 1,024 per transcript and 8 per name
byte, plus 16 MiB and half a byte per position for each build thread. It is
2.5 to 3.7 times the measured peak on the benchmark and stress transcriptomes.
The serialized-index allowance is 64 MiB plus 48 bytes per unique k-mer, 4 per
position, 256 per transcript and 8 per name byte; a larger index fails the build.

A small admitted setup step creates the generation coordinator and private
`.rnaa_reference_work` directory before scanning. Sort runs live inside that
owned unpublished container. Normal completion/cancellation
removes them; after a killed process, kernel-lock recovery releases its claims and
the existing unpublished-generation preview/trash/purge workflow can recover the
physical files. They are not untracked system-temporary data. Successful sealing
requires removal of the work directory.

Only after planning ends does the workflow admit the native phase. Its memory is
the maximum of decoded graph/occurrence/serialization and annotation/validation
allowances, plus metadata; serialized input file size is not a graph multiplier.
Distinct clean keys reduce excessive estimates for overlapping transcripts. Bounds
still use conservative graph fragmentation and occurrence envelopes and may reject
workloads with lower actual use. Requested index threads are clipped to pool CPU
capacity; manifests record requested and effective values. Constants and planner
overhead require supported-host RSS and production throughput qualification.

One native-phase guard covers bounded original-source copies, annotation tables,
index construction and inspection, mapping validation, manifests, generation
sealing and registration, and successful transfer-cache removal. Future disk
promises cover the generation store and project catalog. Kallistors reads plain
and concatenated gzip FASTA directly from the protected generation copy on any
admitted CPU budget. The small coordinator setup has its own earlier claim. Memory/file promises
are retained conservatively through the phase. Index report dimensions, serialized
index bytes and table sizes must fit the plan before publication. A joined scoped
index thread ends before the guard releases. Active numerical calls still need
prompt cancellation support; waits, planning, copies and annotation work use fences.

Compressed FASTA is decoded completely into bounded temporary plain FASTA before
calling the present builder, which otherwise reads only its first gzip member.
Staging must match the planned decoded byte count and hash. GTF also reads every
gzip member. Reference request revision 2 records
`complete_multimember_fasta_gtf_v1`; old revision-1 bundles rebuild once, retaining
their original files/history. Byte-identical rebuilt indexes preserve count-binding
identity. Limits, thread allocation and reservations remain execution observations.

Transfer caches include the reference subject in their ownership key, so one
reference cannot remove another reference's identical-URL source during cleanup.
Private copies and original content hashes remain checked across preparation.
Real CLI tests confirm two projects wait before heavy work, cancellation leaves no
partial claim, the surviving project publishes, and cancellation during external
planning removes temporary runs. Capacity rejection preserves prior bundles;
healthy historical selection still works with a lowered limit and unavailable pool.
An actual killed planner is also recovered through unpublished trash and expired
purge without publishing a reference or deleting its original source.

To repeat the local synthetic profile with Python 3.11+ and a current SQLite runtime:

```sh
cargo build --release --all-features -p rnaa
python3 scripts/benchmark_reference_resources.py \
  --transcripts 1000 20000 --threads 1 2 \
  --report target/release-evidence/reference-scale.json
```

Each case has a fresh process, project, source fixture and private pool. The report
records full-process peak RSS, elapsed time, declared build memory, actual distinct
keys/node counts, output sizes and source/binary/toolchain witnesses. It checks
scientific request/mapping/graph-count consistency across thread allocations and
that no resource rows or temporary files remain. Input generation and project init
are excluded from timing; acquisition, planning, native work and publication are
included. These overlapping synthetic references do not establish production or
cross-platform release qualification, and process RSS includes baseline overhead
outside the individual cooperative phase claims.

## Shared scientific results

Complete matching count, normalization/DE and correlation generations use
independent copy admission instead of repeating numerical computation. Initial
source verification atomically admits CPU and decoded metadata. Stage-specific
validation, header inspection, copying and final correlation publication suspend
foreign proof before waiting: decoded inventories are dropped before returning
metadata capacity, while a bounded identity and read-only maintenance pin remain.
The next complete phase admits source metadata and its CPU/memory/disk work in one
bundle. Resume checks pool and exact consumer identity, metadata bounds, the full
canonical scientific request and complete seal/registry evidence. It cannot
substitute another source or consumer. Only sealed registered outputs or explicitly
known private inventory paths can be copied.

Decoded copy requests drop before final correlation and normalization/DE publication waits. Publication
reserves shared discovery-index metadata and future SQLite writes as well as local
metadata; its source proof and work claims remain held through final validation and
the normal atomic generation transaction. Shared count publication includes the
current extraction-source recheck in its complete memory/CPU request, preserving
that check through commit without a nested resource wait. Existing same-key producer
exclusion is independent of these different-key capacity guarantees.

Controlled core contention and whole-command different-key correlation tests cover
metadata-prefix release; a single/paired SRA count test covers shared publication
with only one CPU. These do not qualify every combined workflow or large retained
history. Whole-project source metadata estimates remain conservative; initial
configuration/catalog objects, small resident current-input witnesses and remaining
nested readers still need their separate admission/qualification work.

## Owned SRA extraction

The [xsra wrapper](sra-extraction.md) sizes per-run catalog metadata before
decoding it. A run with retained extraction history uses scoped metadata
and verification claims for cache lookup, then drops decoded data before
an execution wait. Fresh work atomically admits the metadata
publication allowance and a three-CPU peak native/guardian/parser envelope;
competing commands cannot each retain metadata while waiting for an execution
claim that no longer fits. Exact frozen-input promises and bounded output windows
account for disk separately. The executable is authenticated against the
admitted request while copying it. Publication retains metadata ownership
through commit.

Evidence-only `extract_source` selection uses the same admitted metadata/cache
verification path, without the native three-CPU envelope or fresh output promises.
It runs as an owned scheduler worker so another ready run can progress during its
capacity wait. A cache miss releases its claims and leaves physical reconstruction
to a later `extract` attempt. Metadata selection cannot create a generation or
claim that pruned reads are physically available. Scheduler shutdown cancels and
joins both kinds of extraction workers before releasing their ownership.

Current-source observation has its own bounded inspection claim. It shrinks to
the resident witnesses while downstream work waits, then readmits inspection/CPU
capacity for verification and retains that claim through the consumer's final
catalog transaction. Tool selection, source bindings and complete registered read
roles are rechecked. Growing catalog rows fail under the frozen reader limits.
The owned extraction calibration samples combined RSS for the adapter, guardian,
and decoder. Two pinned public archives stayed within the measured bound after
the metadata claim was sized from the existing per-run catalog and configuration.
Larger archives and retained histories still need coverage.
[Extraction calibration](../review/reports/WP6.md#owned-sra-extraction)

## Project reports

Project report inspection uses one catalog reservation for the selected
analysis and quantification generations, their reachable parents, and the
cohort and run records used for report metadata and QC. Rendering admits
table reads and uses the PCA and cohort diagnostics recorded during fitting.
An empty project uses only the metadata allowance.
[Project report calibration](../review/reports/WP6.md#project-reports)


## Fresh count publication and immutable views

Fresh owned native/shared count publication uses a separate 64 MiB inspection
claim before planning the payload, manifest and retained catalog/configuration.
The complete work claim covers decoded metadata, view verification buffers, the
current SRA source check, project copy fallback/staging, global blob copy and
project/store metadata and SQLite/WAL writes. Foreign decoded producer metadata
and completed copy claims are dropped before the final atomic source/work wait.
Plans are rechecked after admission. Generation sealing and source validation
retain the same work claim through final registration, so either guard dropping
cannot release it underneath the other and no nested CPU wait is needed.
The wait callback runs only after denied bundle admission, outside catalog
exclusion. Count publication uses it to release idle indexes on actual memory
pressure; a successful immediate admission preserves the shared worker index.
Capped final provenance edits and producer-manifest output checks occur under the
work claim. Scoped current-configuration reloads enforce the measured file limit.
The model is `quant-publication-v1`; planned/admitted events expose its request.
Reconciled retained outputs and initial input/configuration phases retain their
existing contracts. Large-history, combined-load and actual allocation bounds
still require separate qualification.


## Final normalization/DE publication and views

Fresh native and shared-result DE/normalization release fitting/copy claims and
freeze the relocated request before final admission. A one-CPU, 64 MiB inspection
measures the complete payload and retained catalog/configuration. The independent
`de-publication-v1` work claim includes request decoding, generation documents,
verification buffers, full local clone/copy fallback and staging, unique shared
payload bytes, per-file owner rows and SQLite/WAL allowances. Foreign source
metadata resumes in the same atomic source/work bundle after the wait.
Normalization, DE and correlation share the admission and recheck sequence.

Payload content, catalog bounds and configuration-file observations must still
match the plan. The generation retains the same work reservation through sealing,
registration and rollback. Ordered distinct blob locks and shared guards for equal
content avoid self-waits without merging separate file owners. Recorded producer
HDF5 and manifest hashes are checked against the fitted payload inventory. DE
finalizes its manifest while fitting or copying, so publication sizes only the
documents it decodes and writes. Scoped final reads and capped descriptor writes
remain within the measured metadata contract. Publication counts the frozen
request's decoded form separately. The streamed descriptor and catalog JSON
add encoded output space under the same document caps.
Controlled tests cover unchanged CPU usage during waits, same-size mutation,
cancellation, missing fallback allowances, commit/rollback claim lifetimes and
independent read-only views. These are cooperative estimates, not allocator or
filesystem quotas; large-cohort, retained-history and combined-load measurements,
correlation views and retained-project migration remain open.


## Correlation publication views and producer receipts

`correlation-publication-v2` extends final admission to all current numerical
correlation payloads. It includes complete project fallback/staging bytes, unique
global payload bytes, per-file owner rows and shared catalog writes. The generation
and its view preparation retain the same work allowance through commit/rollback;
foreign decoded metadata still drops before the atomic source/work capacity wait.
Module producer JSON bytes are included in metadata planning before decoding.

Selection and annotation capture output hashes while their existing producing
allowances remain held. Shared copies carry the authenticated consumed source
hashes onto their new local paths. These small file receipts survive phase waits
without retaining numerical matrices or decoded designs. Final inspection and
execution compare them to actual payloads. Original network/module witnesses are
checked before metadata resealing and again before generation sealing; a rewrite
before the first publication plan cannot become a new valid producer witness.
The planned payload/catalog fingerprint is also rechecked after admission.

The configured shared store uses the same ordered blob exclusion and per-file
ownership mechanism as count/DE views. Existing committed generations are not
rewritten. Larger combined-load/retained-history allocation bounds, remaining
input/reference payloads and power-loss qualification remain separate open work.
