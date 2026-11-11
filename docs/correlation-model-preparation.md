# Correlation model preparation and limits

Fresh correlation establishes matrix and metadata witnesses before model
construction. The fitted request serves semantic reuse and fresh execution, then
is frozen into owned work state so its model can be released between phases.
Input-contract revision 1 prevents reuse of older correlation requests without
this consumption proof; retained generations remain available for inspection and
frozen exports. The numerical correlation algorithm is unchanged.

## Producer and custom-matrix metadata

Before constructing the correlation request, `MetadataInputPlan` measures the raw
run table's rows, fields, decoded header/record bytes and consumed source identity.
`CorrelationHeaderPlan` measures a custom matrix header without retaining its
sample names. Their allocating readers enforce the measured shape before CSV can
grow buffers and verify the exact consumed SHA-256. Long column names are charged
per retained row, including technical-run grouping and model projections.

Larger preparation uses two separate claims:

- `corr.metadata-inspect`: one CPU, 64 MiB plus encoded configuration times 128,
  for fixed-buffer input/header inspection and scalar catalog sizing.
- `corr.metadata-prepare`: one CPU and the metadata/header/configuration/catalog
  working allowance together with future metadata-output disk space. Only scalar
  plans survive the wait. Catalog/configuration sizing is rechecked after admission;
  input consumers retain their original witnesses and reject changed bytes/shapes.
  No new correlation generation starts before metadata preparation succeeds.

The table estimate includes 512 KiB, source bytes times 32, rows times fields times
2048, rows times decoded header bytes times 16, and the largest record times 16.
The preparation claim includes four table allowances, twice the scoped catalog
estimate, twice the custom-header allowance, configuration times 128 and 64 MiB.
The output estimate also covers decimal expansion of short numeric exponent
notation. The disk allowance covers both filtered run metadata and grouped sample metadata;
atomic writers enforce their combined cap. These estimates need larger-cohort and
combined-workflow qualification; they are not OS memory limits.

A small startup envelope avoids requiring a compute pool for bounded metadata.
It permits at most 16 KiB of encoded/file configuration, 128 KiB of raw metadata,
2 MiB of input/header estimates and a 768 KiB scalar catalog JSON allowance.
The small path requires a primary matrix no larger than 16 MiB; larger primary
matrices and raw metadata bypass that startup scan and use admitted inspection.
Actual JSON reads remain capped at 128 KiB, catalog reads at 1024 rows, trees at
4096 entries/depth 64, filtered-table estimates at 12 MiB and combined metadata
writes at 4 MiB. Exceeding an inspection envelope moves to admitted preparation;
scientific validation failures remain errors. This fixed envelope is outside the
shared ledger. It is distinct from the later correlation model-cache envelope.

For the selected DE matrix, `DeProducerDescriptor` requires a verified committed
producer token and reads its descriptor against the seal's expected bytes. The
request digest, stage, algorithm and engines must match the committed current
contract. Current sample ordering/membership and normalized frozen columns must
match its recorded model; current missing-value, factor-level/reference and
replication constraints are enforced. With the same formula, engine, ordering and
columns, the previously validated deterministic design remains the same, including
transforms and offsets. Producer validation therefore needs no native DE builder
or decomposition. A model/engine mismatch requires refreshing DE. The producer's
matrix witness is carried into request construction for both implicit and explicit
selected-matrix paths. The numerical engine and scientific request encoding remain
unchanged.

Decoded producer/model/table data drops before this preparation returns and before
later capacity waits. The existing run/configuration/eligibility startup objects
remain a separate admission gap. Nested upstream count-validation readers and
initial catalog/configuration loading also require their remaining guards; these
claims do not establish complete command-wide admission.

## Input inspection and consumption

`preflight_model_inputs_checked` hashes each input and inspects its shape in the
same fixed-buffer pass. It retains scalar bounds and source witnesses, not decoded
headers or rows. The matrix body is hashed without parsing numerical rows; model
preparation needs its sample header. Metadata inspection measures decoded header,
record and ID bytes, row count and field count.
New source capture confirms the digest in a second bounded, cancellable read,
without sending duplicate chunks to the shape inspector. This rejects torn
snapshots when a same-size rewrite shares the original filesystem timestamp tick.
Existing-witness validation compares directly to its independent expected SHA-256
and retains one-pass hashing. Neither operation locks out external writers;
consumption and final source verification remain necessary.
Explicit custom-matrix selection uses the same bounded, witnessed header reader
before allocating sample IDs, including when adjustment is disabled.

Allocating CSV readers enforce those bounds before receiving data. Actual consumed
bytes must match the captured source digests and stable file observations. Source
witnesses are checked again after native preparation. A changed input cannot be
silently recaptured as the model's recorded source. Duplicate/blank metadata column
names, duplicate/blank sample identities and missing model samples fail explicitly.
Original sample order, numeric interpretation and valid model encodings are kept.

Inspection and execution agree on quoted fields, UTF-8 and CR/LF records. Initial
BOM handling also works across short reads: the parser receives the complete BOM
plus a data byte, avoiding premature EOF, and preserves subsequent BOM characters.
CLI request hashing, table reads and verification check the owning job's fence.
Native construction and SVD still have coarser cancellation boundaries.

Before allocating input tables, a conservative estimate must fit inside
`corr.max_memory_mb` (MiB). It includes a 512 KiB parser/hash baseline, source
strings and table cells, repeated header keys, record buffers and sample IDs.
The estimated input allowance is deducted before checking native formula expansion
within the same declared limit. These are cooperative payload estimates, not
allocator or process-RSS caps; larger-design qualification remains necessary.

## Shared preparation and model lifetimes

The CLI uses separate claims, checking the owning job during scans and waits:

- `corr.compute`: one CPU, 64 MiB plus a configuration allowance for fixed-buffer
  source capture and scalar catalog sizing.
- `corr.model-plan`: one CPU, the input/configuration allowance and 64 MiB before
  decoding model tables and resolving frozen metadata. It estimates native
  expansion without building the native model. All decoded planning data drops
  before fitting admission waits; the returned plan contains source witnesses,
  scalar bounds and a formula/schema fingerprint.
- `corr.model-prepare`: one CPU, estimated input/native/serialization/catalog
  memory and future disk space together. It rereads the witnessed inputs and
  constructs the native design once. Changed sources or configuration cannot
  become a newly admitted model. The claim covers semantic reuse checks, bounded
  metadata copies and private request serialization. A fresh generation starts
  only after this claim is granted.

The fitting allowance includes 64 MiB, twice the input estimate, four times native
expansion, a configuration allowance and the scoped catalog estimate. These
conservative envelopes include temporary JSON/digest representations. The future
write promise covers metadata staging, the capped private request and catalog/WAL
overhead; it does not change `corr.max_memory_mb`'s input/native limit.

Before selection or another capacity wait, the CLI writes
`metadata/.rnaa_corr_request_work.json` inside the unpublished generation and
releases the decoded request and its preparation claim. Only its digest, input
witnesses, encoded size and estimates survive. Reloading checks the exact consumed
SHA-256, size and request digest. JSON round-trip float precision preserves every
fitted value and policy number, including subnormals and signed zero.

Adjustment inspection/execution each reserve the reload allowance before decoding
the model and drop it before releasing their claim. Network, module and annotation
waits retain no decoded scientific design. Publication plans from the recorded
descriptor size, reserves reload/catalog/write memory together, then reloads the
request and removes private work before sealing. The generation retains that
publication claim through final validation, commit and decoded metadata disposal.
A cancelled or killed attempt can retain the private file only inside its owned
unpublished diagnostic container; successful scientific generations omit it.

## Model cache proofs

An unchanged input-contract-revision-1 model can be reused without another native
fit. Its descriptor must match the expected file witness from a verified committed
generation. Exact matrix/metadata digests, the metadata schema, scientific options
and engine identities must match. Current reference/QC/settings and complete output
verification still run before selection. A new capture of an altered descriptor
cannot authenticate its own model/source assertions.

The small pre-pool validation baseline caps configuration at 64 KiB, JSON at
128 KiB, matrix sources at 16 MiB, combined current metadata at 128 KiB, catalog rows at 1024, tree entries
at 4096 and tree depth at 64. It uses fixed-buffer scans and bounded model JSON
decoding, without decoding source tables or running the native constructor. This
path preserves small healthy cache reuse with a lowered work limit or unavailable
work pool. It is a bounded startup baseline, not a shared resource claim.

Larger validation first uses `corr.cache-inspect` for scalar sizing and then
`corr.cache-validate` for catalog/configuration/model memory and metadata-observation
disk promises. It can select the existing generation without fitting again.
Catalog/head collections, JSON readers and observation copies enforce separate
measured bounds. Raw metadata/schema changes that do not satisfy the exact proof
fall through to admitted model preparation; scientifically equivalent results can
still be selected after that rebuild. Resource settings remain outside scientific
request identity. Cache validation itself may require available capacity.

## Native expansion

A short formula can expand into many terms and columns before the engine can
check rank. Preparation checks source size (at most 64 KiB) and parenthesis nesting
(at most 64), then bounds expansion before invoking the native builder. Quoted
strings and backtick names do not contribute parenthesis depth. Structural
inspection counts terms and possible columns without materializing their products
or combinations. Checked arithmetic rejects overflow and excessive growth.

The bound covers additive/subtracted terms, interactions, nesting, powers,
intercept changes, dot and supported transforms in the pinned engine. Dot includes
formula-derived frame columns, even transforms later in the source. The native
transform frame is included when subtraction removes its columns from the final
model. Duplicate terms, redundant coding and possible factor levels are deliberately
overcounted. Encoded metadata is measured without constructing a JSON document.

Coefficient-name memory is bounded separately from sample metadata. The bound
includes frame identifiers, the longest factor/reference labels, treatment and
interaction separators, and normalized names for nested transforms and polynomial
columns. It counts all possible frame pieces, including dot and subtracted terms,
without constructing the names. Repeating sample rows increases the metadata and
numerical workspace allowance; it does not multiply the name allowance by the
entire repeated table for every coefficient. `ModelExpansionEstimate` exposes the
per-coefficient name bound as `coefficient_name_bytes_bound`.

Accepted source reaches the same native constructor, rank checks and residualizer
unchanged. The guard never substitutes another fit. Conservative estimates can
reject work whose actual construction would fit: simplify redundant expressions,
filter unused metadata rows/columns or raise `corr.max_memory_mb`. The fixed
source/depth limits require simplifying the source. Operational changes preserve
reuse within input-contract revision 1 when current validation fits its allowance.

## Library API and scope

`CorrelationModelInputPlan::input_memory_bytes` exposes the input estimate.
`CorrelationModelPreparationPlan::capture_checked` produces the disposable-data
planning boundary; `prepare_checked` validates its configuration/source proof and
builds within its measured allowance. `CorrelationRequestInputs` separates source
capture, authenticated cache-model validation and native request preparation.
`prepare_residualization_with_plan_checked` consumes its measured sources;
`prepare_residualization_budgeted_checked` combines capture and execution.
`correlation_request_checked` retains the original witnesses and accepts a job
fence. `read_correlation_samples_checked` supplies the bounded external-header
path. These APIs do not open a shared pool: callers own admission and the returned
model's memory lifetime. Convenience APIs use a 1 GiB allowance.
`AnalysisRequest<CorrOptions>::freeze_checked` and `FrozenCorrelationRequest`
provide the private work codec. Callers admit its exposed `memory_bytes()` before
loading and retain that claim through use; the codec does not open a pool itself.

`CorrelationModelLimits::preflight` inspects an existing frozen metadata frame;
`PreparedDesign::correlation` accepts a native-expansion allowance. DE preparation
does not use these correlation guards; its engine and numerical behavior are
unchanged.

Tests compare model/provenance values and native standard/expanded column bounds,
including transformed dot frames. They cover changed inputs, same-size header
growth, input refusal before reopening files, duplicate headers/IDs, short BOM
reads, long quoted fields, cancellation and malformed formula combinations. The
independent scientific reference fixtures remain the numerical acceptance gate.
Name bounds are checked against actual native names, including long quoted and
Unicode factor labels and nested transforms. A 2,048-sample/24-numeric-covariate
regression fits its declared 64 MiB expansion estimate and produces the identical
native model under the ordinary limit. This is a payload-estimate regression,
not a measured process-memory ceiling. Transform column counts and combinatorial
term bounds deliberately remain conservative.

Complete shared admission remains unfinished. Initial catalog/configuration reads,
retained startup objects and nested upstream count-validation readers still need
their remaining claims and guards. Larger producer/custom metadata preparation is
now admitted; its small fixed startup envelope remains outside the shared ledger.
The bounded small-cache baseline is also outside the shared ledger. Native
construction/SVD cancellation and representative-scale combined RSS/throughput
qualification remain open. The covered claims now start at larger upstream metadata preparation,
not at every earlier read in the command.
See the [remaining roadmap](improvement-roadmap.md).
