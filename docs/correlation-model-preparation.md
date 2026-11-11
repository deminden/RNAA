# Correlation model preparation and limits

Correlation captures its request once and uses it for both cache lookup and fresh
work. Matrix and metadata witnesses are established before model construction.
Input-contract revision 1 prevents reuse of older correlation requests without
this consumption proof; retained generations remain available for inspection and
frozen exports. The numerical correlation algorithm is unchanged.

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
`prepare_residualization_with_plan_checked` consumes its measured sources;
`prepare_residualization_budgeted_checked` combines capture and execution.
`correlation_request_checked` retains the original witnesses and accepts a job
fence. `read_correlation_samples_checked` supplies the bounded external-header
path. These APIs do not open a shared pool: callers own admission and the returned
model's memory lifetime. Convenience APIs use a 1 GiB allowance.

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

Complete shared admission remains unfinished. Upstream producer/custom-matrix
metadata preparation, initial catalog/configuration reads and retained request
memory still need their remaining claims and guards. This input plan covers
correlation residualization preparation, not every earlier read in the command.
See the [remaining roadmap](improvement-roadmap.md).
