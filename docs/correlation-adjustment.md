# Correlation adjustment

## Nuisance model

Before correlating, `rnaa corr` removes the effects of a nuisance model from
every gene by ordinary least-squares residualisation. The model is its own
setting, `corr.model` (CLI `--model`), independent of the DE design
`deseq2.design`:

| Setting | Default | Effect |
| --- | --- | --- |
| `corr.adjust` | `residualize` | `none` correlates the matrix without adjustment |
| `corr.model` | `~ batch + condition` | terms whose effects are removed |

The default removes the condition effect as well as batch, so genes that merely
differ in mean between groups do not appear co-expressed. To study co-expression
that includes the condition effect, set `corr.model = "~ batch"` (or
`--adjust none`). Every `rnaa corr` run logs which model it removes, and the
correlation manifest records it under `model`.

## Admission

Fresh CLI correlation adjustment has two independent shared resource claims:

- `corr.adjust-inspect`: one CPU, a 64 MiB baseline plus native index memory, and the frozen-request reload allowance
  before loading the model, inspecting the matrix and measuring model encoding.
- `corr.adjust`: one CPU, estimated working memory and future bytes for both
  `adjusted_matrix.h5` and, when residualizing, `model_design.json`. Its memory
  claim also includes the frozen-request reload allowance.

Inspection retains scalar dimensions, byte counts, source digests and a model
encoding digest. It does not decode the sample sheet or rebuild the model. The
scientifically prepared request is loaded from private owned work only after
admission and released before the inspection claim ends. Execution reloads it
after its own claim is granted. Earlier [request preparation](correlation-model-preparation.md)
has separate shared claims; upstream metadata preparation is still outside this
coverage. These claims do not establish resource coverage for the whole command.
Its [formula expansion guard](correlation-model-preparation.md) now checks native
term/column growth before construction. Residualization input decoding now enforces
measured shapes and digests; upstream metadata and startup admission remain open.

The inspection claim and decoded model end before execution waits. All execution dimensions are
admitted together. Its estimate includes a 64 MiB base, identifier/container and
CSV record/header allowances, sample buffers, sample-by-coefficient and
coefficient-by-coefficient numerical workspace, and a conservative allowance based
on the encoded model size. It excludes a full gene-by-sample numerical allocation:
adjustment processes one row at a time and decomposes the frozen design once.
Identifiers remain proportional to gene count. The CLI drops the returned ID
collections before releasing the execution claim and before another phase waits.

The matrix output estimate allows worst-case floating-point formatting, quoted
identifiers and delimiters. The model allowance is its exact pretty-JSON encoded
size, measured without constructing an encoded string or cloning the model.
Separate per-file caps sum to the reserved disk promise. Both output writers check
cancellation at bounded byte intervals. Generous estimates can reject work whose
actual output would fit. These are cooperative estimates, not OS memory limits;
larger-cohort RSS and combined-workflow qualification remain necessary.

After waiting, execution verifies the frozen model/schema encoding and metadata
witness. For unfiltered requests, inspection also requires the matrix witness
from the captured scientific request, preventing a changed source from becoming
a newly admitted input. Filtered selection has its own consumed-source proof.
The matrix reader enforces admitted decoded record/ID/dimension bounds
before delivering bytes to the allocating CSV parser. Sample identities/order,
finite values, unique IDs and the numerical design rank are checked. Consumed
matrix bytes must match the source digest; source witnesses are checked again
before output publication. Changed inputs cannot become committed results.

Each output uses a fresh staging inode, an enforced byte cap and atomic replacement.
The CLI writes into an unpublished generation and publishes the complete output
set through the generation protocol. Direct library callers must likewise use an
unpublished output area if they require atomicity across both files; per-file
replacement alone is not a two-file transaction. Cancellation and failure before
the CLI generation commit preserve the previously committed generation.

`AdjustmentPlan`, `preflight_adjustment_checked` and
`adjust_matrix_with_plan_checked` expose this path to library schedulers. The older
`adjust_matrix_streaming` convenience adapter uses the same numerical/output
implementation, but constructs its model itself. Its caller must budget that
preparation separately, and its legacy `AdjustmentEstimate.output_bytes` caps only
the matrix. The `Residualizer` convenience API uses that same HDF5 output path and accepts
native HDF5 or explicitly supplied TSV inputs; its caller manages resource admission.

The CLI writes `adjusted_matrix.h5`. HDF5 inputs over 16 MiB have a complete
private-copy disk reservation in inspection and execution. Binary chunk/index/label
growth is planned before output creation. DE output-contract 2 and correlation
output-contract 1 invalidate earlier current formats without rewriting history.

Tests compare the HDF5 text projection and model JSON bytes against the earlier dense implementation,
exercise changed matrix/metadata/model/schema, numerical rank and sample order,
output caps, long-record cancellation and staging cleanup. CLI tests cover both
inspection and execution waits, cancellation, disk refusal and reservation release.
Native SVD and individual projections still have coarser cancellation boundaries.
Numerical engines and the adjustment algorithm are unchanged.
