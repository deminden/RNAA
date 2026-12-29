# Native analysis storage

New normalization/DE generations persist size factors as `size_factors.h5` and
one `de_<contrast>.h5` per contrast. Result annotations live in that same file.
These numerical tables no longer have permanent plain/annotated TSV copies.
Raw counts (`gene_counts.h5`), normalized counts (`gene_norm_counts.h5`),
VST transforms (`vst.h5`), adjusted matrices
(`adjusted_matrix.h5`) and dense correlations (`corr_dense.h5`) also use native
HDF5. Gene selection writes a private `selected_matrix.h5` when a subset is needed.
The normal CLI reads those files directly through model preparation, selection,
adjustment, network computation and module analysis. Sparse edges use HDF5,
and module reports use TSV. Complete normalization/DE/correlation results can
be [reused across projects](shared-results.md) as verified independent local copies.
Fresh numerical outputs also use verified immutable shared views.
Retained TSV-era numerical outputs are no longer converted or read: re-run the
stage, or export with 0.3.1 first. Complete source-independent cache authority and
original pruning remain in the [roadmap](../ROADMAP.md).

## Numerical table schema 1

This is a narrow RNAA columnar contract, not a general expression-matrix schema:

- `rnaa_table_schema`: one unsigned little-endian u32, value 1.
- `kind`: one u32, 1 for DE results or 2 for size factors.
- `annotations`: one u32, 0 or 1; only DE results may have annotations.
- `ids_offsets`: u64 row boundaries, starting at zero; `ids_bytes`: UTF-8 row IDs.
- Result columns: `baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj`.
  Size factors have one `size_factor` column.
- Each numeric column is an f64 array with a matching `<column>_valid` u8 array.
  All columns have exactly one element per row. Validity 1 preserves the engine's
  exact f64 bits, including signed zero and any supplied nonfinite result value.
  Validity 0 means missing and requires a stored positive zero. `baseMean` and
  size factors are required; size factors must be positive and finite.
- Annotated results add `symbols_offsets/bytes` and `biotypes_offsets/bytes` with
  one UTF-8 string per row. Empty strings and empty annotation byte arrays are
  legal. IDs remain nonempty and unique at creation.

- Results may add one dataset `estimability` with the UTF-8 bytes `direct` or `indirect` for the whole table. Files from before 0.13 do not have it.
- `isoforms_<contrast>.h5` has kind 3: transcripts in rows, the DE columns, `overdispersion`, `usageLog2FoldChange`, `usagePvalue`, `usagePadj`,
  `geneUsagePadj`, with `deseq2 --stagewise` also `stagewisePadj` and `usageStagewisePadj`, and the gene of each transcript. `isoform_counts.h5` is a matrix of the estimated counts of the tested transcripts, before the division by the overdispersion.

Every dataset is one-dimensional, contiguous and unfiltered. Files contain
scientific values and labels, without execution timestamps, calls or local paths.
The writer buffers these few numerical output columns in binary, borrowing the
engine's result rows and annotation strings. It does not allocate decimal tables
or another expression matrix. Encoding and output have cancellation checkpoints;
output is capped at encoded payload plus a fixed metadata allowance. Existing
conservative DE fitting/output reservations cover this table encoding. This is
not a new hard limit on the numerical engine's memory use.

## Matrix schema 1

- `rnaa_matrix_schema`: u32 `[1]`, value 1; `kind`: u32 `[1]`, values 1
  (raw u32 counts), 2 (finite f64 expression) or 3 (f64 dense correlation).
- `dimensions`: u64 `[rows, columns]`; both dimensions are positive. Dense
  correlation requires square dimensions and identical gene axes in order.
- `values`: flat row-major cells, little endian, unfiltered chunks of 8,192
  cells with an extensible-array index. Counts preserve every u32 integer;
  expression preserves exact f64 bits. Dense correlation preserves undefined
  IEEE values; its text projection writes `NaN` for undefined correlations.
- `rows_offsets/bytes`, `columns_offsets/bytes`: contiguous u64 boundaries and
  UTF-8 bytes. `annotations` is u32 `[1]`, 0 or 1. Native DE matrices include
  `symbols_offsets/bytes` and `biotypes_offsets/bytes` within the same file.

The writer borrows engine buffers or streams adjusted rows/correlation stripes.
It buffers one numerical chunk and commits labels only after the exact cell count
has been written. Short row/label operations share byte/operation cancellation
checkpoints, while flushes, final commit and publication retain unconditional
checks. This avoids a database ownership query for every small field. A shape/label plan bounds future numerical chunks, index growth
and final label publication before creation and before each append. This removes
the decimal expansion term from adjusted/dense output admission. It does not
remove dense correlation's quadratic storage requirement.

Before parsing, consumers authenticate the complete consumed input into an owned
memory copy (at most 16 MiB) or an anonymous temporary file. Larger CLI phases
reserve that complete disk copy and metadata/index memory before inspection;
physical-size witnesses are enforced after waits. Inspection scans string
boundaries in bounded windows, and dense axis comparison also uses fixed windows.
Numerical reads never exceed 8,192 cells; raw and long-string reads never exceed
64 KiB. The source validates pinned native chunk-index geometry/counters before
dependency allocation. Metadata uses a 2 MiB cache and a cumulative budget of
8 MiB plus file bytes / 512 for matrix indices. The resulting estimates still
need larger-cohort, combined-workflow and platform qualification.

## Export and compatibility

`rnaa export --what de --format tsv` (or `csv`) projects both `de_<contrast>` and
`de_<contrast>_annotated` text tables. An `all` export also projects
`size_factors`, with its original `sample`/`size_factor` header. Missing results
remain empty fields. Each export-manifest entry binds its output to the sealed
HDF5 source checksum; both result projections refer to that same source.
Count/normalized/VST exports also produce plain and annotated text projections;
adjusted and dense matrices project their original table names and column order.
Survey consumes the exported text and retains the existing column meanings.

Before random-access parsing, export authenticates the complete consumed input
stream into an anonymous private file. Admission includes that copy's disk space,
parser memory and each text projection's output cap. Readers validate schema,
kind, types, ranks, equal column lengths, physical storage and string endpoints
before decoding rows. Numerical reads use 1,024-row windows; long labels use
64 KiB byte windows. The metadata parser has an 8 MiB cumulative budget and a
2 MiB cache. These bounds do not qualify arbitrary large histories or cohorts.

DE output contract revision 2 and correlation output contract revision 1
changed the scientific request identity. Rerun normalization or DE and then
correlation after upgrading a project with TSV-era numerical outputs. To
export those original results, use the RNAA release that produced them.
