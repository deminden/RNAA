# Native analysis storage

New normalization/DE generations persist size factors as `size_factors.h5` and
one `de_<contrast>.h5` per contrast. Result annotations live in that same file.
These numerical tables no longer have permanent plain/annotated TSV copies.
Expression matrices (`gene_counts`, `gene_norm_counts`, `vst`), adjusted matrices
and dense correlation outputs still use their existing TSV contracts. Converting
those large matrices remains part of the [roadmap](improvement-roadmap.md).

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

Every dataset is one-dimensional, contiguous and unfiltered. Files contain
scientific values and labels, without execution timestamps, calls or local paths.
The writer buffers these few numerical output columns in binary, borrowing the
engine's result rows and annotation strings. It does not allocate decimal tables
or another expression matrix. Encoding and output have cancellation checkpoints;
output is capped at encoded payload plus a fixed metadata allowance. Existing
conservative DE fitting/output reservations cover this table encoding. This is
not a new hard limit on the numerical engine's memory use.

## Export and compatibility

`rnaa export --what de --format tsv` (or `csv`) projects both `de_<contrast>` and
`de_<contrast>_annotated` text tables. An `all` export also projects
`size_factors`, with its original `sample`/`size_factor` header. Missing results
remain empty fields. Each export-manifest entry binds its output to the sealed
HDF5 source checksum; both result projections refer to that same source.
Survey consumes the exported text and retains the existing column meanings.

Before random-access parsing, export authenticates the complete consumed input
stream into an anonymous private file. Admission includes that copy's disk space,
parser memory and each text projection's output cap. Readers validate schema,
kind, types, ranks, equal column lengths, physical storage and string endpoints
before decoding rows. Numerical reads use 1,024-row windows; long labels use
64 KiB byte windows. The metadata parser has an 8 MiB cumulative budget and a
2 MiB cache. These bounds do not qualify arbitrary large histories or cohorts.

DE output-contract revision 1 changes the scientific request identity once.
Current producer checks require it; rerun normalization/DE and then correlation
after upgrading. Retained descriptors remain readable without rewriting them,
and frozen export of sealed historical TSV tables stays supported. Old projects
are not converted in place. Numerical engines, fitting algorithms, contrast
policies and explicit external TSV inputs are unchanged.
