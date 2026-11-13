# Native quantification storage

New native quantifications publish `abundance.h5`, `run_info.json` and
`rnaa_quant_manifest.json` in a sealed generation. They do not retain an
`abundance.tsv`. Normalization and DE read the HDF5 values directly, including
the original TPM values; they never reconstruct TPM from counts or effective
lengths. Technical runs use the same pooling, scaling, offsets and rounding as
TSV inputs. Numerical engines are unchanged.

## Format and identity

`abundance.h5` uses **RNAA quant HDF5 schema 1**, identified in the quant request
and manifest as `rnaa-quant-hdf5-v1`. This is an RNAA format, distinct from the
historical kallisto HDF5 schema. The latter lacks the TPM dataset needed to
preserve RNAA's exact import behavior.

| Dataset | Type and shape | Meaning |
| --- | --- | --- |
| `rnaa_schema` | unsigned 32-bit `[1]` | Value `1` |
| `lengths` | unsigned 32-bit `[n]` | Transcript lengths |
| `eff_lengths` | IEEE 64-bit `[n]` | Exact effective lengths |
| `est_counts` | IEEE 64-bit `[n]` | Exact fractional counts |
| `tpm` | IEEE 64-bit `[n]` | Exact quantifier TPM |
| `ids_offsets` | unsigned 64-bit `[n+1]` | UTF-8 byte boundaries, from zero to identifier byte count |
| `ids_bytes` | unsigned 8-bit `[identifier byte count]` | Concatenated transcript IDs in engine order |

Numeric datasets are little-endian, allocated, contiguous and unfiltered. Readers
reject other ranks, types, layouts, filters and unsupported schema versions before
allocating value arrays. Each ID must be nonempty UTF-8, at most 64 KiB, without
NUL, tab or line delimiters. Offsets must be monotonic and within the ID dataset.
Import also rejects duplicate normalized IDs, invalid abundance values and
inconsistent reference transcript sets.

The file contains no call, path, timestamp or resource settings. Identical native
arrays and IDs produce identical payload bytes. Execution provenance remains in
the manifest and run statistics. `run_info.json` preserves fragment-length and
bias observations under `rnaa_quant`; absent bias arrays are represented as null,
rather than synthesized observations. These observations are not downstream
matrix inputs.

DE input-contract revision 1 keeps quantification provenance as verified use-time
evidence, separately from scientific abundance identity. A changed provenance
witness still fences a running attempt, and reuse retains the current observation.

## Reading and resource admission

Owned DE first reserves inspection memory and temporary disk. It authenticates a
private copy of the actual consumed HDF5 byte stream, inspects its transcript shape,
then drops inspection state before waiting for fitting capacity. Fitting reserves
temporary input copies, pooled-sample scratch, working memory and publication
space. Current settings and input witnesses are checked again after waits.

Random-access parsing reads an anonymous private file after its consumed-byte hash
matches the request witness. A transient source rewrite cannot influence a fit and
then pass merely by restoring the original file before a final hash check. Reader
metadata has an 8 MiB cumulative parse budget, a 2 MiB cache and a 64 KiB maximum
individual read. Numeric rows use windows of at most 1,024 transcripts; individual
ID reads are bounded by the ID limit. Writes check cancellation in bounded chunks
and enforce an output-size cap. These are cooperative allocation estimates and
format bounds, not operating-system memory quotas.

## Text export and retained projects

```sh
rnaa export --what transcripts --format tsv
rnaa export --what transcripts --format csv
```

This projects every selected sealed native quantification generation into
`exports/<export>/quant/<generation-id>/abundance.tsv` or `.csv`. Its manifests
retain run/generation provenance and source/output hashes. Export reserves memory,
private-copy disk and a decimal-expansion output allowance; failed or cancelled
exports do not publish a partial bundle. `all` continues to select analysis tables.
Current cohort/model validation flags apply to analysis exports and are rejected
with `transcripts`; transcript export attests the selected sealed results.

Existing sealed TSV generations are preserved. Frozen transcript export reads
their original TSV, and the library importer continues to support legacy TSV.
Explicit external quantification declarations still use TSV as their computational
contract, even if an optional HDF5 sidecar exists. Missing legacy TSV is never
silently reconstructed from historical kallisto HDF5.

The new quant payload contract and DE input contract invalidate earlier current
requests once. Normal native recomputation/recovery publishes a new generation;
it does not rewrite old files or claim that old results already have the new
format. Required reads must be available or recoverable before recomputation.

DE results, size factors, expression/adjusted matrices and dense correlations use
[canonical HDF5](analysis-storage.md), with TSV/CSV generated during export.
Cross-project analysis reuse and immutable shared numerical views are implemented.
`storage migrate-views` adds views to retained files without changing their format.
Retained TSV-to-HDF5 publication remains in the [full roadmap](improvement-roadmap.md);
its [conversion primitives](retained-format-conversion.md) currently produce only
private verified staging files.
