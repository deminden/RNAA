# Native quantification storage

New native quantifications publish `abundance.h5`, `run_info.json` and
`rnaa_quant_manifest.json` in a sealed generation. They do not retain an
`abundance.tsv`. Normalization and DE read the HDF5 values directly, including
the original TPM values; they never reconstruct TPM from counts or effective
lengths. Technical runs use the same pooling, scaling, offsets and rounding as
TSV inputs. Numerical engines are unchanged.

With `--unique-counts` the generation also has `unique_counts.tsv`, a small table with
one row per gene. The abundance file is the same with and without it, and requests
without the option accept counts that have it.
[Unique counts](operations.md#unique-counts-by-orientation)

Two more files hold the [bootstraps](guide.md#genes-and-isoforms), 50 by default. `bootstrap_summary.h5` has
`samples` (unsigned 32-bit `[1]`) and `mean` and `sd` (IEEE 32-bit `[n]`, compressed), in the order of `abundance.h5`. RNAA 0.13.0 wrote 64-bit numbers, which are still read.
`bootstrap_draws.h5` has every sample:

| Dataset | Type and shape | Meaning |
| --- | --- | --- |
| `rnaa_draws_schema` | unsigned 32-bit `[1]` | Value `1` |
| `n_transcripts` | unsigned 32-bit `[1]` | Transcripts of the reference |
| `transcripts` | unsigned 32-bit `[m]` | Rows of `abundance.h5` that have a count in any sample, from 0 |
| `draws` | IEEE 32-bit `[samples, m]` | Estimated counts. All other transcripts have 0 in every sample |

`quant.bootstrap_format = "kallisto"` writes `bootstraps.h5` instead, in the compressed HDF5 format of kallisto 0.52, and projects from before this setting go on with it.
`rnaa export --kallisto` makes it from the compact file, with counts of 32-bit precision. `quant.keep_bootstraps = false` leaves both out. The samples do not
depend on the number of threads. Their random numbers come from `quant.bootstrap_seed` (42) and the name of the run, so that runs are independent of each other,
and `run_info.json` has the resulting seed. The first 10 of 50 samples are those of a run with 10. Counts without bootstraps stay valid if they are asked for later.

## Format and identity

`abundance.h5` uses **RNAA quant HDF5 schema 2**, identified in the quant request
and manifest as `rnaa-quant-hdf5-v1`. This is an RNAA format, distinct from the
historical kallisto HDF5 schema. The latter lacks the TPM dataset needed to
preserve RNAA's exact import behavior.

| Dataset | Type and shape | Meaning |
| --- | --- | --- |
| `rnaa_schema` | unsigned 32-bit `[1]` | Value `2`; `1` in files of 0.13.0 and earlier, which differ only in `ids_bytes` |
| `lengths` | unsigned 32-bit `[n]` | Transcript lengths |
| `eff_lengths` | IEEE 64-bit `[n]` | Exact effective lengths |
| `est_counts` | IEEE 64-bit `[n]` | Exact fractional counts |
| `tpm` | IEEE 64-bit `[n]` | Exact quantifier TPM |
| `ids_offsets` | unsigned 64-bit `[n+1]` | UTF-8 byte boundaries, from zero to identifier byte count |
| `ids_bytes` | unsigned 8-bit `[identifier byte count]` | Concatenated transcript IDs in engine order, compressed with deflate since schema 2 |

All other datasets are little-endian, allocated, contiguous and unfiltered. Readers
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

Local, historical, and shared count reuse verify that a manifest's input
artifacts match its saved request in the order the producer recorded them.
The scientific request digest is independent of lane order and preserves
lane multiplicity. Physical input, output, and lineage checks still apply.

Reconciliation restores the selected generation's original catalog
registrations and their recorded shared ownership. Shared view publication
requires an admitted resource allowance.

## Reading and resource admission

Owned DE admits catalog inspection and then the complete abundance bundle. The
frozen request binds each source's run role, path, and checksum. Fitting acquires
the read views before importing abundance and budgets decoder memory, pooled-sample
scratch, native working memory, and publication space.

Before capacity or blob waits, all decoded plans and read views are dropped. A
bounded zero-CPU control allowance stays admitted through subsequent catalog
readmission. Fresh source, shape, and resource fingerprints must match before
fitting. Capacity and blob waits share one cumulative deadline. The worker
checks current settings and input witnesses again after waits.

The native reader opens a verified file descriptor and checks its identity
during HDF5 reads. The TSV reader authenticates the byte stream consumed by
the parser. Reader metadata has an 8 MiB cumulative parse budget, a 2 MiB cache
and a 64 KiB maximum individual read. Numeric rows use windows of at most
1,024 transcripts, and individual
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
retain run/generation provenance and source/output hashes. Export reserves memory
and disk for the text projection, including decimal expansion. Publication requires
a complete export. `all` selects analysis tables.
Current cohort/model validation flags apply to analysis exports and are rejected
with `transcripts`; transcript export attests the selected sealed results.

Transcript export and current native analysis use verified HDF5 count
generations. Re-quantify TSV-era native results for the current RNAA release.
Explicitly declared external abundances use their declared TSV as scientific
input for analysis.

DE results, size factors, expression/adjusted matrices and dense correlations use
[canonical HDF5](analysis-storage.md), with TSV/CSV generated during export.
Cross-project analysis reuse and immutable shared numerical views are implemented.
Retained TSV-era abundances are not converted; re-quantify them. Complete
source-independent authority and original pruning remain in the
[full roadmap](../ROADMAP.md).

The [native input record](../validation/retained-views/abundance-input-qualification.json)
covers 15 fresh optimized normalizations/DE calculations per macOS/Linux ARM64
platform on independently executed authentic published-0.3.1 projects. Original,
local and shared cases match scientific keys and numerical HDF bytes across all
three import modes, a DE contrast and fractional-input pooling. Original scientific
records, run rows, quant heads, 91 payloads and seals remain intact per project;
repeat reuse and strict current count export pass. This small-cohort evidence does
not establish large-cohort combined memory or complete roadmap acceptance.
