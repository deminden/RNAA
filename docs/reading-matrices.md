# Reading RNAA matrices in Python and R

Counts, normalised expression, adjusted matrices and dense correlations are
stored as native RNAA HDF5 files. `rnaa export` writes them as TSV/CSV, and
sample matrices also as AnnData with `--format h5ad` (see
[export.md](export.md)); to read the HDF5 files directly, use the snippets in
[`snippets/`](snippets/).

## Layout

| Dataset | Type | Meaning |
|---|---|---|
| `dimensions` | 2 x uint64 | rows (genes), columns (samples, or genes for dense correlations) |
| `values` | uint32 (counts) or float64 | all cells, row-major: cell (r, c) is `values[r * columns + c]` |
| `rows_offsets`, `rows_bytes` | uint64, uint8 | row labels: label i is UTF-8 `rows_bytes[offsets[i]:offsets[i+1]]` |
| `columns_offsets`, `columns_bytes` | uint64, uint8 | column labels, same encoding |
| `annotations` | uint32 | 1 when gene symbols and biotypes are present |
| `symbols_*`, `biotypes_*` | as labels | per-row gene symbol and biotype (empty when unknown) |
| `kind` | uint32 | 1 counts, 2 expression, 3 dense correlation |
| `rnaa_matrix_schema` | uint32 | layout revision |

Values are stored flat in 8,192-cell chunks so that a very wide row never
forces a large read; the snippets reshape them.

## Python (h5py, pandas)

```python
from read_rnaa_matrix import read_rnaa_matrix   # docs/snippets/read_rnaa_matrix.py

vst = read_rnaa_matrix("vst.h5")   # genes x samples DataFrame
# With annotations, the first two columns are `symbol` and `biotype`.
```

## R (hdf5r)

```r
source("docs/snippets/read_rnaa_matrix.R")

vst <- read_rnaa_matrix("vst.h5")   # genes x samples matrix
attr(vst, "symbol")                 # gene symbols, when annotated
```

`hdf5r` returns uint32 counts as R integers; counts above 2^31 - 1 would need
`bit64`.

## Checking the snippets

`python3 scripts/check_reader_snippets.py` writes a small counts and expression
matrix with `cargo run -p rnaa-formats --example sample_matrix` and reads both
with each snippet. A snippet whose interpreter or library is missing is
reported as skipped. CI runs it on Linux with h5py and pandas installed.
