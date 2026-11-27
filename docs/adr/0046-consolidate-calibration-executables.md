# ADR 0046 — Consolidate calibration executables

Build `rnaa-bench` to run the remaining archive, index-sharing, and matrix
reader probes. Each performance trial still runs in a fresh process.
Consolidation removes four separate Rust example targets and their build
artifacts.

| Retired Cargo target | Replacement |
| --- | --- |
| `rnaa-ingest --example extract_archive` | `rnaa-bench archive extract XSRA ARCHIVE PROJECT LAYOUT` and `rnaa-bench archive observe PROJECT` |
| `rnaa-ingest --example quant_index_scale` | `rnaa-bench quant-index build DIR TRANSCRIPTS LENGTH` and `rnaa-bench quant-index measure DIR WORKERS MODE` |
| `rnaa-formats --example sample_matrix` and `--example to_h5ad` | `rnaa-bench reader-fixture DIRECTORY` |

The Python calibration and reader checks invoke the new entry points.
Historical qualification records retain the executable and source identities
used when they were recorded.
