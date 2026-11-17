# Phase 2 — kernels RNAA owns, and Phase 1 results

## Measured effect of Phases 1 and 2 (micro-ci, 2 threads, 4 GiB, Apple M5)

| | eefa547 + counters | after Phase 2 |
| --- | ---: | ---: |
| `quant-only` wall time | 12.35 s | 1.02 s |
| samples per hour | 1,749 | 21,188 |
| FASTQ bytes hashed per input byte | 19.0 | 1.0 |
| index bytes hashed per index byte | 90.0 | 1.0 |
| whole-file digest passes (quant) | 682 | 178 |
| SQLite connections opened (quant) | 6,379 | 90 |
| probes reaching the catalog (quant) | 5,795 | 408 |
| `de` wall time | 0.61 s | 0.30 s |
| probes reaching the catalog (de) | 8,979 | 86 |
| full test suite | 62 min | 13 min 50 s |

Result files: `bench/baselines/2026-11-17-eefa547-metrics-micro-ci.json` and
`bench/baselines/2026-11-17-phase2-micro-ci.json`. CI counter limits were
lowered accordingly. FASTQ decode passes per file are still 2 (WP1.3 open) and
private HDF5 copies remain (WP1.5 open).

## WP2.1 Dense import

String-keyed `BTreeMap`s replaced by a transcript index fixed by the first
sample and dense per-gene arrays; each sample is accumulated in its own row
order, so every sum is formed in exactly the previous order. Count mode is an
enum parsed once. One validity predicate (`rnaa_formats::quant_h5::valid_abundance`)
serves the HDF5 writer, the importer and technical-replicate pooling. Not done:
parallel import across samples (needs `Sync` bounds through the source traits)
and in-memory pooling (pooling still writes a private TSV for multi-run samples).

## WP2.2 DESeq2 threads

Bit-identity across thread counts was established (identity fixture and a
24-sample × 10,000-gene synthetic cohort at 1 and 8 threads: all ten exported DE
tables byte-identical). The DE stage now admits and uses the scheduler's CPU
budget (`deseq2_threads = cpu_budget`, capped by the pool).

## WP2.3 Correlation tiles

Steps 1 and 2 done; step 3 (blocked GEMM with exact re-check) not done.
Bookkeeping is parallel over rows; tiles are `block_rows` rows by up to
16 × `block_rows` (≤ 4,096) columns; for dot-based methods top-k computes each
unordered pair once and offers it to both rows (heap order is total, so the
retained set is independent of offer order, and `dot(a,b) == dot(b,a)` bitwise).
Kendall and Hellinger keep the full square. Memory estimate: tile
`block × width × 16`, heaps `n × k × 32`. Tests that asserted `block_rows²`
tiles and `block_rows × k` heaps now assert the new bounds.

## WP2.4 Modules

Neighbours use the same symmetric parallel pass; connectivity is computed only
over pairs inside each module, each gene summing partners in ascending order
(the order the full square used), in parallel per gene. Module outputs are
identical (identity test). Residualisation and PCA were not changed.
