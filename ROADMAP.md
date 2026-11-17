# Roadmap

Goals are stated as numbers measured by `bench/run.py` on the recorded machine
(Apple M5, 10 cores, 32 GB) and by the validation suite. A change should move
one of these numbers or remove code; storage features are frozen unless a goal
needs them.

## Speed

| Measure | 0.3.1 (Nov 2026) | Target |
| --- | ---: | ---: |
| `quant-only`, `micro` dataset: samples per hour | see `bench/baselines` | limited by pseudoalignment, not overhead |
| FASTQ bytes hashed per input byte | 19 | ≤ 1 (downloaded) / ≤ 2 (registered from disk) |
| index digests per quantification process | 15 per sample | 1 (0 with a warm persistent cache) |
| FASTQ decode passes per file | 2 | 1 |
| private copy bytes per HDF5 byte read | 1.07 | 0 |
| cancellation probes reaching the catalog | per row | ≤ 20 per second |
| `de`, 200 samples × 200,000 transcripts | to measure | import parallel across samples, fit across threads |
| `corr-topk`, 20,000 genes × 500 samples | to measure | each pair computed once, tiles parallel |

## Science

- Reference concordance on real data, including a design with ten or more
  replicates per group (DESeq2 outlier replacement), with maximum differences
  and the number of genes whose significance call differs.
- rlog validated against R, or removed.
- Edge p-values and FDR for Pearson and Spearman with the correct residual
  degrees of freedom.
- Module detection with a resolution parameter and planted-partition
  validation; over-representation as the primary enrichment table.
- Library-type inference and cohort QC (outliers, sex check, batch structure)
  as reports and warnings.

## Structure

- No production function longer than about 120 lines; no
  `too_many_arguments` allowances; one stage lifecycle runner.
- Analysis code in a crate that builds and tests without a database.
- One integration-test binary per crate; no sleeps in tests.
- 0.4 reads only what 0.3.1 and later wrote (see the legacy inventory).

Progress is reported per work package in `review/reports/`; decisions are
recorded as ADRs in `docs/adr/`.
