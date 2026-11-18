# Phase 6 — Docs and process

| Item | Status |
|---|---|
| Two-page README, `ROADMAP.md`, ADRs, `docs/glossary.md`, `CONTRIBUTING.md` | done (`356a24a`) |
| Network filesystems detected at `init` and in `doctor` | done (`762df0b`) |
| Resource-estimate calibration | partly: correlation, module and reference-build stages (below). DE, quantification, preprocessing and export estimates are not calibrated yet |

## Memory calibration

`bench/calibrate.py` runs the release scale probes
(`crates/rnaa-stages/examples/correlation_scale.rs`, `module_scale.rs`) on
synthetic matrices, reads the admitted working estimate each run recorded,
adds what the stage adds when it reserves (a fixed 64 MiB for correlation, see
`crates/rnaa/src/analysis/corr_execution.rs`), and checks against the process
peak resident set size:

    measured peak  <=  admitted memory  <=  8 x measured peak

The peak includes the process baseline (about 10 MiB), so the lower bound is
conservative. Results on the development Mac (Apple M5), saved in
`bench/baselines/2026-11-18-memory-calibration.json`:

| probe | method | genes x samples | admitted | peak | ratio |
|---|---|---|---:|---:|---:|
| correlation top-k | Pearson | 2,000 x 50 | 110.3 MiB | 51.6 MiB | 2.14 |
| correlation top-k | Pearson | 8,000 x 100 | 137.5 MiB | 69.3 MiB | 1.98 |
| correlation top-k | Pearson | 20,000 x 500 | 434.0 MiB | 221.4 MiB | 1.96 |
| correlation top-k | Spearman | 8,000 x 100 | 137.5 MiB | 69.2 MiB | 1.99 |
| correlation top-k | bicor | 8,000 x 100 | 97.5 MiB | 28.9 MiB | 3.37 |
| correlation top-k | Kendall | 1,500 x 30 | 68.0 MiB | 10.4 MiB | 6.51 |
| modules | Spearman | 2,000 x 30 | 76.1 MiB | 13.1 MiB | 5.82 |
| modules | Spearman | 8,000 x 50 | 118.8 MiB | 32.5 MiB | 3.66 |

One formula was wrong and is fixed: the edge-statistics term counted three
2^20-entry arrays (24 MiB) but the finishing pass holds five at its peak (the
shared atomic bins, their loaded copy, `above`, `largest`, `floor`: 40 MiB).
Before the fix, the working estimate alone (without the 64 MiB allowance) was
below the measured peak for Pearson and Spearman at 2,000 and 8,000 genes;
with the allowance, admission was never exceeded. The large ratios for small
inputs come from the fixed allowance; at realistic sizes the correlation
estimate is about twice the peak.

Not done: probes for the DE, quantification, preprocessing and export phases,
and replacing over-generous terms with simpler bounds. Add a probe per phase
following `correlation_scale` and a row in `bench/calibrate.py`.

## Reference builds

`python3 bench/calibrate.py --refs` runs `rnaa refs prepare` on the benchmark
transcriptomes and on two generated stress cases (`branchy`: transcripts built
from a shared pool of short exons, so most k-mers sit near a junction; `tiny`:
1.5 million 40 bp transcripts), at 1 and 8 index threads, and compares the
build reservation with the process peak. Results in
`bench/baselines/2026-11-18-reference-calibration.json`.

The previous formula reserved far more than any build used, enough to make
ordinary transcriptomes inadmissible: for the 93 MB `matrix` transcriptome it
asked for 54.3 GB of memory and 29.6 GB of index disk, against a 2.4 GB peak and
a 67 MB index (`rnaa-bench setup` failed at the default 16 GB pool). The memory
terms charged 512 + 2k bytes per unique k-mer and 64 per position. A fit over
the five transcriptomes gives about 11 bytes per unique k-mer, 14 per position,
470 per transcript and 4 per decoded byte, plus roughly 16 MiB and half a byte
per position for each extra thread. The reservation is now twice each term plus
64 MiB:

| transcriptome | threads | old reservation | new reservation | peak | new / peak |
|---|---|---:|---:|---:|---:|
| micro | 1 | 2.23 GiB | 417 MiB | 114 MiB | 3.66 |
| matrix-ci | 1 | 2.15 GiB | 387 MiB | 111 MiB | 3.50 |
| matrix | 1 | 50.5 GiB | 6.08 GiB | 2.22 GiB | 2.74 |
| branchy | 1 | 20.9 GiB | 4.51 GiB | 1.74 GiB | 2.59 |
| tiny | 1 | 10.9 GiB | 3.15 GiB | 1.29 GiB | 2.45 |
| matrix | 8 | 50.6 GiB | 6.46 GiB | 2.39 GiB | 2.71 |
| branchy | 8 | 20.9 GiB | 4.91 GiB | 1.88 GiB | 2.62 |
| tiny | 8 | 10.9 GiB | 3.31 GiB | 1.35 GiB | 2.45 |

The index allowance became 64 MiB + 48 per unique k-mer + 4 per position + 256
per transcript (+ names): 4.9x the largest observed index per unique k-mer
(`branchy`) and 6.7x for `tiny`; `validate_outputs` still fails a build whose
index exceeds it.

Caveat: these are synthetic transcriptomes. A real Ensembl human cDNA build was
not measured here; it should be added to the probe before a release.

## DE stage (observation)

On `matrix-ci` (12 samples, 8,000 transcripts) the DE fit reserves 382 MB
against a 42 MB process peak (9x), dominated by the fixed 128 MiB term and the
`transcripts x samples x 128` import allowance. It was not changed yet.
With the reference fix the `matrix` dataset (200 samples, 200,000
transcripts) now sets up, but its DE stage is not admissible on the 32 GB
development Mac: it plans 36.3 GB of memory (refused by the default pool), and
with a 400 GB declared pool it timed out waiting for converted-input capacity
with 45 GB of free disk. Its peak could therefore not be measured; the DE
memory and disk formulas (`crates/rnaa/src/analysis/de_resources.rs`:
`bytes x 8`, `transcripts x samples x 128`, `genes x samples x 384` memory and
`genes x samples x 384 x 6` output) need the same probe-and-fit treatment on a
machine where the current estimate fits, or on intermediate sizes.
