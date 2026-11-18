# Phase 6 — Docs and process

| Item | Status |
|---|---|
| Two-page README, `ROADMAP.md`, ADRs, `docs/glossary.md`, `CONTRIBUTING.md` | done (`356a24a`) |
| Network filesystems detected at `init` and in `doctor` | done (`762df0b`) |
| Resource-estimate calibration | correlation, modules, reference builds, DE, quantification and preprocessing (below). Export is not calibrated yet |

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

## DE stage

`python3 bench/calibrate.py --de` runs the `de` benchmark scenario on four
synthetic cohorts (two new intermediate datasets, `matrix-48` and `matrix-96`,
were added to `bench/run.py`) and compares the admitted memory recorded in the
catalog with the `rnaa deseq2` process peak.

The old model (`native-de-import-fit-publication-v3`) charged eight bytes per
byte of all inputs together, 128 per transcript-sample and 384 per
mapping-row-sample, and sized outputs for 384-character decimal text although
DE now writes native HDF5. It reserved 9 to 29 times the peak, and the
200-sample `matrix` cohort (36 GB planned memory, over 90 GB planned disk) could not
be admitted on the 32 GB development Mac at all. Measured, the peak is about
40 MiB plus 26 bytes per transcript-sample. The v4 model charges 64 MiB, eight
times the largest single input (inputs are decoded one sample at a time), 128
bytes per transcript, 32 per transcript-sample, 64 per mapping-row-sample and
1,024 per mapping row; output disk follows the native HDF5 layout (counts as
u32, two f64 matrices and one table per contrast, with chunk metadata and three
label copies).

| cohort | samples x transcripts | old reserved | new reserved | peak | new / peak | output: old / new / written |
|---|---|---:|---:|---:|---:|---|
| matrix-ci | 12 x 8,000 | 364 MiB | 229 MiB | 40 MiB | 5.66 | 334 MiB / 39 MiB / 1.1 MiB |
| matrix-48 | 48 x 50,000 | 2.38 GiB | 568 MiB | 131 MiB | 4.35 | 7.1 GiB / 153 MiB / 15 MiB |
| matrix-96 | 96 x 100,000 | 8.46 GiB | 1.35 GiB | 298 MiB | 4.63 | 27.9 GiB / 379 MiB / 53 MiB |
| matrix | 200 x 200,000 | 33.8 GiB (not admissible) | 4.38 GiB | 1.11 GiB | 3.93 | over 85 GiB (computed) / 1.12 GiB / 205 MiB |

The 200-sample cohort now runs in the default pool (15 s). Not covered:
technical-replicate pooling (its separate scratch term is unchanged), legacy
TSV abundance inputs, and many contrasts.

## Quantification and preprocessing

`bench/calibrate.py --quant` runs `rnaa quant` with one worker on micro (6
samples, about 84 MiB of normalised FASTQ each), micro-ci and a new
`reads-large` dataset (2 samples x 2 million fragments, 849 MiB each), at one
and eight threads, with and without fasterp preprocessing. Results:
`bench/baselines/2026-11-18-quant-calibration.json`.

Quantification (one run's mapping/EM reservation plus the shared index,
against the command's peak) was already within bounds: 2.2-2.5x at one thread,
5.1-6.5x at eight. Its per-thread term is generous but under the 8x limit, so
it is unchanged.

Preprocessing was not. The estimate assumed a full in-flight window
(`threads + 1` batches of 32 MiB per mate) whatever the input size, so an
84 MiB run at eight threads reserved 5.3 GiB against a 0.5-0.9 GiB peak
(6-11x). The window is now capped at the number of batches the input holds
(estimate model `fasterp-native-defaults-v2`):

| run | threads | old reserved | new reserved | peak | new / peak |
|---|---:|---:|---:|---:|---:|
| micro | 8 | 5.30 GiB | 1.27 GiB | 891 MiB | 1.46 |
| micro | 1 | 698 MiB | 698 MiB | 325 MiB | 2.15 |
| micro-ci | 8 | - | 268 MiB | 172 MiB | 1.55 |
| reads-large | 8 | 5.30 GiB | 5.30 GiB | 1.33 GiB | 4.00 |
| reads-large | 1 | 698 MiB | 698 MiB | 176 MiB | 3.96 |

The preprocessing peak is the whole command's, which also quantifies, so the
lower bound is conservative. The micro peak at eight threads varied between
487 and 909 MiB across repeats (scheduling decides how full the window gets).

