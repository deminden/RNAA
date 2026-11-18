# Phase 6 — Docs and process

| Item | Status |
|---|---|
| Two-page README, `ROADMAP.md`, ADRs, `docs/glossary.md`, `CONTRIBUTING.md` | done (`356a24a`) |
| Network filesystems detected at `init` and in `doctor` | done (`762df0b`) |
| Resource-estimate calibration | partly: correlation and module stages (below). DE, quantification, preprocessing and export estimates are not calibrated yet |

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
