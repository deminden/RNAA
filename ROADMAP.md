# RNAA roadmap

## 0.4.0 evidence

These results compare the recorded builds on the same Apple M5 and test
inputs. See the [benchmark guide](bench/README.md) and
[work-package results](review/reports/SUMMARY.md) for the commands and limits.

| Measure | Baseline | 0.4 evidence |
| --- | ---: | ---: |
| Quantification, six synthetic libraries | 12.35 s | 1.02 s |
| Quantification, eight public yeast libraries | 7,201 samples/hour | 7,750 samples/hour |
| Differential expression on the small synthetic cohort | 0.61 s | 0.29 s |
| Pearson top-k, 20,000 genes and 500 samples | 4.63 s | 3.59 s |
| FASTQ decode passes per file in the counter gate | 2 | 1 |
| FASTQ SHA-256 bytes per input byte in the counter gate | 19 | 1 |
| Private HDF5 input copy bytes | 0.49–1.21 MB | 0 |

The independent R references cover airway, GTEx, yeast, and synthetic
model and correlation cases. The database-free analysis crate exposes the
numerical kernels. The local tiny workflow reproduces 45 exact table
digests. [Scientific validation](validation/scientific/README.md)

## Remaining work

- Reduce workspace source size materially from the original hardening
  baseline while preserving tests and numerical results.
- Reduce extra reads for fresh files on coarse-timestamp filesystems.
  Concatenated gzip reference indexing on one CPU still needs the
  upstream streaming API.
- Extend qualification to larger combined workflows and contention cases.
  Keep the reference concordance and resource limits tied to measured inputs.

The [release gates](docs/releasing.md) apply to the exact commit being
published. The [remaining work inventory](docs/improvement-roadmap.md)
tracks development beyond the release gates.
