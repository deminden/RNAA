# Correlation scale evidence

[The current release-profile record](release-profile.json) measures the unreleased
source on macOS ARM64 and Ubuntu ARM64. It includes 12 fresh-process synthetic
runs: Pearson/Spearman top-k at 5,000 and 20,000 genes, and module analysis at
5,000 and 10,000 genes. Every case uses 64 samples, 128-row tiles and two threads.
Top-k retains 20 neighbours per row; module reports contain 20 genes, with full
membership/PCA/ranking and 100-permutation enrichment retained independently.

| Platform | Workflow | Genes | Workflow time (s) | Process peak RSS (MiB) |
| --- | --- | ---: | ---: | ---: |
| macOS ARM64 | Pearson top-k | 20,000 | 3.132 | 29.45 |
| macOS ARM64 | Spearman top-k | 20,000 | 3.129 | 29.48 |
| Ubuntu ARM64 | Pearson top-k | 20,000 | 3.491 | 24.50 |
| Ubuntu ARM64 | Spearman top-k | 20,000 | 3.514 | 24.50 |
| macOS ARM64 | Module workflow | 10,000 | 2.112 | 33.89 |
| Ubuntu ARM64 | Module workflow | 10,000 | 2.087 | 22.17 |

RSS includes process startup and input generation; workflow time starts after
input generation. Cases ran sequentially, macOS then its Linux VM on the same
physical host, after compilation and verification finished. Each case was measured
once. These times are observations, not a throughput guarantee or a comparison of
independent machines. The record includes compiler/build/profile information,
repository-relative compiler-input hashes, binary hashes, OS time output and every
smaller case. Absolute executable paths in time output are replaced with names.

All cases passed the ceilings declared before measurement: 256 MiB for networks
and 512 MiB for modules. RSS also stayed below the corresponding cooperative
memory allowance: network working estimate plus 64 MiB, and the module estimate
which already includes that baseline. All top-k cases retained at most 2,560 edges
and 16,384 block entries at once, with zero dense output-stripe entries. One dense
20,000-by-20,000 f64 matrix alone would require 3,200,000,000 bytes.

Each module case forms one full component. Its peak tile has at most 16,384
entries, with at most 20 retained neighbours per gene. The 10,000-gene case writes
1,059,523 bytes, while its preflight disk allowance is 39,641,355,536 bytes. The
allowance covers the worst number of modules, each ranking every eligible gene;
that output can be quadratic. A small observed one-component output does not
establish that the whole CLI's disk reservation fits the Linux guest. Staged
admission using a known module count could reduce unnecessary disk promises while
preserving full rankings; this probe does not implement or qualify that change.

These measurements establish a large synthetic top-k process-memory gate for
these two methods and profiles. They do not qualify the whole CLI, native model
preparation, combined resource contention, other correlation methods at this scale,
real biological cohorts, cold caches or unrestricted operating-system support.
Numerical correctness remains gated by the
[independent scientific references](../scientific/README.md); shared admission and
publication have separate integration tests. See the
[resource contract](../../docs/correlation-resources.md).

Reproduce from repository root:

```sh
cargo build --release --locked --all-features -p rnaa-stages --example correlation_scale --example module_scale -j 1
python3 scripts/benchmark_correlation.py --binary target/release/examples/correlation_scale --genes 5000 20000 --samples 64 --k 20 --block-rows 128 --threads 2 --method pearson --report target/scale-pearson.json
python3 scripts/benchmark_correlation.py --binary target/release/examples/correlation_scale --genes 5000 20000 --samples 64 --k 20 --block-rows 128 --threads 2 --method spearman --report target/scale-spearman.json
python3 scripts/benchmark_correlation.py --binary target/release/examples/module_scale --genes 5000 10000 --samples 64 --k 20 --block-rows 128 --threads 2 --method spearman --report target/scale-modules.json
```

The superseded network/module development-profile records remain in Git history.
The separate [selection experiment](2026-10-31-selection.json) is retained because
it measures another phase: a 50,000-gene, 500-sample matrix selecting 1,000 genes.
Its macOS ARM64 debug processes observed 222,838,784 bytes peak RSS for the former
full-matrix selection and 10,256,384 bytes for streaming selection, with matching
output checksums. That historical local comparison excludes downstream analysis
and does not establish current release-profile or whole-pipeline memory limits.
