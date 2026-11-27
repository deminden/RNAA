# Remaining improvement work

The RNAA 0.4.0 release checks qualify a specific commit. The
[hardening plan](../review/RNAA_hardening_prompt_2026-11-17.md) and
[work-package results](../review/reports/SUMMARY.md) track the broader work.

| Work | Next evidence |
| --- | --- |
| Material source reduction | Compare Rust source and test lines with `eefa547` while keeping scientific replay and ownership tests green. |
| Fresh-file verification | Measure whole-file reads on recently written inputs on coarse-timestamp filesystems. Keep same-length mutation and replacement checks. |
| Single-CPU concatenated gzip references | Use a published upstream streaming API, then measure decoded scratch bytes and compare the five published reference digests. |
| Larger workflow qualification | Exercise combined ingest, reference, DE, correlation and export on larger cohorts with independent scientific and resource evidence. |
| Shared storage scope | Qualify larger catalogs, maintenance contention and physical power-loss recovery. Source-independent ownership and original-payload pruning remain separate scope. |

See the [benchmark guide](../bench/README.md) for reproducible comparisons,
[scientific validation](../validation/scientific/README.md) for oracle scope,
and the [release guide](releasing.md) for the publication gates.
