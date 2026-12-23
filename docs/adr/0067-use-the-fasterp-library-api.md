# ADR 0067 Use fasterp's library API

RNAA kept a vendored copy of fasterp 0.4.0 with its own streaming entry points,
batch window and gzip sinks. fasterp 0.4.0 also has a library API, `Run`, which
accepts readers and returns trimmed batches. RNAA now uses it from the
unmodified crates.io release, and the vendored copy is removed. RNAA can
therefore be published on crates.io.

The two engines differ in results. The vendored entry points used fasterp's
older engine, which never looked for adapters in single-end reads. `Run` uses
the engine of the fasterp command line, which follows fastp 1.4.0. On the public
yeast run SRR12999704 it finds adapters in 209,715 of 281,488 reads, 23% of all
bases. Preprocessing algorithm version 5 covers the change, so earlier
preprocessing results and their quantifications are not reused.

QC counts are reads. Earlier paired reports counted passing pairs, but counted
filtered reads twice per pair. The old engine also reported a duplication rate
of zero without evaluating it, so `max_duplication_rate` never rejected a run.
RNAA now evaluates duplication when that limit is set.

`Run` processes one batch at a time in RNAA's configuration. This replaces the
batch credits and the compact window, and the memory estimate depends only on
the longest record, the read length and the adapter sample.
