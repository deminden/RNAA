# ADR 0025 — Ingest crate boundary

`rnaa-ingest` owns accession resolution, download, SRA extraction, FASTQ
processing, quantification, reference preparation and input retention
execution. The CLI and benchmark setup import these implementations
directly. `rnaa-stages` re-exports the ingest modules for existing Rust
callers and owns the project-backed analysis adapters.

Index sharing and archive qualification moved with the ingest crate. They
now run through [rnaa-bench](0046-consolidate-calibration-executables.md).
The shared engine metadata still records the pinned versions and the
workspace lockfile digest. The crate split changes that digest, so routines
that include it in their scientific request create new request IDs. The
versioned manifest schemas and numerical formats keep their existing fields.
The build identity for the retired format converter was removed with its
source-scanning build step.
