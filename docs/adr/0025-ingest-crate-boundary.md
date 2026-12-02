# ADR 0025 — Ingest crate boundary

`rnaa-ingest` owns accession resolution, download, SRA extraction, FASTQ
processing, quantification, reference preparation and input retention
execution. The CLI and benchmark setup import these implementations
directly. `rnaa-stages` owns the project-backed analysis adapters and
builds independently of ingest.

Index sharing and archive qualification moved with the ingest crate. They
now run through [rnaa-bench](0046-consolidate-calibration-executables.md).
`rnaa-storage` resolves engine versions and the workspace lockfile digest at
build time for both crate families. The crate split changes that digest, so
routines that include it in their scientific request create new request IDs.
The build identity for the retired format converter was removed with its
source-scanning build step.
