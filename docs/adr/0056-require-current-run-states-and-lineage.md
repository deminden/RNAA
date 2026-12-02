# ADR 0056 Require current run states and seal lineage

The resolver records new runs as `RESOLVED`. No current producer writes
`NEW`. The current run-state enum omits that label, and new catalogs
validate ingest states with a table constraint. This replaces two triggers
that specifically recognized retired per-run DE and correlation labels.

Readers require an explicit lineage version in every generation seal. A seal
that omits it cannot authorize reuse, another stage, or collection. Current
writers already record lineage version 1. Export results from older projects
using their producing RNAA version or rerun their stages in a fresh project.

Project initialization no longer creates the retired R support directory
or the empty top-level quantification, DE, and cleanup manifest directories.

RNAP catalog version 2 removes the retired `DOWNLOADED`, `VERIFY_FAILED`,
and `CLEANED` labels. Committing a download records `EXTRACT_PENDING` for an
archive or `VERIFIED` for FASTQs. Transfer and verification failures record
`DOWNLOAD_FAILED`. Input cleanup leaves the run in `QUANT_DONE` and records
what happened to each file in cleanup receipts.
