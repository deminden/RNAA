# ADR 0055 Require current QC evidence

Preprocessing eligibility requires a selected sealed generation and a report
whose path and bytes match its verified inventory. A standalone report in the
artifact registry cannot authorize analysis. Each recorded QC evidence object
names its producer generation. Rerun preprocessing or quantification in a fresh
project to replace evidence created without a producer.

Reports of current normalization and DE results read the producer's cohort QC
from `provenance/de/deseq2_manifest.json`. The current writer always emits that
record, including when a diagnostic is inapplicable. Regenerate and export older
DE results to include their cohort diagnostics in an RNAA 0.4 report.

The CLI accepts the canonical spellings `--independent-filter-alpha` for
`deseq2`, `gaussian-rank`, `dcor`, `xi`, `union-with-prefix`, and `fastq`.
Scripts using hidden historical aliases need to switch to these spellings.
The `prefer_local` merge strategy replaces the equivalent `override` spelling.
The `report --alpha` setting remains available for report summaries.
