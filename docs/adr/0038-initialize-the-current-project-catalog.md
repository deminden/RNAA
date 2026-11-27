# ADR 0038 Initialize the current project catalog

RNAA 0.4 creates the schema, format markers and initial project record in
one transaction. The SQLite header uses application ID `0x524e4150` (`RNAP`)
and catalog version `1`. These markers replace the 26-row migration ledger.
The catalog stores each run's download descriptors in `remote_files_json`
and field values in `run_metadata`. Four placeholder columns, the historical
run-label archive and the unused artifact blob index are absent from new projects.

RNAA checks the markers before opening the catalog for writing and on
read-only inspection, including shared-result reuse. Earlier catalogs,
including pre-marker 0.4 development catalogs, need their producing build
to open or export results. They remain on disk with their historical records.
Create a fresh project to rerun the workflow.

Fresh initialization uses the current schema directly. The catalog retains
native producer receipts and constraints on current run states. The retired
lineage import and import-dependency tables are absent from new projects.
