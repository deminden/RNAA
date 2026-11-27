# 0037. Read run metadata from the normalized catalog

Run registration and refresh save field values in `run_metadata`. Run
readers use that table for individual runs, the active cohort, and full
history. They keep the run and metadata queries on one SQLite snapshot.
The current catalog no longer has a separate JSON metadata column.
[Current catalog format](0038-initialize-the-current-project-catalog.md)

The 0.3.0 and 0.3.1 writers populated `run_metadata` in the same
transaction as `runs`. Catalogs written by those releases already have the
metadata RNAA uses. Register runs through RNAA when creating a new project.
Anyone inspecting the catalog directly can query `run_metadata` by run
accession. Earlier catalogs retain their original values.
