# ADR 0039 Initialize the current shared catalog

RNAA 0.4 initializes shared stores directly at schema 6. Store operations
and read-only accounting require that schema and the RNAA application ID.
An earlier store needs its producing version for inspection and export.
Keep older projects and their shared store together while exporting.
To rerun on 0.4, create a fresh project and point it to a fresh store.

Schema 6 records native blob owners, reader pins, result discovery, and
copy intents. It keeps the hold for existing bytes discovered without
ownership. Archived import receipts and obsolete representation ownership
remain in their original catalogs. Earlier schemas are refused before
SQLite opens the catalog for writing.
