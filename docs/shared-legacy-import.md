# Historical shared-store receipts

RNAA 0.4 retires the `storage import-legacy` command. RNAA 0.3.1 can perform a
one-time ownership import on catalogs supported by that release. Its importer
requires an explicit project inventory and verified link coverage to release
legacy holds. [Shared catalog cutoff](adr/0039-initialize-the-current-shared-catalog.md)

Use the producing release to inspect archived import markers and receipts.
Keep those receipts with the old catalog and payloads when backing up the
store. RNAA 0.4 leaves earlier schemas untouched and records native owners
during publication. Populate a fresh store through regular publication or
[retained-view migration](shared-storage.md). Current cleanup still protects
unindexed files and reports `held_legacy` for payloads first encountered
without a catalog owner.
