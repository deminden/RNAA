# ADR 0063 Remove unused recovery and concordance entry points

`ResourcePool::recover` had no production callers. Admission and snapshots
already reclaim abandoned catalog-backed reservations under the catalog lock.
The extra API scanned files without catalog ownership and exposed a separate
report type. Removing it also makes a recorded inode identity mandatory at
every owner-lock probe. Resource pool consumers use admission or snapshots
to reclaim capacity.

The standalone airway concordance command duplicated the active multi-panel
report. The current report now owns the shared table and numerical helpers.
Run `python3 validation/scientific/concordance.py --airway DIRECTORY` to compare
the airway outputs.
