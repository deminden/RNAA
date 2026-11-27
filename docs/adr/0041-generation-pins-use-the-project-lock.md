# Generation pins use the project lock

Generation readers hold the shared project lock until their work ends.
Maintenance takes the exclusive form of the same lock before inspecting or
moving files. Supervised children retain their inherited descriptor across
parent exit.

Catalog observations of these pins were best-effort. A held lock could have
no row during SQLite writer contention, and a killed reader could leave a
row after releasing the lock. Acquiring and releasing each observed pin
also opened separate SQLite connections. RNAA now uses the lock directly
for maintenance exclusion and observes it once for generation status.

`rnaa storage generations status` emits schema 2 and replaces
`pin_observations` with `busy`. Consumers should read that boolean for
current lock contention. Existing project catalogs need no migration.
Current RNAA ignores the old pin table, and newly initialized catalogs
omit it. Generation seals, lineage and scientific requests are unaffected.
