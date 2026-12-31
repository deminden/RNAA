# Editing and refreshing sample metadata

Edit model values in `metadata/samplesheet.tsv`, including `condition`, `batch` and
your declared covariates. Declare their types in `rnaa.toml` as described in
[model designs](model-designs.md). Refresh preserves deliberate edits:

```sh
rnaa metadata refresh
rnaa metadata show
```

`refresh` projects the current stored run metadata and retained read paths; it does
not contact ENA. `show` prints the current publication as JSON and verifies its
retained files against their hashes and committed receipt. Download housekeeping
uses the same merge. It defers refresh while analysis/resolution holds the project
resource, so an independent downloader can still finish successfully. An explicit
refresh requires that resource and records a durable successful or failed attempt.

## Merge rules

RNAA compares the last generated values, your current edits and freshly generated
values, keyed by run accession. It retains an edit when the source value did not
change, takes a source update when you did not edit that value, and accepts a value
both sides agree on. An intentionally blank cell is an edit. New local covariate
columns are retained. Removing a model value does not impute a replacement; model
preflight still checks missingness and replication.

If both sides change a cell differently, refresh stops before publishing a new
metadata or cohort head. The working sheet stays intact. The error lists conflicting
run/column pairs and the directory containing the candidate generated and edited
versions. Inspect them, then explicitly choose a policy for the retry:

```sh
rnaa metadata refresh --conflicts keep-local
rnaa metadata refresh --conflicts use-source
```

Those policies resolve conflicting cells only; unrelated deliberate edits survive.
For a refresh fetched by the resolver, use its corresponding option:

```sh
rnaa resolve --metadata-conflicts keep-local
rnaa resolve --metadata-conflicts use-source
```

`--force` does not discard edits or change the conflict policy. Resolver conflicts
leave the prior cohort, run metadata and metadata publication selected. Candidate
versions remain on disk for review and are not attached as successful results.

## Identities, operational fields and selection

The source/catalog owns project, run, study, sample and experiment identities,
library layout, instrument information and explicit biological identity. Changing
those in the editable sheet fails refresh. For persistent source corrections or
biological grouping changes, register an override with `rnaa add --metadata ...`
and resolve again. Override registration uses unique paths even when filenames
match, and verifies the copy before recording it. The same file added again replaces its earlier version, and so does an [edited file](#edited-tables). Files at different
paths are used in the order in which they were added, and the last one wins; `rnaa status` lists them. `rnaa resolve` says when runs
join or leave the project. `--merge-strategy` says which value wins if ENA has the
same column: yours (`prefer_local`, the default), ENA's (`prefer_remote`) or both under different names
(`union-with-prefix`). A table needs a `run_accession` or
`sample_accession` column, and `rnaa add` refuses one with errors.

Read paths are generated operational fields; refresh updates them from retained
artifacts. Editing/deleting sample-sheet rows does not change inclusion. Use cohort
selectors and resolve to include/exclude runs. Selectors evaluate resolved source
metadata and registered overrides; local model edits do not silently change them.
The current sheet contains the active cohort only, while retained metadata history
preserves edits for excluded runs. Reincluding a run restores those edits, subject
to the same conflict rules if its source values have changed.

`rnaa remove` lists the accessions, filters and tables of a project. `rnaa remove --metadata TABLE`
forgets a table, by its file name or its number in the list. If the project's copy of a table is lost,
`rnaa resolve` stops, because without it runs would silently get other conditions or library layouts.

### Edited tables

The project keeps its own copy of each table, but follows your file: `rnaa resolve` and `rnaa run` take the new version if the file was edited, and say so.
With `--where keep=yes`, changing a `yes` to `no` takes that run out of the project, and the command names the runs that left or joined. If the edited table has
errors, the earlier version stays, with a warning. If the file was moved or deleted, the project goes on with its copy. `run --dry-run` changes nothing and says which tables were edited.

## Filters

`rnaa add --where field=value` keeps matching runs and `--exclude-where` leaves them out; `field!=value` works too.
A run must match every `--where`. `--exclude-run SRR1234567` leaves out a single run, and `--include-sample` and `--exclude-sample` select by sample accession. A field
can be a column of a metadata table or any [read_run field of ENA](https://www.ebi.ac.uk/ena/portal/api/returnFields?result=read_run),
such as `library_strategy`. RNAA asks ENA for fields that only a filter names. Capital letters do not matter.
`rnaa resolve` fails if a field does not exist or a `--where` matches no run, and says which values the runs have.
It warns about an `--exclude-where`, a run, a sample or a metadata table without effect. `rnaa run` repeats only warnings that the last resolution did not give.

If the project is resolved, `rnaa add` refuses a filter that matches none of its runs, so that a typing error does not stay in the project. `--force` adds it all the same.
Filters take effect with the next `rnaa resolve` or `rnaa run`. `rnaa remove` with the same option forgets one: `rnaa remove --exclude-run SRR1234567` takes the run back, with its counts if they still exist.

## Retained evidence and recovery

Each publication has a unique directory under `metadata/revisions/` containing
generated, edited and merged tables, generated/merged history, the column map,
resolved run records, copies of registered override sources and a receipt. Original
source locations and hashes remain in provenance; later source edits do not change
the frozen copies. RNAA never rewrites a published revision. Missing/corrupt witnesses
or a receipt that differs from the catalog cause verification to fail.

The metadata head commits in SQLite. Explicit refresh commits its publication event
and successful attempt with that head. Resolution commits the metadata head and
its cohort in one transaction. The editable view installs through an atomic file replacement.
If execution stops between those steps, the next refresh, resolve or analysis
replays the committed view. A later edit is merged against the exact original view;
conflicts stop recovery until explicitly resolved. A missing working sheet can be
restored from the selected publication. Payloads prepared before a failed catalog
commit remain unselected and inspectable.

DE and correlation retain a separate frozen source sheet inside each sealed
analysis generation. Mutable-source observations still fence a running attempt;
later edits do not make a previous result's source witnesses change underneath it.
DE request revision 6 and correlation revision 5 retain source observations
separately from their [scientific metadata cache projection](scientific-cache.md).

Unused operational metadata is excluded from scientific cache identity; current
schema/preflight checks and source observations still protect every attempt.
Automatic reclamation of unselected revisions and process-kill/power-loss recovery release gates remain
separate work. Existing tests cover transaction rollback and both sides of view
installation; they do not establish filesystem power-loss guarantees.
