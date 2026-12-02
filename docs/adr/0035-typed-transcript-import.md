# ADR 0035 — One typed transcript import entry point

Rust callers pass a slice of `QuantifiedSample` and a `CountMode` to
`import_kallisto_abundances`. Use `QuantifiedSample::single` for one run whose
ID is the same as its sample ID. Supply explicit `RunAbundance` entries when
the run IDs differ or a sample has technical replicates.
Provide an abundance receipt for each run and a transcript-to-gene receipt
for the import. [Import receipts](0059-pass-verified-abundance-inputs-to-import.md)

The importer uses the caller's biological sample order for output columns.
Callers of the removed grouped function that need alphabetical order can
sort by sample ID before calling. The DE workflow already supplies the
validated model's sample order. A sample's technical runs are still pooled
in run ID order before scaling and rounding.
