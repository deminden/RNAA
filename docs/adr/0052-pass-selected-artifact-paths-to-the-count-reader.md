# ADR 0052 Pass selected artifact paths to the count reader

Rust callers pass `QuantArtifacts` to `read_quant_result`. Build that
value from the pinned count generation paths with
`QuantArtifacts::for_run` and supply the request digest and output
witness lookup from the same generation. The result reader uses the
accession from that artifact record.

Analysis and strict export use the selected reference's index directly
when verifying an external abundance declaration. The native count reader
reuses the paths selected at admission. Existing CLI commands and
projects require no migration.
