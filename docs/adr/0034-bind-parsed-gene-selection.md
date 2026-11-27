# ADR 0034 — Bind the parsed gene selector during preflight

Rust callers parse a selector into `ParsedSpec<GeneSet>` and pass a reference
to `preflight_gene_selection`. Keep the selector alive for the returned plan.
Call `select_genes` with the plan, destination, and fence. The plan is now
in-memory only.

Planning and execution read the same validated selector. The plan retains
frozen input witnesses and resource limits, and the regex builder uses the
same limits at configuration load and during admitted execution. CLI and
TOML syntax, request spelling, and scientific output formats are preserved.
