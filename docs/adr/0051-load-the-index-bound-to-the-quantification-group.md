# ADR 0051 Load the index bound to the quantification group

The worker group loads the index recorded in its frozen witness. Preflight
takes only a fence. Rust callers pass their selected index path to
`QuantIndexGroup::quantify` and set `QuantDestination::reference_manifest`
to the reference manifest path. The path must match the group's witness.
`external_quant_matches` takes the current index path directly.

This removes reference-bundle arguments from layout inspection, admission,
and loading. It also removes placeholder bundle fields from the benchmark
and test fixtures. The existing CLI, request digests, and project formats
require no migration.
