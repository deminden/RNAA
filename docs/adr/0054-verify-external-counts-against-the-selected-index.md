# ADR 0054 Verify external counts against the selected index

Rust callers pass the selected index's `ManifestArtifact` to
`external_quant_matches`. The declaration must identify the same index
bytes and basename. Validation still checks the declared index and
abundance files, and checks the selected index file when its path differs.

An index can be replaced at the same path while a command holds its earlier
selection. A declaration for the replacement now fails validation against
that selection. Rerun with the intended selected reference and regenerate
the external declaration if its index differs. Matching declarations keep
their existing serialized contract.
