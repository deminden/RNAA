# ADR 0059 Pass verified abundance inputs to import

The DE stage already resolves each run to its frozen abundance receipt.
Single-run and pooled import now consume that receipt directly. The mapping
reader also takes the selected transcript-to-gene receipt. The DE stage
checks the mapping against the frozen reference and retains its exact-one
role check.

Rust callers supply a `ManifestArtifact` for the map and for each
`RunAbundance`. `QuantifiedSample::single` takes one abundance receipt.
Callers starting from file paths capture their receipts before invoking the
import. The HDF5 and TSV readers authenticate the bytes they consume.
