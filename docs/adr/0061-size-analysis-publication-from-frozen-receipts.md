# ADR 0061 Size analysis publication from frozen receipts

The first publication inventory uses existing receipts for metadata copied
into the generation and for its private request file. The inventory still
authenticates these files after the capacity wait, before preparing shared
views. This saves an early digest read when recent file timestamps prevent
the digest cache from serving it.

`PayloadWitnesses` takes the receipt collection as its type parameter so
callers can chain borrowed receipts. Existing variant construction with
a slice still works. Rust callers with an explicit type can write
`PayloadWitnesses<&[ManifestArtifact]>` or let Rust infer it.
