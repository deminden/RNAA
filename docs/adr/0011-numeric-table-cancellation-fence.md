# 0011. Share cancellation through native result tables

Native DE result tables and size factors use `Fence` during inspection,
encoding and export. Abundance and result tables share a bounded HDF5 writer.
Cancellation during an encoder write returns the original error to the caller.
DE shares its fence across abundance planning, fitting, output encoding and
manifest sealing. Analysis manifests and request descriptors force an ownership
check before the atomic file replacement.

Rust callers pass `&Fence` to `TableReader::from_frozen_file`, `visit` and
`export`, `table_h5::write`, and `QuantReader::from_frozen_file`. The checked
matrix validation and reader functions, abundance inspection and planning, and
the checked analysis manifest and request writers use the same argument. Use
`&Fence::never()` for calls without a lease. Existing HDF5 payloads, manifests and
text projections retain their encoding.
