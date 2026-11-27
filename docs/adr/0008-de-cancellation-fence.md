# 0008. Share a typed cancellation fence through native DE

Native DE, transcript mapping and abundance decoding share a `Fence` across
all import workers. Hot loops sample the clock. Bounded reads poll by time,
and DE probes ownership before finishing matrix writers, sealing a generation
and committing it. The default interval is 50 ms, with the existing
`RNAA_CANCEL_PROBE_MS` override.

Rust callers of `RustDeseq2Runner::deseq2`, the `tximport` functions,
`abundance::export_hdf5`, `QuantReader::visit` and
`QuantReader::export` pass `&Fence` in place of a callback reference. Borrow a
thread-safe probe with `Fence::new(&probe)` and share the fence across the
call. Library calls without cancellation use `&Fence::never()`. Tests that
inject changes at specific I/O boundaries can use `Fence::with_interval`
with `Duration::ZERO`. Existing catalogs and scientific payloads remain
readable through their current format contracts.

The import functions resolve abundance directly from the optional frozen input
list. The original-only `AbundanceSources` argument and trait were removed.

Reference preparation uses the parent job's fence while resolving sources and
joins it to the reference job's fence while building or selecting a bundle.
Each lease keeps its own probe cadence and both are checked before publication.
`ReferenceSelection::capture` takes the caller's `&Fence` so long digest reads
can observe cancellation. Rust callers outside a job can pass `&Fence::never()`.
