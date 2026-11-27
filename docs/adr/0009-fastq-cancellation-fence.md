# 0009. Share cancellation through FASTQ processing

Native quantification and preprocessing share a `Fence` across FASTQ
inspection, streaming and source revalidation. The checked reader polls while
supplying buffered records and while reading long lines in bounded chunks.
The native abundance writer polls while emitting HDF5. Publication checks
ownership before the atomic abundance replacement and generation commit.

Rust callers of `validate_fastqs`, `QuantIndexGroup::quantify`,
`run_preprocessing` and
`quant_h5::write` pass `&Fence`. Use `&Fence::never()` for work without an
owner and `Fence::new(&probe)` for a thread-safe cancellation probe. Owned
CLI jobs use a catalog probe and the `RNAA_CANCEL_PROBE_MS` setting. The
FASTQ and HDF5 format contracts stay compatible.

`run_preprocessing` takes an optional resource context and the caller's fence.
Owned preprocessing also passes the digests of the selected reads. Standalone
callers can omit the digests so that the runner captures them from disk.

Callers that used `prepare_fastqs` can submit the original lane group
directly to preprocessing or quantification, or call `validate_fastqs`
to validate the group independently.
