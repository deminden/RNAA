# 0019. Write trimmed reads as gzip

Fresh preprocessing passes private output sinks to the vendored
`fasterp::process_readers_to_gzip_with_window` API. RNAA reserves disk before
each gzip write. Quantification reads the result through its existing FASTQ
decoder. Retention controls whether the compressed files survive quantification.

Fresh outputs use `trimmed.fastq.gz` for single-end runs and
`trimmed.R1.fastq.gz` and `trimmed.R2.fastq.gz` for paired runs. Scripts that
read the old filenames should use the registered artifact paths and decode
gzip for new generations. RNAA continues to read and reuse plain FASTQ from
existing manifests. Those generations need no migration or recomputation.

An all-rejected run has a valid empty gzip stream. Its report and manifest
still record the QC failure, and the empty stream stays local. Publication
uses the passing-read count to make that decision. Rust callers of
`payload_publication::prepare` supply the configured shared root as `&str`
and pass an empty string for local publication.

Gzip removes the plain trimmed file from the pipeline and reduces writes and
hashing at the cost of compression and decompression CPU time. An output API
for decoded trimmed records would let RNAA feed quantification directly
when retention drops trimmed reads.
