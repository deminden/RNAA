# 0014. Share the correlation preparation fence

An owned correlation command uses the same `Fence` for metadata and matrix
header checks, model planning and preparation, gene selection, adjustment,
sidecar annotation, and generation sealing. Table and matrix scans poll at
bounded I/O intervals. Short row iterations use sampled checks. A fresh
ownership check guards each sidecar replacement after staging.

Rust callers pass `&Fence` to the correlation header, model input, request,
preparation, selection, adjustment, and annotation APIs. The plans carry the
`ManifestArtifact` for the matrix the stage verifies and reads. Standalone
callers can supply `&Fence::never()`.

Cached request decoding preserves cancellation as an error. Invalid cached
descriptors remain cache misses. The scientific requests and output formats
retain their existing encoding.
