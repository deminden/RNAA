# ADR 0006 Retain the verified reference index digest

Reference preparation caches the selected index's SHA-256 and settled file
identity by canonical path and generation. On a later invocation RNAA uses
the entry only if its checksum matches the selected reference descriptor and
the live file has the same device, inode, length, modification time and change
time. The generation and reference receipts are still validated. Missing or
invalid entries fall back to reading the file. `rnaa lineage --verify` always
reads payload bytes directly.

The project catalog includes the `reference_index_digests` cache.
RNAA populates it after successful reference
selection and download publication. Each saved digest must match a
read-only file in a committed generation's inventory. Quantification can
reuse qualified download digests across commands while still decoding the
FASTQs and checking the sealed inventory. The same catalog table covers
both uses.
[Current catalog cutoff](0038-initialize-the-current-project-catalog.md)

Rust callers building a quantification request now supply the verified index
SHA-256 to `quant_request_value`. `QuantIndexGroup::index_input` exposes the
matched descriptor for owned workers. Replace `quant_request_digest` with a
call to `digest()` on that request, and pass the request to
`attach_quant_request`. The command reuses it to seal the same result it
computed or obtained from the shared store.
