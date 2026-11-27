# ADR 0021 — Expected digests through download publication

The download copy checks the transfer SHA-256 on the same bounded stream
that writes the staged destination. For FASTQ, the decoder reads that stream
and checks record shape, paired IDs and group limits. A complete group moves
into the unpublished generation only after all lanes pass. The download
manifest uses the digest of the copied bytes. Publication planning, sealing
and commit compare current bytes with the expected digests. Unknown files
get their own witnesses, and the complete inventory still covers every file.

An expected digest provides an independent comparison for a recently written
file. The existing timestamp rules still govern when verification can reuse a
cached digest. Verification can reread a fresh or changed file.

Rust callers constructing `payload_publication::Payload` supply `expected`,
a slice of the SHA-256 artifacts they already know. Pass an empty slice for
outputs whose digests will be captured during publication. Existing catalog
seals, transfer receipts and CLI commands use the same formats.
