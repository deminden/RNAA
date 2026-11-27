# 0016. Fence frozen analysis requests

Normalization, DE, and correlation use the owning job's fence to write,
load, and remove private request files. JSON encoding polls during bounded
writes and checks current ownership before replacing a file. Removal checks
current ownership after verifying the existing file. Metadata observation
copies and generation reattachment also check current ownership before
publication.

Freezing streams the pretty JSON into a staged file and computes the exact
byte count and SHA-256 during the write. The private receipt uses that
witness. Loading still verifies the file and authenticates the decoded
request. The private codec and public scientific descriptors retain their
existing encoding.

Rust callers pass `&Fence` to `freeze_checked`, `load_checked`,
`remove_checked`, `verify_inputs_checked`, the checked descriptor and
manifest matching methods, `publication_metadata_bytes`, and
`retain_metadata_witnesses_checked`. Standalone callers can pass
`&Fence::never()`.
