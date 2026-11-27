# ADR 0031 — Copy verified analysis inputs

Rust callers now use `AnalysisRequest::copy_input_checked` in place of
`relocate_input`. Pass the input role and the destination with its original
basename. The request copies the source through its verified reader and
updates the path after atomic installation. The input's checksum and size
remain the expected values for verification before execution and publication.

This removes the fresh digest capture between copying and verifying the same
analysis input. Retained metadata also verifies copies against their existing
checksums. Command usage and persisted request and manifest fields keep their
existing contracts.
