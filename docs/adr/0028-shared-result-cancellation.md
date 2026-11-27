# Shared result cancellation

Shared-result reads, copies, suspension, and resumption take a fence explicitly.
This removes seven forwarding methods and gives publication and resumption the
same verification of the source request, sealed generation, and provenance.

Rust callers use `manifest`, `read_json`, `copy`, `copy_path`, `copy_sealed_file`,
`verify_current`, `suspend`, and `resume` with a fence as the final argument.
Callers of an earlier `_checked` method use its name without that suffix.
Standalone callers can pass `&Fence::never()`. The shared result continues to
check its bound consumer lease.
