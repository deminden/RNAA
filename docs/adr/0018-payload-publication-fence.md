# 0018. Fence payload publication

Download, extraction, trimming, and reference publication pass the owning
job's `&Fence` into `payload_publication::prepare`. The same fence covers
payload inspection, admission waits, and shared-store copies. Directory
identity checks run independently of the catalog probe interval.

The shared store checks current ownership before installing a blob, replacing
a local view, or removing recorded copy files. If cancellation arrives after a
copy completes and before installation, the store can resume the authenticated
prefix under the same digest lock. Local view cancellation at the rename
boundary preserves the producer's file and removes the private view staging.
After the project transaction succeeds, finalization uses the committed
ownership record under the existing exclusions.

The fenced shared-store preparation and materialization APIs accept a separate
location validator. Existing shared-store entry points remain available for
callers that do their own checks.

Current reference, QC, extraction-source, configuration, and request
verification APIs take the caller's `&Fence`. Each catalog check still
verifies its own lease when the caller observes a different owner or
transaction. Library callers outside an owned job can pass `&Fence::never()`
for a non-interruptible check. This changes the Rust call signatures.
