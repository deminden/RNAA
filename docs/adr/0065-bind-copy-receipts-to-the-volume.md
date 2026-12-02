# ADR 0065 Bind copy receipts to the volume

Device numbers can change when a disk is reattached. On APFS, HFS+, and
Linux ext4, a new copy receipt records a durable volume identity and the
creation times of both recorded inodes when available. Recovery verifies
the volume before using its current device number to check the staging
directory and file. It still authenticates the prefix and final bytes.
A receipt without this information requires its original device number.

The extension affects in-progress copy intents. Older RNAA binaries can
refuse those extended receipts and preserve the staging files. Complete
the shared copy with the producing version before using an older binary
on that store. Completed blobs and artifact manifests use their existing
format.
