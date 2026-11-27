# ADR 0022 — Read-only generation payloads on Unix

Sealing removes write permissions from each regular payload file before
recording its inventory. RNAA opens files relative to the generation's
directory descriptor and checks that the directory still names that inode.
Publication confirms that sealed files remain read-only and still match
their expected bytes. Directories keep their existing permissions for
retention, restore and garbage collection.

An already read-only hardlink needs no permission change. Sealing rejects a
writable hardlink, since changing its permissions would affect the other
names for that inode. Producers can stage a private copy in that case.

The change applies to newly sealed generations on macOS and Linux. Existing
generations keep their permissions and catalog records. Export or copy an
output to an editable path when it needs to be modified. Verification still
checks content after a user changes permissions, and permission changes
invalidate cached Unix file observations through the status-change time.
