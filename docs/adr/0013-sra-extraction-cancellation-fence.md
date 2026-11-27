# 0013. Share the SRA extraction fence

The owning extraction job uses one `Fence` for admission, source and
executable verification, archive freezing, native process supervision,
FASTQ validation, and generation publication. The adapter applies its
execution deadline to that fence. The deadline stays active between catalog
probes, including during resource waits and final FASTQ validation.

Fresh ownership checks guard replacement of the attempt manifest, generation
sealing, catalog commit, and reuse. Catalog transactions retain their own
ownership checks.

Rust callers use `extract_owned` with a job lease. RNAA derives the fence
from that lease and passes the writer lock and generation-store pin to the
guardian. The older unowned adapter entry point is retired.
