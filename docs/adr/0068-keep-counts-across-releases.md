# ADR 0068 Keep counts across releases

Requests recorded a digest of the whole `Cargo.lock`. That file also holds
RNAA's own version, so every release recomputed references, trimmed reads and
counts, even when kallistors and fasterp were unchanged. Builds from crates.io
do not see a lockfile and recorded RNAA's version instead, with the same effect.

References and counts now record the digest of kallistors and its locked
dependencies. Trimming records that of fasterp. Builds without a lockfile record
the engine version alone. They keep their counts between RNAA releases and never
share them with locked builds.

Differential expression and correlation still record the whole lockfile. They
use several numerical libraries directly and are quick to repeat.

A new kallistors release can give the same references and counts. RNAA then records
the identity of the oldest such release (`kallistors-results` in the storage crate), and
manifests still name the version that ran. 0.9.0 has the results of 0.8.1.

The lockfile digest also covered changes in RNAA's own ingest code by accident.
A change there that affects trimmed reads, references or counts must raise the
algorithm version of its request.
