# ADR 0040 Use Criterion for in-memory kernel benchmarks

The database-independent analysis crate uses the Criterion version already
present in the workspace lockfile. Its benchmarks cover transcript import,
residualization, every correlation method, top-k selection, and module PCA.
The stage benchmarks cover file-backed import and correlation.

Criterion is a development dependency. Adding it to the analysis crate
changes the lockfile checksum recorded in scientific requests. Results
produced with the earlier checksum remain in their original generations.
Rerun the stage to produce a result under the new request identity.
