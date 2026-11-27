# 0010. Share cancellation through native matrix I/O

Native HDF5 matrix readers, writers and AnnData projection use `Fence`.
Small operations use the shared clock sampling. Large reads and writes
poll between bounded windows. The writer forces an ownership check just
before committing the staged HDF5 data. Native gene selection, adjustment
and network computation share a lease probe and force checks before file
replacement. The export execution shares its fence across projections.

Rust callers pass `&Fence` to `MatrixReader`, `MatrixWriter`,
`anndata::write_h5ad`, and the stage functions that open or project native
matrices. The checked selection, adjustment, and correlation entry points
take the same argument through inspection and execution. Use `&Fence::never()`
for work without an owner. Owned work should construct a fence from a
thread-safe probe that checks live ownership, such as `Database::check_job_now`.
The matrix file layout and scientific encoding stay compatible.
