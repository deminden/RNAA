# Retained HDF5 compatibility fixtures

These small synthetic payloads and text projections were produced by RNAA commit
`92c3b6dd0a98c99e18353d06f8e84e0723a13848`, using `hdf5-pure 0.47.0`.
They test reading old project data after the 0.48 API upgrade. They are not
biological results or new independent scientific reference values.

`provenance.json` records the old lockfile, registry crate checksum, compiled
producer library, generator and individual payload hashes. `generate.rs` contains
all numerical constants and axes. It was compiled against the already verified
old `rnaa-formats` library, using Rust 1.99.0. The test freezes each checksummed
payload before reading it and checks exact numeric bits, UTF-8 axes, null masks,
annotations, signed zero and the old TSV/CSV projections.

To regenerate, build `rnaa-formats` from the pinned old commit in a separate
checkout. Compile `generate.rs` with `rustc --edition=2024`, passing that old
`librnaa_formats-*.rlib` with `--extern rnaa_formats=...` and its dependency directory
with `-L dependency=...`. Run the generator with this fixture directory as its
argument. Compare every file hash before updating provenance. Generating these
fixtures with the current writer would remove the old-producer compatibility
check. The trailing empty TSV fields represent missing results and must remain.
