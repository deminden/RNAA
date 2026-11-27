# ADR 0005 Use the planned matrix adjustment API

`rnaa-stages` now exposes `preflight_adjustment` and `adjust_matrix` for
native HDF5 and explicit TSV sources. The Rust convenience API (`Residualizer`,
`estimate_adjustment`, and `adjust_matrix_streaming`) is retired. It planned
matrix output separately from the model output and maintained its own estimate.

Library callers snapshot the matrix as a `ManifestArtifact`, prepare the
residualisation design if required, call `preflight_adjustment`, then pass
the plan and the same design to `adjust_matrix`. The plan covers both outputs
and verifies the matrix and model at publication. The CLI and existing
project data continue to use that plan.
