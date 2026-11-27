# ADR 0042 Prepare model designs with one entry point

Rust callers construct models with `PreparedDesign::prepare`. Use
`DesignFit::DifferentialExpression` with the requested contrasts or
`DesignFit::Correlation` with the model limits. Pass the owning `Fence`
for a running job or `Fence::never()` for standalone use.

This replaces four constructors that forwarded to the same implementation.
The fit type binds contrasts and resource limits to the workflows that use
them. The command line, saved design format, and scientific request encoding
retain their existing contracts. Existing projects require no migration.
