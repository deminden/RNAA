# Execute the captured correlation plan

`rnaa-stages` callers now capture a `CorrelationPlan` with the source,
limits and settings, reserve capacity using its estimate if needed, and call
`CorrelationPlan::correlate`. Use `CorrelationInput::Path` for a standalone
matrix or `CorrelationInput::Verified` for the fingerprint already captured
under a project inspection claim.

This replaces `BudgetedCorrelator` and `CorrelationLimits::preflight`.
Both formerly inspected the matrix on the normal CLI path. The plan
retains the shape and settings used for admission. The numerical reader
authenticates the input during execution, and publication verifies it again
before replacing the output. CLI arguments and persisted scientific data
use their existing formats.
