# ADR 0053 Use typed cancellation and deadline sources

Normal builds create cancellation fences with `Fence::for_probe` and a
`FenceProbe` implementation. The closure-based constructors `new`,
`from_env`, `with_interval`, and `unthrottled` are available in the runtime
crate's tests and through its `test-support` feature. Rust test targets
can enable that feature as a dev-dependency.

`Fence::with_deadline` now borrows a `DeadlineReason`. Use `&"deadline"`
for an unclassified error, a borrowed `(Condition, &str)` for a classified
error, or a type implementing `DeadlineReason` for context available at expiry. HTTP
transfer, SRA extraction, and storage admission keep their diagnostics and
the owning fence's poll cadence. The fence still checks cancellation first.

The change affects Rust callers of the cancellation API. CLI commands and
project files require no migration.
