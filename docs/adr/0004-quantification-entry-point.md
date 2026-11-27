# ADR 0004 — One native quantification entry point

Library callers use `QuantIndexGroup::quantify` for individual runs and shared
worker groups. The method takes typed `RunReads`, an optional resource context
and a cancellation check. The CLI already used this path under its former
`quantify_with_resources` name.

This removes the `Quantifier` trait, `RustKallistoQuantifier` wrapper and
`quantify_checked` convenience method. Callers with a single run can create a
private `QuantIndexGroup` from the reference index witness. Callers supplying
their own admission can pass the same context through the new method.
