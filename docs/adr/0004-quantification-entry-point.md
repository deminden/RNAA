# ADR 0004 — One native quantification entry point

Library callers use `QuantIndexGroup::quantify` for individual runs and shared
worker groups. It takes the run, reference, owned destination, effective
configuration, resource context, and fence. The destination's input witnesses
identify both the reads to map and the original source lineage. The mapper
uses the trimmed group when supplied and the original group otherwise.

This removes the `Quantifier` trait, `RustKallistoQuantifier` wrapper and
`quantify_checked` convenience method. Callers with a single run can create a
private `QuantIndexGroup` from the reference index witness.
