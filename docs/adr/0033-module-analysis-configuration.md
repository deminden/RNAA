# ADR 0033 — Use the module configuration through planning

Rust callers use `rnaa_storage::config::CorrModuleConfig` in place of
`rnaa_stages::corr::ModuleGseaParams`. Supply the optional degrees of freedom
to `preflight_module_gsea` after the thread count. Residualized analyses pass
the model's partial-correlation degrees of freedom. Pass `None` for
unadjusted data to use the number of samples minus two.

One configuration type covers request capture, validation, and execution.
The plan records the resolved degrees of freedom for ranking and reporting.
Existing TOML settings, CLI flags, and scientific request fields keep their
published names and defaults.
