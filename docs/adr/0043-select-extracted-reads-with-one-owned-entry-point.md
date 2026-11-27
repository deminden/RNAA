# 0043. Select extracted reads with one owned entry point

`rnaa-ingest` callers pass `ReadDemand::Physical` or `ReadDemand::Evidence`
to `extract_owned`. Both modes finalize the lease they consume and check
the same archive membership. Physical extraction requires the `extract`
lease and returns a generation. Evidence selection requires the
`extract_source` lease and can return an empty selection.

Callers of `select_source_owned` migrate to evidence mode. Physical callers
pass the mode explicitly and take the generation from the result. Source
verification takes an optional consumer reservation through `verify_current`.
The runtime extractor options start from `ExtractionConfig` with
`XsraOptions::from_config` so there is one set of default limits.

The CLI retains its commands and lease scopes. Existing sealed archives,
extraction requests, and retained reads use the same validation rules.
