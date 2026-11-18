# Owner decisions (section 10 of the hardening prompt)

Recorded 2026-11-18 from the owner's answers; items not listed use the
prompt's defaults.

| # | Question | Decision |
|---|---|---|
| 1 | Projects created before 0.3.1 / legacy compatibility | **Not needed at all.** No backward compatibility is required: legacy readers, legacy imports, format migrations and request-revision projections can be deleted (WP4.7). |
| 2 | Cross-project shared store | **Keep; it matters.** Shared-store reuse stays a supported feature. |
| 3 | Bit-identity across thread counts / architectures | Default: bit-identical for edge lists and DE tables. |
| 4 | Cohort size for tuning | Default: 200 samples on the owner's workstation. |
| 5 | Correlation removes the condition effect by default | **Keep current behaviour, make it explicit**: a separate correlation nuisance-model setting, documented. |
| 6 | rlog | Default: removed until validated against R (done). |
| 7 | Network filesystems | Default: detect and warn (done). |
| 8 | `rnaa run` with failed runs | Default: continue above a success fraction (done). |
| — | Reference release pinning | **Pin and fail closed**: record the resolved release in a machine-owned `rnaa.lock.toml` on first `refs prepare`; a different resolution of `latest` stops with a clear message until re-pinned. |
| — | `corr.block_rows` default | **Raise to 256.** |
