# Phase 4 — structure

Scientific outputs were frozen for every change in this phase (output-identity
test unchanged; full suite green).

| WP | Status |
| --- | --- |
| 4.1 context instead of ten arguments | done for the allowance target: `#[allow(clippy::too_many_arguments)]` went from 36 to 0 (production and tests). `StageCtx { paths, db, config }` (crates/rnaa/src/context.rs) replaces the three handles in the orchestration crate; elsewhere argument lists were grouped into named values that already existed implicitly: `DeModel` (reference, design, contrasts), `DeseqJob`, `DeSelection`, `DeCommand`, `CorrelationSpec`, `stream::Target`, `Payload`, `RunReads`, `Adjustment`, `Queue`, `Published`, `Lookup`, `WorkCounts`. The cancellation fence is still a closure in `rnaa-stages`: those functions take `check` explicitly so they remain usable without a database |
| 4.2 collapse wrapper families | partly: the eight single-implementation traits are gone, `compute_md5`/`compute_sha256` share one generic digest. The `*_checked`/`*_read_source*` ladders remain |
| 4.3 one stage lifecycle | partly. Every production function in `crates/rnaa/src` is now under 120 lines (63 were over at the start of the phase). The long orchestrators became named steps: `cmd_corr_owned` → select, reuse, begin, compute, publish; `run_deseq2_stage_owned` → cohort, plan, fit, publish; `process_quant_run_owned` → `QuantJob` reuse, start, quantify, publish; export, status, progress, storage and ingest likewise. Arguments travel in `StageCtx` and small named groups, and the `too_many_arguments` allowances are gone. The generic `Stage` trait runner was not introduced: after the split the four stages share the step names but differ in what reuse, admission and currency mean, and forcing one trait over them would have meant changing check order inside the commit transactions, which the phase forbids. 35 functions over 120 lines remain in `rnaa-core` and `rnaa-stages` (storage internals, HTTP, extraction, reference build) |
| 4.4 typed manifests and artifact kinds | partly. Job leases take a `JobStage` enum (14 stages; the catalog still stores the same strings), so a misspelt stage no longer compiles; the project-or-run rule and the running run state are methods on it. `StageManifest` gains `request`, `request_sha256`, `records_request`, `set_request`, `shared_result` and `set_shared_result`, which replace the `parameters["request"]`/`["request_sha256"]`/`["shared_result"]` string indexing in production code (one call site in quant reconciliation still passes the raw value to its legacy comparer). Not done: per-stage typed `parameters` structs (would change the bytes of every new manifest, since `json!` objects serialise sorted and structs in field order), typed stage outputs instead of file-name → `ArtifactKind` inference, and reformatting the long macro lines |
| 4.5 stop rewriting the user's configuration | partly: saves are format-preserving (`toml_edit`), so comments and ordering survive. Commands still persist overrides; a machine-owned `rnaa.lock.toml` was not introduced |
| 4.6 crate boundaries | partly: `rnaa-runtime` (metrics, throttle) split out; workspace lints and `#![deny(unsafe_code)]` everywhere. The storage/analysis/ingest split was not done |
| 4.7 legacy inventory | done as a document (`docs/adr/legacy-inventory.md`); nothing deleted pending the owner's mark-up |

Workspace Rust lines (excluding `vendor/`): 143,170 at `eefa547`, 148,479 now.
The growth is the benchmark crate, the counters, the identity harness, the new
scientific outputs (edge statistics, over-representation, report) and their
tests; the structural deletions that would shrink it (4.2 ladders, 4.3 runner,
legacy readers after 4.7) remain.
