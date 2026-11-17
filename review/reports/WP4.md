# Phase 4 — structure

Scientific outputs were frozen for every change in this phase (output-identity
test unchanged; full suite green).

| WP | Status |
| --- | --- |
| 4.1 context instead of ten arguments | done for the allowance target: `#[allow(clippy::too_many_arguments)]` went from 36 to 0 (production and tests). `StageCtx { paths, db, config }` (crates/rnaa/src/context.rs) replaces the three handles in the orchestration crate; elsewhere argument lists were grouped into named values that already existed implicitly: `DeModel` (reference, design, contrasts), `DeseqJob`, `DeSelection`, `DeCommand`, `CorrelationSpec`, `stream::Target`, `Payload`, `RunReads`, `Adjustment`, `Queue`, `Published`, `Lookup`, `WorkCounts`. The cancellation fence is still a closure in `rnaa-stages`: those functions take `check` explicitly so they remain usable without a database |
| 4.2 collapse wrapper families | partly: the eight single-implementation traits are gone, `compute_md5`/`compute_sha256` share one generic digest. The `*_checked`/`*_read_source*` ladders remain |
| 4.3 one stage lifecycle | not done. 63 production functions exceed 120 lines; the largest are `cmd_corr_owned` (527), `run_deseq2_stage_owned` (443), `export::inspection::capture` (375). The generic stage runner is the next structural item |
| 4.4 typed manifests and artifact kinds | not done; adding `module_ora.tsv` required editing the file-name → `ArtifactKind` inference and the module table list, which is the cost this item removes |
| 4.5 stop rewriting the user's configuration | partly: saves are format-preserving (`toml_edit`), so comments and ordering survive. Commands still persist overrides; a machine-owned `rnaa.lock.toml` was not introduced |
| 4.6 crate boundaries | partly: `rnaa-runtime` (metrics, throttle) split out; workspace lints and `#![deny(unsafe_code)]` everywhere. The storage/analysis/ingest split was not done |
| 4.7 legacy inventory | done as a document (`docs/adr/legacy-inventory.md`); nothing deleted pending the owner's mark-up |

Workspace Rust lines (excluding `vendor/`): 143,170 at `eefa547`, 148,479 now.
The growth is the benchmark crate, the counters, the identity harness, the new
scientific outputs (edge statistics, over-representation, report) and their
tests; the structural deletions that would shrink it (4.2 ladders, 4.3 runner,
legacy readers after 4.7) remain.
