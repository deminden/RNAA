# Phase 5 — Tests

Branch `hardening/0.4`. Status per work package; numbers measured on the
development Mac (Apple silicon, native toolchain), debug profile.

| Item | Status |
|---|---|
| 5.1 one integration binary per crate | done (see below) |
| 5.2 shared fixtures | not done |
| 5.3 replace self-oracles | not done |
| 5.4 property tests | partly (`1d7baf7`): seeded property tests for correlation symmetry, bounds, unit diagonal, tile-shape independence, Pearson affine and Spearman monotone invariance, streamed top-k against the dense matrix, residual orthogonality and idempotence, rank-deficiency rejection and module scores. Import, offsets, selection and the FASTQ adaptor are not covered; `proptest` was not added (seeded loops instead, no new dependency) |
| 5.5 deterministic concurrency | not done |
| 5.6 loosen brittle assertions | not done |
| 5.7 coverage and real-read end-to-end | partly (`aa449b6`): an informational `cargo-llvm-cov` CI job uploads per-crate line coverage. The real-read end-to-end fixture was not added |

## WP5.1 One integration binary per crate

Each crate now sets `autotests = false` and declares its integration binaries
explicitly:

| Crate | Before | After |
|---|---|---|
| `rnaa` | 59 binaries, 272 tests | `it` (272 tests) |
| `rnaa-core` | 7 binaries, 73 tests | `it` (57) and `crash` (16) |
| `rnaa-stages` | 9 binaries, 70 tests | `it` (70) |
| `rnaa-formats` | 1 binary | unchanged |

`tests/it/main.rs` loads each former test file in place with `#[path]`, so the
files did not move and their fixture paths resolve as before. Shared support
files are now loaded once at the binary root (`crate::support`,
`crate::representation_support`, `crate::representation_fixture`) and the test
files `use` them instead of each compiling a private copy.

`rnaa-core`'s second binary, `crash`, holds the tests that re-run the test
executable as a child process to kill it at a chosen point (publication,
sharing, retained-view and shared-copy crash recovery, subprocess ownership).

Tests that re-execute the harness pass the worker's name to `--exact`; in one
binary the name carries the module path, so those strings now include it
(`guarded_subprocess_integration::workers::…`, `extract::owned::…`,
`subprocess::handoff::…`, and so on). The command in `CONTRIBUTING.md` and in
the output-identity header is now `cargo test -p rnaa --test it output_identity`.

### Build and test time, `rnaa` crate

| | Before (59 binaries) | After (1 binary) |
|---|---|---|
| Rebuild of the crate's targets after `cargo clean -p rnaa` | 21.9 s, 40.6 GiB of artifacts | 13.2 s, 1.8 GiB |
| Integration test run | 546.7 s (sum of per-binary times; binaries run one after another) | 356.6 s |
| `cargo test -p rnaa` wall time | — | 403 s |

`rnaa-core` and `rnaa-stages` integration runs: 56.6 s + 37.8 s across 16
binaries before; 11.2 s + 38.8 s + 32.6 s across 3 binaries after.

The artifact size is the largest practical win: each of the 59 binaries
statically linked its own debug copy of the whole dependency graph.

### Observed while measuring

Two unit tests failed once each under the load of a concurrent full run and
passed on three immediate reruns:
`rnaa::analysis::de_inputs::tests::busy_later_run_releases_earlier_views_and_full_capacity_before_retry_or_cancel`
("bundle did not finish by its deadline") and
`rnaa_core::generations::gc::unpublished::tests::changed_trash_or_catalog_and_transaction_failure_do_not_authorize_deletion`
(ENOENT). Both are wall-clock or ordering sensitive and belong to WP5.5.
