# Phase 5 — Tests

Branch `hardening/0.4`. Status per work package; numbers measured on the
development Mac (Apple silicon, native toolchain), debug profile.

| Item | Status |
|---|---|
| 5.1 one integration binary per crate | done (see below) |
| 5.2 shared fixtures | not done |
| 5.3 replace self-oracles | done for the three cases the review named. `legacy_adjust_for_test` (the superseded dense residualisation kept only to compare against) is deleted; its three tests now check the closed-form one-way residual (each value minus its condition-group mean, within 1e-12) and the recorded design matrix, and the no-adjustment case checks decoded values bit for bit instead of TSV bytes. `rowwise_projection_matches_the_original_view_calculation_exactly`, which re-typed the production formula, became a comparison with the normal-equations (LU) residual. The test-only TSV `write_matrices` in `deseq2/output.rs` and its three self-comparison tests are deleted; the production HDF5 writer gets a read-back round-trip test and an invalid-input test instead. A wider sweep for re-derived formulas was not done |
| 5.4 property tests | partly. `1d7baf7`: seeded property tests for correlation symmetry, bounds, unit diagonal, tile-shape independence, Pearson affine and Spearman monotone invariance, streamed top-k against the dense matrix, residual orthogonality and idempotence, rank-deficiency rejection and module scores. Now also import (`tests/import_properties.rs`): no-mode gene counts are the ties-to-even rounded sums of mapped transcript counts; all three count modes are identical under transcript row shuffling; no and scaledTPM counts are identical under sample reordering (lengthScaledTPM within one count, since average lengths sum quotients in sample order); scaled modes keep each library's mapped total within half a count per gene; length offsets have unit geometric mean per gene. Selection and the FASTQ adaptor are not covered; `proptest` was not added (seeded loops, no new dependency) |
| 5.5 deterministic concurrency | partly: no test calls `std::thread::sleep` any more; every wait goes through `rnaa_runtime::test_wait` (see below). The waits were classified, not removed |
| 5.6 loosen brittle assertions | partly: typed conditions (see below); byte-for-byte comparisons not reviewed |
| 5.7 coverage and real-read end-to-end | partly (`aa449b6`): an informational `cargo-llvm-cov` CI job uploads per-crate line coverage. The real-read end-to-end fixture was not added |

## WP5.1 One integration binary per crate

Each crate now sets `autotests = false` and declares its integration binaries
explicitly:

| Crate | Before | After |
|---|---|---|
| `rnaa` | 59 binaries, 272 tests | `it` (268 tests) and `isolated` (4) |
| `rnaa-core` | 7 binaries, 73 tests | `it` (57) and `crash` (16) |
| `rnaa-stages` | 9 binaries, 70 tests | `it` (70) |
| `rnaa-formats` | 1 binary | unchanged |

`tests/it/main.rs` loads each former test file in place with `#[path]`, so the
files did not move and their fixture paths resolve as before. Shared support
files are now loaded once at the binary root (`crate::support`,
`crate::representation_support`, `crate::representation_fixture`) and the test
files `use` them instead of each compiling a private copy.

`rnaa`'s second binary, `isolated`, holds only the download-worker tests:
`actual_download_blob_wait_rechecks_current_source_or_cancellation_before_replacing_history`
asserts the shared-store owner count right after a refused publication and
failed in two of three full runs inside the shared binary (an owner row was
still present). It passes in its own smaller process, as it did before; the
underlying ordering between refusal and owner cleanup should be looked at.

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

## WP5.5 Test waits

Before: 158 `thread::sleep` calls in test code (integration tests and
`#[cfg(test)]` modules); 33 more are in production code (bounded retry and
admission waits) and are out of scope.

After: tests wait only through `rnaa_runtime::test_wait`, whose module notes
say why each kind of wait remains:

| Kind | Calls | What it is |
|---|---|---|
| `poll()` | 132 | one 10 ms step inside a loop that has its own deadline assertion, observing a child `rnaa` process, a re-executed test worker, an HTTP peer, or a production wait that has no hook |
| `hold(d)` | 25 | time that has to pass on purpose: a stalled or slow HTTP peer (100 ms to 2 s), mtime granularity (1 s, 1.1 s), crash workers that sleep until killed, and "nothing happens within the window" checks |

`clippy.toml` disallows `std::thread::sleep` and each integration-test binary
root denies `clippy::disallowed_methods`, so a new direct sleep in an
integration test fails the clippy gate. The lint is allowed elsewhere in the
workspace because production code still has its bounded waits. One child
workload in `guarded_subprocess/workers.rs` uses `libc::nanosleep` to stand in
for uninterruptible native work and is left as is.

Not done: the deterministic replacements the plan asks for (named pause points
in production code, an injected clock for lease expiry). Most polls watch a
separate process, where an in-process barrier cannot reach; making those exact
needs test hooks in the production wait loops, which is a larger change than
this phase allowed without touching behaviour.

## WP5.6 Typed conditions

`rnaa_core::error` adds `Condition { Cancelled, ResourceRefused,
InvalidConfiguration }`, `tag(error, condition)` and `condition(&error)`.
Tagging keeps the displayed message and cause chain exactly (unit-tested), so
CLI output does not change. Tagged today:

* `Cancelled` — the job lease check (`job … lost ownership, expired, or was
  cancelled`), which every cancellation probe goes through;
* `ResourceRefused` — any `ResourceAdmissionError` in the chain;
* `InvalidConfiguration` — every `ProjectConfig::validate` failure.

In-process tests that tested these by wording or by `is_err()` now match the
condition (job lease loss, reference admission refusal, future config schema).

Most of the ~200 remaining substring assertions read the stderr of a child
`rnaa` process, where a typed error cannot reach and the message is what the
user sees; or they check a specific message that is itself the behaviour
under test. "Input changed" is reported from dozens of call sites with
different wording and was not tagged. Byte-for-byte file comparisons were not
reviewed.
