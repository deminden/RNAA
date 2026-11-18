# Contributing

## Before every commit

```sh
cargo fmt --all -- --check
cargo clippy --workspace --all-targets --all-features -- -D warnings
cargo test --workspace --all-features
```

These are also listed in `AGENTS.md`. The full test suite takes about an hour
on a laptop; run targeted tests while iterating and the full suite before a
pull request.

## What a change must do

Every change either moves a benchmark or validation number, or removes code.

- **Speed claims** need `bench/run.py` results before and after on the same
  machine; a claimed speed-up with no measured gain is reverted. Counter limits
  in `bench/ci-counters.json` are lowered in the same commit that earns them.
- **Scientific outputs** must not change unless that is the purpose of the
  change. `cargo test -p rnaa --test it output_identity` guards 44 exported tables;
  a change that is meant to alter numbers regenerates its expected digests
  (`RNAA_UPDATE_OUTPUT_IDENTITY=1`), bumps the relevant `*_ALGORITHM_VERSION`,
  and says why in the changelog.
- **Expected values** in `validation/scientific` come from pinned R packages,
  never from RNAA.
- **Compatibility** may be broken with a short ADR in `docs/adr/`: what breaks,
  who is affected, why it is worth it, and the migration.

## Commit size

One logical change per commit, aiming for under about 600 changed lines
excluding moved code and fixtures. Do not add storage concepts (admission
phases, witness kinds, views, representations, migrations) without an ADR that
ties them to a goal in [ROADMAP.md](ROADMAP.md).

## Tests

Assert behaviour, not implementation details: not the number of cancellation
probes, not error substrings where a typed error exists, not file bytes where
decoded content is the contract. Prefer barriers and channels to sleeps.
