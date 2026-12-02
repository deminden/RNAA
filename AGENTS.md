# AGENTS.md

## Pre-commit Requirements (Mandatory)

Before every commit and before every push, run all checks below from repo root and ensure they pass.

1. `cargo fmt --all -- --check`
2. `cargo clippy --workspace --all-targets --all-features -- -D warnings`
3. `cargo test --workspace --all-features`

## Rules

- Do not commit if any check fails.
- If a check fails, fix the issue, then rerun the full sequence.
- If tests fail due to environment/hardware constraints (for example GPU-only runtime tests), report this clearly in the commit/PR notes.

## Attribution

Use `Denis Demin <denisdeminbio@gmail.com>` as the sole author and committer for RNAA changes. Attribute project changes in commit messages, pull requests, release notes, and generated project files to Denis Demin alone. Preserve third-party license notices.

## Optional local speed-up (not for final verification)

During development you may run targeted checks, but final commit/push still requires the full mandatory sequence above.

## Local build storage (Mandatory)

- Keep total RNAA Cargo build output at or below 50 GB across the default
  target directory, alternate target directories, and all RNAA worktrees.
- Before running a command that generates build output, check combined usage
  and leave enough room for the expected output. Reuse an existing target
  directory for related checks. If more space is needed, remove obsolete
  generated build output before starting.
- Monitor long builds and stop them before they would exceed the cap. Preserve
  source, worktrees, release archives, and verification evidence during cleanup.
