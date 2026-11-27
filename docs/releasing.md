# Preparing an RNAA release

The workspace version is 0.4.0. The published 0.3.1 release remains available
with its original source and binaries. The candidate advances to publication
after GitHub CI passes for the exact commit on `main` and Denis Demin approves
the tag. [Published 0.3.1 checks](https://github.com/deminden/RNAA/actions/runs/41936337439)

## Upgrade from an earlier release

0.4.0 opens project catalogs with the RNAP format at version 1 and shared
stores at schema 6. Start a fresh project and, if using shared storage, a
fresh shared store. Use the producing release to export any results you
need to keep. Recreate the project configuration and enter the same inputs
and model settings to regenerate current results. Keep the older catalog,
payloads and executable together until you have verified the new outputs.
[Project catalogs](adr/0038-initialize-the-current-project-catalog.md) ·
[Shared catalogs](adr/0039-initialize-the-current-shared-catalog.md)

## Version and distribution

Keep the workspace version, lockfile and changelog in sync. Use a minor
version for incompatible catalog or workflow changes and a patch version
for compatible fixes. Use `-rc.N` for public previews. Keep published
release entries and tags attached to their original source.

The release includes a CLI executable and the complete buildable workspace
source. Build or install from the checkout or source archive with Rust
1.97.1 or later.

```sh
cargo build --release --locked -p rnaa
cargo install --locked --path crates/rnaa --root /your/install/prefix
/your/install/prefix/bin/rnaa --version
```

## Candidate checks

Run from the workspace root with Python 3.11 or later. Repeat the three
mandatory root checks before every commit and every push.

```sh
cargo fmt --all -- --check
cargo clippy --workspace --all-targets --all-features -- -D warnings
cargo test --workspace --all-features
cargo test --manifest-path vendor/fasterp/Cargo.toml --lib --test compatibility_v140 --locked
cargo check --manifest-path vendor/fasterp/Cargo.toml --lib --target wasm32-unknown-unknown --no-default-features --features wasm --locked
python3 -B -m unittest discover -s scripts/tests
mkdir -p target/release-evidence
python3 scripts/check_dependencies.py --write-report target/release-evidence/dependency-audit.json
python3 scripts/package_candidate.py --label 0.4.0
python3 scripts/verify_candidate.py target/release-candidates/0.4.0 --report target/release-evidence/candidate-install.json
python3 scripts/release_notes.py 0.4.0 target/release-evidence/release-notes.md
```

Use `--allow-dirty` for local review builds from a working tree you have
inspected. The candidate manifest records its source snapshot, dependency
inventory and executable version. The packager builds the exact archived
source from a temporary copy and rejects machine-specific home and temporary
paths. The verifier checks both archive inventories, hashes, dependency
notices and version agreement, then runs the offline example with the
packaged executable and a fresh installation from the source archive.

## Hosted CI and publication

1. Push the reviewed commit to `main` after the local gates pass.
2. Verify that the GitHub Actions run for that exact commit on `main` is
   successful. The run covers macOS ARM64, Ubuntu 24.04 x86-64 and ARM64,
   Rust 1.97.1 on Ubuntu x86-64, coverage and benchmark counters.
3. Obtain release approval before creating or pushing the version tag. Tag
   the same commit verified on `main`. A matching version tag starts release
   packaging and publication.
4. Verify that the tagged workflow and release assets identify the tagged
   commit and the expected version.

The tagged workflow builds and verifies the three platform archives,
including fresh source installs and offline smoke tests. The publish job
checks the tag's version, its ancestry on `main` and the candidate checksums.
It assembles the platform archives and `SHA256SUMS`, renders notes from the
matching `CHANGELOG.md` entry and uploads the release. See
[Linux qualification](linux-support.md) for platform requirements.
