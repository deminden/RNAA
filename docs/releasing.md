# Preparing an RNAA release

RNAA 0.15.1 publishes source and platform archives through GitHub Actions.
Publication requires successful CI for the exact commit on `main` and Denis
Demin's approval to push the version tag.
[Release archive](https://github.com/deminden/RNAA/releases)

## Upgrade from an earlier release

0.5.0 and later open project catalogs with the RNAP format at version 2 and shared
stores at schema 6. Start a fresh project and, if using shared storage, a
fresh shared store when upgrading from 0.4.x or earlier. A project from
0.5.0 to 0.6.3 opens in 0.15.1. Run `rnaa quant` or `rnaa run` there
first, with the original FASTQ files available. Analysis commands stop with an
error until the runs are quantified again. From 0.6.2 on, a release that leaves
kallistors, fasterp and their dependencies alone keeps existing counts.

A project from 0.8.0 to 0.15.0 keeps its counts in 0.15.1, and its extracted and trimmed reads. The `xsra`
program is not used any more and can be removed. `rnaa.toml` may keep `executable`,
`child_memory_bytes` and `allow_remote_references` under `[extract]`; they have no effect. HTTPS needs a
processor from about 2015 or later, see [Linux support](linux-support.md). One from 0.7.0 or 0.7.1 does too, unless they were made with
`--strand forward` or `--strand reverse`. Those included reads of both orientations: run
`rnaa quant` again, with the original FASTQ files available. Since 0.7.1 module enrichment gives other
p-values, see [module enrichment](module-enrichment.md#which-enrichment-to-read).

0.7.0 uses a new kallistors, so every project builds its reference and counts
again. With a custom reference counts differ by less than 0.00000001 reads. The
GENCODE presets have fewer transcripts, so theirs change. Finish a cohort with
one version before upgrading if its samples must stay comparable. `rnaa.toml` stores every setting, so projects made earlier keep their
old limits. To use the new defaults, set these values:

```toml
[extract]
max_output_bytes = 0

[quant]
preprocess_max_input_mb = 0
```

Projects of 0.13 have `bootstraps = 50` in the same way, and go on drawing them with the counts of every run. With `bootstraps = 0` under `[quant]`,
counting is much faster, and `deseq2` draws what it needs. [Genes and isoforms](guide.md#genes-and-isoforms)

For older projects, use the producing release to export any results you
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
python3 -B -m unittest discover -s scripts/tests
mkdir -p target/release-evidence
python3 scripts/check_dependencies.py --write-report target/release-evidence/dependency-audit.json
python3 scripts/package_candidate.py --label 0.15.1
python3 scripts/verify_candidate.py target/release-candidates/0.15.1 --report target/release-evidence/candidate-install.json
python3 scripts/release_notes.py 0.15.1 target/release-evidence/release-notes.md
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

## crates.io

The seven workspace crates are published together at the workspace version;
`bench` is not published. Internal crates are pinned to each other exactly in
`[workspace.dependencies]`, and the scientific engines (fasterp, kallistors, mincorr,
rsdeseq2, rsfgsea) are pinned exactly as well. When an engine changes, update
its pin and `[package.metadata.rnaa.engines]` in `crates/rnaa-storage/Cargo.toml`
together; the storage build script refuses a lockfile that disagrees.
`kallistors-results` and its checksum there name the oldest kallistors release with
the same references and counts. Leave them when a new kallistors does not change
those, so that projects keep their counts, and add the previous release to `kallistors-between`;
otherwise set them to the new release and empty that list.
The identity also covers the engine's locked dependencies. If those change and the results were
checked to be the same, add the new digest and the earlier one under `same-results`
there.

Counts survive a release unless their identity changes. When RNAA's own code
changes trimmed reads, references or counts, raise the algorithm version of that
request. [Count identity](adr/0068-keep-counts-across-releases.md)

All dependencies come from crates.io. After the release checks, run:

```sh
cargo package --workspace --exclude rnaa-bench
cargo publish --workspace --exclude rnaa-bench --dry-run
```

The tagged workflow publishes the crates after the GitHub release, in
dependency order, with the `CARGO_REGISTRY_TOKEN` repository secret. It skips
versions with a pre-release suffix. If the job stops, rerun it or start the
`publish-crates` workflow with the released tag; crates that are already
published are skipped. A published version cannot be replaced.

A build of the published crates, such as `cargo install rnaa`, finds no
lockfile. It records its engine versions instead, so its cached scientific
results are never mixed with those of locked builds. Switching a project between
the two, or between a release binary and `cargo install`, quantifies it again.
