# Linux support

RNAA targets Linux on x86-64 and ARM64. The release executables need glibc 2.28 or
newer, which RHEL 8 and 9, Debian 10, Ubuntu 20.04 and later releases have. Check
yours with `ldd --version`. The release manifest records the exact requirement.

## Build and installation

On an Ubuntu 24.04 machine with a complete workspace checkout/source archive:

```bash
sudo apt-get update
sudo apt-get install build-essential pkg-config python3 git curl ca-certificates time
# Install Rust 1.97.1 or newer using the official rustup installer.
cargo build --release --all-features --locked -p rnaa
python3 examples/offline_reference.py --binary target/release/rnaa
python3 examples/offline_reference.py --binary target/release/rnaa --automatic-resources
cargo install --locked --path crates/rnaa --root "$PWD/target/install"
python3 examples/offline_reference.py --binary target/install/bin/rnaa
```

Python 3.12 is used on Ubuntu 24.04. The executable itself does not require Python,
R or external bioinformatics tools. Building needs a C toolchain for bundled
SQLite and for zlib-ng, which fasterp 0.4.0 brings. RNAA itself, its engines and TLS are Rust.

Downloads over HTTPS need a processor with AVX2, ADX, BMI2 and AES instructions (Intel Broadwell of 2014
or AMD Zen of 2017, and later), or an ARM64 processor with AES and SHA-2 instructions. Older ones get an error that
names the missing instruction. AVX512 is used where the processor has it. (The program of release 0.13.0 stops with "Illegal instruction" on processors that have AVX512 but
not VNNI, such as the Xeon 6152; use a later one there, or `cargo install rnaa`.) They can quantify reads that are already on disk with an
[imported reference](shared-references.md).
The release report records the executable's actual dynamic dependencies; no
static-linking claim is made.
On a memory- or disk-limited build host, setting `CARGO_BUILD_JOBS=1` and
`CARGO_PROFILE_DEV_DEBUG=0 CARGO_PROFILE_TEST_DEBUG=0` reduces the resources needed
for development checks. Release executables are built on Ubuntu 24.04 and linked for
glibc 2.28 with zig (`package_candidate.py --glibc 2.28`). On still older systems,
build from source.

The automatic-resources example exercises Linux CPU/memory detection with a
private reservation pool. Pool files and catalogs must reside on a local writable
filesystem supporting locks and atomic renames. Distributed filesystem behavior
has not been qualified. Use explicit `[resources]` limits when automatic detection
does not describe the workload's assigned capacity.

## Archive and CI gates

```bash
mkdir -p target/release-evidence
python3 scripts/package_candidate.py --label 0.13.0
python3 scripts/verify_candidate.py target/release-candidates/0.13.0 --report target/release-evidence/linux-install.json
```

The verifier checks archive checksums, exact file inventories, source/executable
version agreement, source hashes and machine-specific home/temporary paths.
It installs from extracted source and runs both executables with explicit and automatically detected resources. Passing
`--install-target-dir` chooses a parent for the fresh isolated build directory. The small
offline example validates installation and reference reuse; the workspace suite
provides the broader scientific and recovery checks.

CI runs the workspace checks on Ubuntu 24.04 x86-64/ARM64 and macOS ARM64,
with a separate Ubuntu x86-64 minimum-Rust job. The exact commit must
pass CI on `main` before pushing its version tag. The tagged workflow builds
platform candidates, verifies installation and publishes release assets
after the required jobs pass. [Release procedure](releasing.md)
