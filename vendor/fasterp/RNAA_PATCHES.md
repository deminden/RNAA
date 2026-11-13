# RNAA maintenance of fasterp

This vendored source incorporates the published `fasterp 0.3.0` crate, from GitHub
`drbh/fasterp` revision `49b466227596999d81e6e535fd9fc4e45b489f0d`.
The crates.io archive SHA-256 is
`97953754cd1a90b051fd5750ef5cdbca79a78b2c4a0b80837e1ca48df07203fb`.
RNAA reports `0.3.0+rnaa.1` to distinguish its bounded integration from the
unmodified published engine. `.cargo_vcs_info.json` identifies the upstream source;
`Cargo.toml.orig` preserves the published upstream dependency specification, while
`Cargo.toml` is the maintained integration manifest with current stable requirements.
`LICENSE.fastp` preserves the upstream notice for its fastp-derived code.

RNAA maintains additional integration changes:

- `src/native/` provides `process_paths_with_options` with explicit decoded-input,
  record and in-flight batch limits. Paired reads remain record-balanced, CRLF is
  normalized and gzip input handles concatenated members.
- Native input decoding stays serial under its existing CPU/memory allowance.
  The published standalone CLI retains its automatic prefetch/parallel decoding;
  those extra workers are not hidden inside RNAA's bounded native API.
- Scoped workers and batch credits bound queued and reordered input, join on errors,
  and unblock on cancellation. The upstream-compatible CLI engine is included but
  RNAA continues using its bounded native path rather than silently changing engines.
- The newer `gzp` 2 and `ureq` 3 APIs, current stable dependency requirements and
  Rust deflate backend are retained. HTTP input streams response bodies; the upstream
  parallel libdeflate gzip encoder was adapted to `gzp` 2's writer type.
- The upstream randomized overlap test uses the current `rand` API. Root and vendor
  lockfiles are maintained separately and both must be checked after updates.

Run the local vendor gates:

```sh
cargo test --manifest-path vendor/fasterp/Cargo.toml --lib --test compatibility_v140 --locked
cargo check --manifest-path vendor/fasterp/Cargo.toml --lib --target wasm32-unknown-unknown --no-default-features --features wasm --locked
```

The upstream differential tests against an external fastp 1.4.0 executable require
that exact external tool and are separate from the self-contained compatibility suite.
Run the full RNAA workspace checks and independent scientific references as well.
