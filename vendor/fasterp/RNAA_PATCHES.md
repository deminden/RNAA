# RNAA maintenance of fasterp

This vendored source incorporates the published `fasterp 0.4.0` crate, from GitHub
`drbh/fasterp` revision `fd54a9672c223d9725ab04cc997b228047224227`.
The crates.io archive SHA-256 is
`dbedc62fbc2fa7030f4573402ac024eef7259001cf027a2a786af7a39e498bdf`.
RNAA reports `0.4.0+rnaa.1` to distinguish its bounded integration from the
unmodified published engine. `.cargo_vcs_info.json` identifies the upstream source;
`Cargo.toml.orig` preserves the published upstream dependency specification, while
`Cargo.toml` is the maintained integration manifest with current stable requirements.
`LICENSE.fastp` preserves the upstream notice for its fastp-derived code.

RNAA maintains additional integration changes:

- `src/native/` provides `process_paths_with_options` with explicit limits on
  decoded input, record size, records per batch, and in-flight batches.
  Paired reads remain record-balanced, CRLF is normalized and gzip input
  handles concatenated members.
- Native input decoding stays serial under its existing CPU/memory allowance.
  The published standalone CLI retains its automatic prefetch/parallel decoding;
  those extra workers are not hidden inside RNAA's bounded native API.
- RNAA enables `native` for local processing and compression. The standalone
  defaults enable `remote` as well for AWS S3 and HTTP. RNAA supplies its own
  verified readers and gzip sinks.
- Scoped workers and batch credits bound queued and reordered input, join on errors,
  and unblock on cancellation. The upstream-compatible CLI engine is included but
  RNAA continues using its bounded native path rather than silently changing engines.
- Native gzip sinks can borrow a cancellation check for the lifetime of the
  scoped write. RNAA uses it when a sink waits for output disk capacity.
- The paired writer shares a buffer for records up to 64 KiB and writes
  larger records directly from their batch slices. The single-end writer
  uses the same slices with standard partial-write handling.
- The native report collects summary counters and skips the per-position arrays
  and their parallel reduction. The standalone compatibility engine still
  produces detailed fastp reports.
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
