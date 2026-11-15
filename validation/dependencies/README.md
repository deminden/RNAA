# Dependency evidence

[The 0.3.1 audit from 2026-11-04](2026-11-04-0.3.1.json) records the direct registry
dependency review for the workspace and vendored preprocessing library. It is a
historical record, not a guarantee that versions remain current or a security audit.

[The 2026-11-13 audit](2026-11-13-stable.json) records the `rsdeseq2 0.5.0` and
`fasterp 0.3.0` update. It covers 55 registry packages across 64 direct requirements
in the workspace and the vendored library, including optional and development
requirements. Both maintained lockfiles are hashed. Some transitive copies remain
older where an upstream dependency requires them; for example, `kallistors 0.6.0`
requires `hdf5-pure 0.47`, while RNAA's own readers use 0.48. Those incompatible
requirements are preserved explicitly.

[The 2026-11-15 audit](2026-11-15-stable.json) records the next refresh:
`rusqlite 0.43.0` and `rand 0.10.4`, with compatible workspace updates to
`brotli 9.1.3`, `brotli-decompressor 6.3.2` and `voracious_radix_sort 1.2.1`.
All 55 direct registry crates remain current across 64 requirements. The two maintained lockfiles have new
hashes; the earlier reports remain historical. The `rsdeseq2 0.5.0` and bounded
published `fasterp 0.3.0` integrations stay in place. Vendored engine source has
not been refactored for this refresh.

The vendored default unit suite also includes two upstream opt-in performance
benchmarks (`fqdeflate::corpus::corpus` and `pgzip::tests::pgzip_throughput`), marked
ignored by upstream and requiring external corpus paths. They are separate from
the self-contained preprocessing/compatibility checks and independent scientific
comparisons. See the [vendor patch notes](../../vendor/fasterp/RNAA_PATCHES.md).

Run a fresh audit after changing either lockfile, using Python 3.11 or newer:

```sh
python3 scripts/check_dependencies.py --write-report target/dependency-audit.json
```

The audit checks stable registry releases, direct requirements and resolved versions.
Network failures are reported as failures, not treated as current evidence. Upstream
constraints can retain older transitive versions. Run the workspace checks in the
[release guide](../../docs/releasing.md) after dependency updates.
