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

The [2026-11-23 audit](2026-11-23-stable.json) records the update to
`fasterp 0.4.0+rnaa.1`, `kallistors 0.6.1` and `criterion 0.8.2`. It checks
60 registry packages across 71 direct requirements, including requirements
declared in individual workspace crates, and records the Git pin for mincorr.
On macOS ARM64, both builds produced identical decoded trimmed reads and
abundance HDF5 digests for all six paired libraries in `micro-ci`. The
quantification and DE counter gates passed with the updated dependencies.

The [later November 23 audit](2026-11-23-rsdeseq2-0.6.0.json) records
`rsdeseq2 0.6.0`, the compatible transitive `hyper 1.13.0` update and the
updated workspace lockfile. All 71 direct
requirements across 60 packages match the stable registry releases.
RNAA uses the new analysis API and records the trend selected by the engine.
The [scientific concordance report](../../review/reports/WP3-concordance.json)
contains the new airway, GTEx and yeast comparisons.

The [November 24 audit](2026-11-24-rsdeseq2-0.6.1.json) records
`rsdeseq2 0.6.1` and its three updated rcompat dependencies. All 71 direct
requirements match stable releases. The R concordance values and all 45
macOS pipeline table digests matched the 0.6.0 run.

The [later November 24 audit](2026-11-24-stable.json) checks both lockfiles
after the unused direct dependencies were removed. All 68 direct requirements
across 58 registry packages match their stable releases, including fasterp
0.4.0 and rsdeseq2 0.6.1. The exact mincorr Git revision is recorded in the audit.

The [November 25 audit](2026-11-25-stable.json) covers the rsdeseq2 0.6.2
refresh. All 68 direct requirements across 58 registry packages match their
stable releases. The shared clap requirement, workspace TOML parser, and
vendored fasterp CRC and Zstandard requirements also advanced. Cargo resolved
the latest compatible transitive packages in both lockfiles.

The [November 27 audit](2026-11-27-stable.json) confirms rsdeseq2 0.7.0
and fasterp 0.4.0. All 69 direct registry requirements across 59 packages
match their latest stable versions. The mincorr Git pin matches the
upstream tag for the published 0.4.0 release. Cargo found no compatible
updates for either lockfile.

The vendored default unit suite also includes two upstream opt-in performance
benchmarks (`fqdeflate::corpus::corpus` and `pgzip::tests::pgzip_throughput`), marked
ignored by upstream and requiring external corpus paths. They are separate from
the self-contained preprocessing/compatibility checks and independent scientific
comparisons. See the [vendor patch notes](../../vendor/fasterp/RNAA_PATCHES.md).

Run a fresh audit after changing either lockfile, using Python 3.11 or newer:

```sh
python3 scripts/check_dependencies.py --write-report target/dependency-audit.json
```

The audit checks stable registry releases, direct requirements, resolved versions,
and the upstream release tag for the mincorr pin.
Network failures are reported as failures, not treated as current evidence. Upstream
constraints can retain older transitive versions. Run the workspace checks in the
[release guide](../../docs/releasing.md) after dependency updates.
