# Dependency qualification

RNAA 0.5.0 uses rsdeseq2 0.8.0, Kallistors 0.6.4 and hdf5-pure 0.48.0.
The [0.5.0 dependency audit](2026-12-02-0.5.0.json) checked 68 direct
registry requirements and the pinned Git dependency. The
[scientific verification](../scientific/README.md) documents the
rsdeseq2 upgrade and its reference versions.

Use the lockfile to build the tested dependency graph. Run the audit from the
repository root and retain its output with the candidate evidence.

```sh
mkdir -p target/release-evidence
python3 scripts/check_dependencies.py --write-report target/release-evidence/dependency-audit.json
```

The release packager records the resolved runtime and build dependencies and
includes their license notices. [Release procedure](../../docs/releasing.md)
