# Dependency qualification

RNAA 0.6.3 uses rsdeseq2 0.11.0, Kallistors 0.7.1, fasterp 0.4.0, mincorr 0.4.0,
rsfgsea 0.4.0 and hdf5-pure 0.48.0, all from crates.io.
The [0.6.3 dependency audit](2026-12-24-0.6.3.json) checked 38 direct
registry requirements. The [scientific verification](../scientific/README.md)
documents the reference versions.

Use the lockfile to build the tested dependency graph. Run the audit from the
repository root and retain its output with the candidate evidence.

```sh
mkdir -p target/release-evidence
python3 scripts/check_dependencies.py --write-report target/release-evidence/dependency-audit.json
```

The release packager records the resolved runtime and build dependencies and
includes their license notices. [Release procedure](../../docs/releasing.md)
