# Dependency qualification

RNAA 0.10.0 uses rsdeseq2 0.13.0, Kallistors 0.9.1, rsra 0.1.0, fasterp 0.4.0, mincorr 0.5.0,
rsfgsea 0.5.1 and hdf5-pure 0.48.0, all from crates.io.
The [0.10.0 dependency audit](2026-12-27-0.10.0.json) checked 42 direct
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
