#!/usr/bin/env python3
"""Calibrate admitted memory estimates against measured peak resident memory.

Runs the correlation and module scale probes (release examples in
`crates/rnaa-stages/examples`) on synthetic matrices of increasing size,
records each process's peak resident set size, and checks for every run that

    measured peak  <=  admitted memory  <=  MULTIPLE * measured peak

where admitted memory is the probe's working estimate plus what the stage adds
to it when it reserves (`RESERVED_EXTRA`).

The peak includes the process baseline (allocator, thread stacks, binary), so
the lower bound is conservative. Exit status is non-zero if any run violates
either bound.

    cargo build --release -p rnaa-stages --example correlation_scale --example module_scale
    python3 bench/calibrate.py [--target-dir DIR] [--quick] [--json out.json]
"""
import argparse
import json
import os
import platform
import re
import subprocess
import sys

MULTIPLE = 8.0
# Memory the stage reserves on top of the probe's reported working estimate:
# correlation adds a fixed 64 MiB process allowance
# (crates/rnaa/src/analysis/corr_execution.rs); modules reserve the plan as is.
RESERVED_EXTRA = {"correlation_scale": 64 * 2**20, "module_scale": 0}

# (example, genes, samples, k or top, block_rows, threads, method)
FULL = [
    ("correlation_scale", 2000, 50, 20, 64, 4, "pearson"),
    ("correlation_scale", 8000, 100, 20, 64, 4, "pearson"),
    ("correlation_scale", 20000, 500, 20, 64, 8, "pearson"),
    ("correlation_scale", 8000, 100, 20, 64, 4, "spearman"),
    ("correlation_scale", 8000, 100, 20, 64, 4, "bicor"),
    ("correlation_scale", 1500, 30, 20, 64, 4, "kendall"),
    ("module_scale", 2000, 30, 10, 64, 4, "spearman"),
    ("module_scale", 8000, 50, 10, 64, 4, "spearman"),
]
QUICK = [run for run in FULL if run[1] <= 2000]


def peak_bytes(stderr: str) -> int:
    if platform.system() == "Darwin":
        match = re.search(r"(\d+)\s+maximum resident set size", stderr)
        return int(match.group(1))
    match = re.search(r"Maximum resident set size \(kbytes\): (\d+)", stderr)
    return int(match.group(1)) * 1024


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--target-dir", default=os.environ.get("CARGO_TARGET_DIR", "target"))
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--json")
    args = parser.parse_args()
    time_flag = "-l" if platform.system() == "Darwin" else "-v"
    results, failed = [], False
    for example, genes, samples, k, block, threads, method in QUICK if args.quick else FULL:
        binary = os.path.join(args.target_dir, "release", "examples", example)
        argv = ["/usr/bin/time", time_flag, binary, str(genes), str(samples), str(k), str(block), str(threads), method]
        run = subprocess.run(argv, capture_output=True, text=True, check=True)
        report = json.loads(run.stdout)
        estimate = report["resource_estimate"]["working_bytes"] + RESERVED_EXTRA[example]
        peak = peak_bytes(run.stderr)
        ratio = estimate / peak
        ok = peak <= estimate <= MULTIPLE * peak
        failed |= not ok
        row = {
            "probe": example, "method": method, "genes": genes, "samples": samples,
            "threads": threads, "estimate_bytes": estimate, "peak_bytes": peak,
            "ratio": round(ratio, 2), "ok": ok,
        }
        results.append(row)
        print(f"{example:18} {method:9} {genes:6}x{samples:<4} admitted {estimate / 2**20:8.1f} MiB  "
              f"peak {peak / 2**20:8.1f} MiB  ratio {ratio:5.2f}  {'ok' if ok else 'OUT OF BOUNDS'}")
    if args.json:
        with open(args.json, "w") as handle:
            json.dump({"multiple": MULTIPLE, "machine": platform.platform(), "runs": results}, handle, indent=2)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
