#!/usr/bin/env python3
"""Summarize line coverage from cargo llvm-cov's JSON export by workspace crate."""
import argparse
import json
from pathlib import Path
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()

    metadata = json.loads(subprocess.check_output(
        ["cargo", "metadata", "--locked", "--no-deps", "--format-version", "1"]
    ))
    members = set(metadata["workspace_members"])
    packages = {
        Path(package["manifest_path"]).resolve().parent: package["name"]
        for package in metadata["packages"]
        if package["id"] in members
    }
    totals = dict.fromkeys(packages.values(), (0, 0))
    report, = json.loads(args.report.read_text())["data"]
    for source in report["files"]:
        path = Path(source["filename"]).resolve()
        name = next((packages[parent] for parent in path.parents if parent in packages), None)
        if name is None:
            continue
        lines = source["summary"]["lines"]
        covered, count = totals[name]
        totals[name] = covered + lines["covered"], count + lines["count"]

    if not any(count for _, count in totals.values()):
        raise SystemExit("coverage export has no instrumented workspace lines")

    print("| Workspace crate | Covered lines | Instrumented lines | Line coverage |")
    print("| --- | ---: | ---: | ---: |")
    for name, (covered, count) in sorted(totals.items()):
        percent = f"{covered / count:.2%}" if count else "No data"
        print(f"| {name} | {covered:,} | {count:,} | {percent} |")


if __name__ == "__main__":
    main()
