#!/usr/bin/env python3
"""Qualify owned library publication and cache reuse against pinned public data.

Uses an explicitly seeded download generation, not the normal CLI scheduler.
All generated projects/logs remain under the supplied fresh prefix. Output JSON
contains content witnesses and observations, never local directory paths.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sqlite3
import subprocess
import sys
from urllib.parse import urlparse


def sha(path):
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for chunk in iter(lambda: stream.read(65536), b""):
            digest.update(chunk)
        return digest.hexdigest()


def catalog(root, sql):
    assert (root / "state.sqlite").is_file()
    db = sqlite3.connect(root / "state.sqlite")
    try:
        db.execute("pragma query_only=on")
        return db.execute(sql).fetchall()
    finally:
        db.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("benchmark", type=Path)
    parser.add_argument("tool", type=Path)
    parser.add_argument("data", type=Path)
    parser.add_argument("prefix", type=Path)
    args = parser.parse_args()
    evidence = json.loads(Path(__file__).with_name("qualification.json").read_text())
    report = {"tool_sha256": sha(args.tool), "benchmark_binary_sha256": sha(args.benchmark), "cases": {}}
    for case in ("single", "paired", "negative"):
        source = evidence["cases"][case]
        archive = args.data / (source["accession"] + ".sra")
        assert archive.stat().st_size == source["archive"]["bytes"]
        assert sha(archive) == source["archive"]["sha256"]
        root = Path(str(args.prefix) + "-" + case).resolve()
        assert not root.exists(), "use a fresh project prefix"
        command = [str(args.benchmark.resolve()), "archive", "extract", str(args.tool.resolve()),
                   str(archive.resolve()), str(root), "paired" if case == "paired" else "single"]
        first = subprocess.run(command, capture_output=True, text=True, timeout=180)
        Path(str(root) + ".log").write_text(first.stdout + first.stderr)
        if case == "negative":
            assert first.returncode != 0 and "Phred+33" in first.stderr
            assert catalog(root, "select count(*) from generation_heads where output_group='extract'") == [(0,)]
            assert catalog(root, "select state from runs where run_accession='RUN1'") == [("EXTRACT_FAILED",)]
            report["negative"] = {"unsupported_quality_refused": True, "extraction_head_published": False,
                                  "run_state": "EXTRACT_FAILED", "exit_code": first.returncode}
            continue
        assert first.returncode == 0, first.stderr
        result = json.loads(first.stdout)
        assert result["download_verified"] and result["run_state"] == "VERIFIED"
        assert result["job_state"] == "SUCCEEDED"
        assert len(result["lineage"]["dependencies"]) == 1
        assert result["lineage"]["dependencies"][0]["input"]["kind"] == "SRA"
        files = [file for file in result["outputs"] if file["kind"].startswith("FASTQ")]
        files.sort(key=lambda file: file["kind"])
        manifest = next(file for file in result["outputs"] if file["kind"] == "MANIFEST")
        decoded = json.loads(Path(manifest["path"]).read_text())
        assert decoded["request"]["engines"]["xsra_executable_sha256"] == report["tool_sha256"]
        ena = [args.data / ("ena-" + Path(urlparse(file["url"]).path).name) for file in source["ena_files"]]
        comparison = subprocess.run([
            sys.executable, str(Path(__file__).with_name("compare.py")),
            "--normalized", *[file["path"] for file in files],
            "--ena", *map(str, ena), "--md5", *[file["gzip_md5"] for file in source["ena_files"]],
            "--reads", "430" if case == "paired" else "672164",
        ], capture_output=True, text=True, timeout=180)
        assert comparison.returncode == 0, comparison.stderr
        matched = json.loads(comparison.stdout)
        assert len(files) == len(matched["files"])
        for file, verified in zip(files, matched["files"]):
            assert file["checksum"] == verified["normalized_sha256"] and verified["sequence_quality_match"]
        second = subprocess.run(command, capture_output=True, text=True, timeout=180)
        assert second.returncode == 0, second.stderr
        reused = json.loads(second.stdout)
        assert reused["generation"] == result["generation"]
        assert catalog(root, "select count(*) from artifact_generations where output_group='extract' and state='COMMITTED'") == [(1,)]
        assert catalog(root, "select count(*) from job_attempts where stage='extract' and state='SUCCEEDED'") == [(2,)]
        assert not (root / "extract").exists()
        report["cases"][case] = {
            "request_sha256": result["generation"]["request_sha256"],
            "execution": decoded["execution"], "ena_comparison": matched,
            "outputs": [{"kind": file["kind"], "bytes": file["bytes"], "sha256": file["checksum"]} for file in files],
            "separate_verified_archive_producer": True, "archive_dependency_count": 1,
            "second_attempt_reused_original_generation": True,
            "project_root_output_leaked": False, "successful_extraction_attempts": 2,
        }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
