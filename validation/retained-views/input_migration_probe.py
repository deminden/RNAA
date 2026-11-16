#!/usr/bin/env python3
"""Migrate real-SRA private inputs after the fresh native qualification passes.

These originals were produced by the current independently identified executable,
not the historical published release. No extraction or fitting is repeated.
"""
import argparse
from contextlib import closing
import datetime
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sqlite3
import stat
import subprocess


def digest(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def save(path, value):
    with Path(path).open("x") as stream:
        json.dump(value, stream, indent=2, sort_keys=True)
        stream.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["repo", "qualification-prefix", "build-receipt", "prefix"]:
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    prefix = args.prefix.resolve()
    assert not any(prefix.parent.glob(prefix.name + "*")), "Preserve the earlier migration attempt"
    report_path = Path(str(args.qualification_prefix) + "-verification.json")
    report = json.loads(report_path.read_text())
    build = json.loads(args.build_receipt.read_text())
    binary = Path(build["binary"])
    assert build["source_unchanged"] and digest(binary) == build["binary_sha256"] == report["binary_sha256"]
    assert report["build_receipt_sha256"] == digest(args.build_receipt)
    assert len(report["cases"]) == 12 and len(report["historical_migration"]) == 2
    assert all(check["exit"] == 0 for check in report["checks"])
    spec = importlib.util.spec_from_file_location("retained_probe", args.repo / "validation/retained-views/probe.py")
    probe = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(probe)
    env = os.environ.copy()
    env.pop("RNAA_SHARED_ROOT", None)
    checks, cases = [], []
    for name, expected_files in [("sra-single", 3), ("sra-paired", 5)]:
        expected = next(c for c in report["cases"] if c["case"] == name and c["route"] == "private")
        root = Path(str(args.qualification_prefix) + "-" + name + "-private").resolve(strict=True)
        project = probe.attach(binary, root)

        def run(label, arguments):
            out = Path(str(prefix) + "-" + name + "-" + label + ".stdout.log")
            err = Path(str(prefix) + "-" + name + "-" + label + ".stderr.log")
            with out.open("x") as stdout, err.open("x") as stderr:
                result = subprocess.run([str(binary), "--root", str(root), *map(str, arguments)],
                                        env=env, stdout=stdout, stderr=stderr, timeout=180)
            checks.append(dict(case=name, check=label, exit=result.returncode,
                               stdout_sha256=digest(out), stderr_sha256=digest(err)))
            assert result.returncode == 0, f"Migration command failed: {out}, {err}"
            print(name + ": " + label + " passed", flush=True)
            return out.read_text()

        for group, value in expected["science"].items():
            generation = project.head(group)
            assert project.rows("SELECT request_sha256 FROM artifact_generations WHERE generation_id=?", (generation,)) == [(value["request"],)]
            actual = {r["kind"]: r["checksum"] for r in project.outputs(group) if r["kind"] in value["files"]}
            assert actual == value["files"]
        original = probe.normalized(probe.frozen(project))
        files = {r["path"]: r["checksum"] for group, subject, _ in project.heads()
                 for r in project.outputs(group, subject)}
        assert all(digest(path) == value for path, value in files.items())
        save(str(prefix) + "-" + name + "-original.json", dict(scientific=original, files=files))
        store = Path(str(prefix) + "-" + name + "-store")
        migrated = []
        for group, count in [("download", 1), ("extract", 2 if name == "sra-paired" else 1),
                             ("preprocess", 2 if name == "sra-paired" else 1)]:
            arguments = ["storage", "--shared-root", store, "migrate-views", "--generation", project.head(group)]
            preview = json.loads(run(group + "-preview", arguments))
            assert len(preview["entries"]) == count and probe.normalized(probe.frozen(project)) == original
            applied = json.loads(run(group + "-apply", [*arguments, "--apply"]))
            assert len(applied["entries"]) == count
            for entry in applied["entries"]:
                path, shared = Path(entry["path"]), Path(entry["shared_path"])
                m, g = path.lstat(), shared.lstat()
                assert stat.S_ISREG(m.st_mode) and stat.S_ISREG(g.st_mode)
                assert m.st_nlink == g.st_nlink == 1 and not (m.st_mode | g.st_mode) & 0o222
                assert (m.st_dev, m.st_ino) != (g.st_dev, g.st_ino)
                assert digest(path) == files[str(path)] == digest(shared)
            repeat = json.loads(run(group + "-repeat", [*arguments, "--apply"]))
            assert len(repeat["entries"]) == count and all(e["action"] == "already_shared" for e in repeat["entries"])
            migrated.extend(applied["entries"])
        assert len(migrated) == expected_files
        gc = json.loads(run("global-gc", ["storage", "--shared-root", store, "gc", "--apply", "--purge-expired", "--trash-days", "0"]))
        assert not gc["errors"]
        run("quant-lineage", ["lineage", "--group", "quant", "--subject", "RUN1", "--verify"])
        attempts = project.rows("SELECT attempt_id,state FROM job_attempts ORDER BY attempt_id")
        run("reuse-with-server-stopped", ["quant"])
        assert project.rows("SELECT attempt_id,state FROM job_attempts ORDER BY attempt_id") == attempts
        assert probe.normalized(probe.frozen(project)) == original
        assert all(digest(path) == value for path, value in files.items())
        with closing(sqlite3.connect((root / "pool/reservations.sqlite").as_uri() + "?mode=ro", uri=True)) as db:
            assert db.execute("SELECT COUNT(*) FROM reservations").fetchone() == (0,)
        cases.append(dict(case=name, migrated_files=len(migrated), original_payload_files_preserved=len(files),
                          source_producer="current qualified optimized executable", original_scientific_rows_requests_heads_registries_seals_unchanged=True,
                          repeated_migration_and_count_reuse_without_new_attempts=True, final_live_pool_reservations=0))
    save(str(prefix) + "-verification.json", dict(checked_at_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
         binary_sha256=digest(binary), build_receipt_sha256=digest(args.build_receipt), fresh_qualification_sha256=digest(report_path),
         source_manifest_sha256=build["source_manifest_sha256"], driver_sha256=digest(__file__), cases=cases, checks=checks,
         scope="Byte-preserving retained migration of actual current native SRA archive/extracted/trimmed payloads. Authentic historical FASTQ migration is separate in the primary qualification. No extraction/refitting, original pruning, complete source-independent authority, scale, power-loss or full-plan completion claimed."))


if __name__ == "__main__":
    main()
