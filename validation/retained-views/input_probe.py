#!/usr/bin/env python3
"""Qualify fresh input views and authentic published-producer read migration.

Resolved descriptors and small synthetic references are explicit fixture inputs.
This exercises real native producers, not live metadata lookup or biological scale.
All outputs are create-only, and pre-existing input projects are read-only sources.
"""
import argparse
from contextlib import closing
import datetime
import fcntl
import gzip
import hashlib
import http.server
import importlib.util
import json
import os
from pathlib import Path
import platform
import signal
import sqlite3
import stat
import subprocess
import threading
import time

READS = {"FastqSingle", "FastqR1", "FastqR2", "FastqTrimmedSingle",
         "FastqTrimmedR1", "FastqTrimmedR2", "Sra"}


def digest(path, algorithm="sha256"):
    result = hashlib.new(algorithm)
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def save(path, value):
    with Path(path).open("x") as stream:
        json.dump(value, stream, indent=2, sort_keys=True)
        stream.write("\n")


def query(path, sql, args=()):
    with closing(sqlite3.connect(Path(path).as_uri() + "?mode=ro", uri=True)) as db:
        db.execute("PRAGMA query_only=ON")
        return db.execute(sql, args).fetchall()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["repo", "binary", "build-receipt", "producer-oracle", "tool", "fixtures", "prefix"]:
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    prefix = args.prefix.resolve()
    assert not any(prefix.parent.glob(prefix.name + "*")), "Preserve the earlier qualification attempt"
    args.binary = args.binary.resolve(strict=True)
    fixture = json.loads(args.fixtures.read_text())
    build = json.loads(args.build_receipt.read_text())
    producer = json.loads(args.producer_oracle.read_text())["producer"]
    old = Path(producer["published_binary"])
    assert producer["producer_type"] == "authentic published 0.3.1 release binary"
    assert digest(old) == producer["binary_sha256"]
    assert digest(args.binary) == build["binary_sha256"] and build["source_unchanged"]
    expected_tool = {"Darwin": "bd71c94011eb223a7ea60a3abf358758900f63c97dc2212cb781f38d1bcd8cc9",
                     "Linux": "38d21fed0f10f90715ab6fe37849e4a4dd0255f2072fbad78fb63f76ce3313b0"}
    assert digest(args.tool) == expected_tool[platform.system()]
    spec = importlib.util.spec_from_file_location("retained_probe", args.repo / "validation/retained-views/probe.py")
    probe = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(probe)
    w = probe.w
    cases = fixture["cases"]
    assert {c["name"] for c in cases} == {"fastq-single", "fastq-paired", "sra-single", "sra-paired"}
    inputs = {}
    for case in cases:
        for entry in case["files"] + case.get("ena", []):
            path = Path(entry["path"])
            assert path.stat().st_size == entry["bytes"] and digest(path) == entry["sha256"]
            assert digest(path, "md5") == entry["md5"]
            inputs[str(path)] = entry["sha256"]
    # Record the acceptance contract before any producer is invoked.
    save(str(prefix) + "-acceptance.json", dict(
        cases=[c["name"] for c in cases], binary_sha256=digest(args.binary),
        build_receipt_sha256=digest(args.build_receipt), fixture_sha256=digest(args.fixtures),
        independent_sequences_and_qualities=True, fresh_private_and_two_shared_projects=True,
        exact_per_platform_scientific_keys_and_hdf5=True, read_only_independent_inodes=True,
        metadata_private=True, one_cpu_trimmed_publication=True,
        actual_download_sigkill_at_blob_wait=True, zero_cpu_wait_memory_limit_bytes=4 * 1024 * 1024,
        real_lease_expiry_without_clock_or_catalog_edits=True,
        trash_restore_verified_purge_exact_owner_release=True,
        authentic_published_single_and_paired_raw_trimmed_migration=True,
        all_original_scientific_rows_requests_seals_unchanged=True,
        scope=fixture["scope"]))
    requests = []
    served = {"/" + c["name"] + "/" + e["basename"]: Path(e["path"])
              for c in cases for e in c["files"]}

    class Handler(http.server.BaseHTTPRequestHandler):
        def log_message(self, *unused):
            pass

        def serve(self, body):
            requests.append((self.command, self.path))
            path = served.get(self.path)
            if path is None:
                self.send_error(404)
                return
            self.send_response(200)
            self.send_header("Content-Length", str(path.stat().st_size))
            self.send_header("ETag", '"' + digest(path) + '"')
            self.end_headers()
            if body:
                with path.open("rb") as stream:
                    for block in iter(lambda: stream.read(64 * 1024), b""):
                        self.wfile.write(block)

        def do_HEAD(self):
            self.serve(False)

        def do_GET(self):
            self.serve(True)

    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    env = os.environ.copy()
    env.pop("RNAA_SHARED_ROOT", None)
    checks = []

    class Project(w.Project):
        def step(self, name, *arguments, ok=True, timeout=600):
            out = Path(str(self.root) + "." + name + ".stdout.log")
            err = Path(str(self.root) + "." + name + ".stderr.log")
            started = time.monotonic()
            with out.open("x") as stdout, err.open("x") as stderr:
                result = subprocess.run([str(self.binary), "--root", str(self.root), *map(str, arguments)],
                                        env=env, stdout=stdout, stderr=stderr, timeout=timeout)
            checks.append(dict(project=self.root.name, name=name, exit=result.returncode,
                               seconds=time.monotonic() - started, stdout_sha256=digest(out), stderr_sha256=digest(err)))
            assert (result.returncode == 0) == ok, f"Native command failed: {out}, {err}"
            print(self.root.name + ": " + name + " passed", flush=True)
            self.logs[name] = digest(out)
            return subprocess.CompletedProcess(arguments, result.returncode, out.read_text(), err.read_text())

    def new(case, route, executable, store):
        project = Project(executable, Path(str(prefix) + "-" + case["name"] + "-" + route))
        cdna, gtf = project.root / "source.fa", project.root / "source.gtf"
        cdna.write_text(">tx1\n" + case["sequence"] + "\n")
        gtf.write_text('chr1\tqualification\ttranscript\t1\t' + str(len(case["sequence"])) +
                       '\t.\t+\t.\tgene_id "G1"; transcript_id "tx1"; gene_name "Gene1";\n')
        settings = [("refs", "custom_cdna", str(cdna)), ("refs", "custom_gtf", str(gtf)),
                    ("refs", "index_threads", 1), ("resources", "cpu_threads", 3),
                    ("resources", "memory_mb", 2048), ("resources", "disk_headroom_mb", 0),
                    ("resources", "pool_root", str(project.root / "pool")),
                    ("storage", "shared_root", str(store) if store else ""),
                    ("quant", "preprocess", not case["public_archive"]),
                    ("quant", "preprocess_threads", 1), ("quant", "fastq_retention", "both"),
                    ("quant", "worker_budget", 3), ("quant", "workers", 1), ("quant", "threads", 1),
                    ("download", "prefer", "sra" if case["public_archive"] else "fastq")]
        if executable == args.binary:
            settings.append(("extract", "executable", str(args.tool)))
        project.configure(settings)
        files = [dict(url=f'http://127.0.0.1:{server.server_port}/{case["name"]}/{e["basename"]}',
                      md5=e["md5"], bytes=e["bytes"], kind=e["kind"], basename=e["basename"])
                 for e in case["files"]]
        with closing(sqlite3.connect(project.root / "state.sqlite")) as db:
            identity = db.execute("SELECT project_id FROM projects").fetchone()[0]
            db.execute("INSERT INTO runs(project_id,study_accession,run_accession,library_layout,urls_json,"
                       "md5_json,bytes_json,remote_files_json,metadata_json,state,updated_at) "
                       "VALUES(?,?,?,?,?,?,?,?,?,?,?)", (identity, "qualification", "RUN1",
                       "PAIRED" if case["paired"] else "SINGLE", json.dumps([e["url"] for e in files]),
                       json.dumps([e["md5"] for e in files]), json.dumps([e["bytes"] for e in files]),
                       json.dumps(files), "{}", "RESOLVED", "qualification"))
            db.commit()
        return project

    def empty_pool(project):
        assert query(project.root / "pool/reservations.sqlite", "SELECT COUNT(*) FROM reservations") == [(0,)]

    def outputs(project):
        return [(group, record) for group, subject, _ in project.heads()
                for record in project.outputs(group, subject)]

    def inputs_state(project, shared):
        result = {}
        for group, record in outputs(project):
            if group not in {"download", "extract", "preprocess"}:
                continue
            p = Path(record["path"])
            assert digest(p) == record["checksum"]
            if record["kind"] not in READS:
                assert not record.get("blob_id") and not record.get("shared_path")
                continue
            m = p.lstat()
            assert stat.S_ISREG(m.st_mode) and m.st_nlink == 1
            if shared:
                g = Path(record["shared_path"])
                gm = g.lstat()
                assert record["blob_id"] == "sha256:" + record["checksum"] and digest(g) == record["checksum"]
                assert stat.S_ISREG(gm.st_mode) and gm.st_nlink == 1
                assert not m.st_mode & 0o222 and not gm.st_mode & 0o222
                assert (m.st_dev, m.st_ino) != (gm.st_dev, gm.st_ino)
            else:
                assert not record.get("blob_id") and not record.get("shared_path")
            result[(group, record["kind"])] = record
        return result

    def scientific(project):
        result = {}
        for group, subject, generation in project.heads():
            if group not in {"download", "extract", "preprocess", "quant"}:
                continue
            request = project.rows("SELECT request_sha256 FROM artifact_generations WHERE generation_id=?", (generation,))[0][0]
            files = {r["kind"]: r["checksum"] for r in project.outputs(group, subject)
                     if r["kind"] in READS | {"QuantAbundanceH5"}}
            result[group] = dict(request=request, files=files)
        return result

    def compare_ena(project, case):
        records = sorted([r for r in project.outputs("extract") if r["kind"] in READS], key=lambda r: r["kind"])
        assert len(records) == len(case["ena"])
        count = 0
        for actual, expected in zip(records, case["ena"]):
            count = 0
            with Path(actual["path"]).open("rb") as left, gzip.open(expected["path"], "rb") as right:
                while True:
                    a = [left.readline(1024 * 1024 + 1) for _ in range(4)]
                    b = [right.readline(1024 * 1024 + 1) for _ in range(4)]
                    assert all(len(line) <= 1024 * 1024 for line in a + b)
                    if not a[0] or not b[0]:
                        assert not any(a) and not any(b)
                        break
                    assert all(line.endswith(b"\n") for line in a + b)
                    assert a[1].rstrip(b"\r\n") == b[1].rstrip(b"\r\n")
                    assert a[3].rstrip(b"\r\n") == b[3].rstrip(b"\r\n")
                    count += 1
            assert count == case["expected_records"]
        return dict(records_per_mate=count, files=len(records), every_sequence_quality_matches_pinned_ena=True)

    def owners(store):
        return query(store / "catalog.sqlite3", "SELECT COUNT(*) FROM owners")[0][0]

    def gc(project, store, name):
        result = project.step(name, "storage", "--shared-root", store, "gc", "--apply", "--purge-expired", "--trash-days", "0")
        assert not json.loads(result.stdout)["errors"]

    def interrupted_download(project, case, store):
        project.step("open-empty-store", "storage", "--shared-root", store, "status")
        sha = case["files"][0]["sha256"]
        log = Path(str(project.root) + ".killed-download.log")
        with (store / ".locks" / (sha + ".lock")).open("a+b") as lock, log.open("x") as stream:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            child = subprocess.Popen([str(args.binary), "--root", str(project.root), "download"], env=env, stdout=stream, stderr=subprocess.STDOUT)
            try:
                deadline = time.monotonic() + 120
                while not project.rows("SELECT 1 FROM events WHERE message='input publication waiting' LIMIT 1"):
                    assert child.poll() is None and time.monotonic() < deadline, "No actual blob-wait checkpoint"
                    time.sleep(0.025)
                # Freeze an actual waiting control frame. A retry can briefly
                # readmit inspection CPU between failed nonblocking blob locks.
                while True:
                    assert child.poll() is None and time.monotonic() < deadline
                    os.kill(child.pid, signal.SIGSTOP)
                    waited, status = os.waitpid(child.pid, os.WUNTRACED)
                    assert waited == child.pid and os.WIFSTOPPED(status)
                    descriptors = [json.loads(r[0]) for r in query(project.root / "pool/reservations.sqlite", "SELECT descriptor_json FROM reservations")]
                    if descriptors and sum(d["requested"]["cpu_threads"] for d in descriptors) == 0:
                        break
                    os.kill(child.pid, signal.SIGCONT)
                    time.sleep(0.005)
                assert sum(d["requested"]["memory_bytes"] for d in descriptors) < 4 * 1024 * 1024
                assert not project.rows("SELECT 1 FROM generation_heads WHERE output_group='download'")
                assert query(store / "catalog.sqlite3", "SELECT COUNT(*) FROM blob_copies") == [(0,)]
                assert query(store / "catalog.sqlite3", "SELECT COUNT(*) FROM owners") == [(0,)]
                child.kill()
                assert child.wait() == -signal.SIGKILL
            finally:
                if child.poll() is None:
                    child.kill()
                    child.wait()
        killed, lease = project.rows("SELECT attempt_id,lease_expires_ms FROM job_attempts WHERE stage='download' AND state='RUNNING'")[0]
        waited = time.monotonic()
        print(project.root.name + ": real download SIGKILL observed; waiting for its actual lease expiry", flush=True)
        while time.time() * 1000 <= lease:
            time.sleep(min(1, max(0.01, (lease - time.time() * 1000) / 1000)))
        project.step("real-lease-download-retry", "download")
        assert project.rows("SELECT state FROM job_attempts WHERE attempt_id=?", (killed,))[0][0] != "SUCCEEDED"
        return dict(actual_sigkill=True, killed_attempt=killed, wait_claims=descriptors,
                    real_lease_wait_seconds=time.monotonic() - waited, no_global_bytes_or_owners_before_all_locks=True,
                    prior_download_head_absent=True, lease_and_clock_unmodified=True, log_sha256=digest(log))

    all_projects, results, historical = [], [], []
    try:
        for case in cases:
            store = Path(str(prefix) + "-" + case["name"] + "-store")
            expected = None
            projects = []
            for route in ["private", "shared-a", "shared-b"]:
                project = new(case, route, args.binary, None if route == "private" else store)
                all_projects.append(project)
                crash = interrupted_download(project, case, store) if case["name"] == "sra-single" and route == "shared-a" else None
                if not crash:
                    project.step("download", "download")
                if case["public_archive"]:
                    project.step("native-extraction-untrimmed-counts", "quant")
                    ena = compare_ena(project, case)
                else:
                    ena = None
                project.configure([("resources", "cpu_threads", 1), ("quant", "worker_budget", 1), ("quant", "preprocess", True)])
                project.step("one-cpu-trimming-counts", "quant")
                actual = scientific(project)
                if expected is None:
                    expected = actual
                else:
                    assert actual == expected, "Sharing changed a scientific key or exact FASTQ/HDF5 value"
                reads = inputs_state(project, route != "private")
                wanted = (5 if case["paired"] else 3) if case["public_archive"] else (4 if case["paired"] else 2)
                assert len(reads) == wanted
                count = probe.native(project, "quant", "RUN1") if route != "shared-b" else {"shared_result_reuse": True}
                if route == "shared-b":
                    manifest = next(r for r in project.outputs("quant") if r["kind"] == "Manifest")
                    assert json.loads(Path(manifest["path"]).read_text())["parameters"]["execution"] == "shared_result_reuse"
                frozen = probe.normalized(probe.frozen(project))
                inodes = {r["path"]: (Path(r["path"]).stat().st_dev, Path(r["path"]).stat().st_ino) for r in reads.values()}
                seen = len(requests)
                project.step("repeat-download", "download")
                project.step("repeat-quant", "quant")
                assert probe.normalized(probe.frozen(project)) == frozen and len(requests) == seen
                assert all((Path(p).stat().st_dev, Path(p).stat().st_ino) == v for p, v in inodes.items())
                empty_pool(project)
                results.append(dict(case=case["name"], route=route, science=actual, read_files=wanted,
                                    native_count_producer=count, independent_ena=ena, interrupted_download=crash,
                                    healthy_repeat_preserved_heads_seals_inodes_no_http=True))
                projects.append((project, reads, frozen))
            project, reads, frozen = projects[-1]
            before = owners(store)
            clean = ["storage", "files", "clean", "--mode", "all", "--apply", "--trash-days", "0"]
            cleaned = json.loads(project.step("trash-inputs", *clean).stdout)
            assert not cleaned["errors"] and sum(e["state"] == "TRASHED" for e in cleaned["entries"]) == len(reads)
            trash = next(e["trash_id"] for e in cleaned["entries"] if e.get("trash_id"))
            gc(project, store, "gc-while-trashed")
            assert owners(store) == before
            project.step("restore-inputs", "storage", "files", "restore", trash)
            assert all(digest(r["path"]) == r["checksum"] for r in reads.values())
            project.step("retrash-inputs", *clean)
            purged = json.loads(project.step("purge-inputs", "storage", "files", "gc", "--apply", "--purge-expired").stdout)
            assert not purged["errors"] and sum(e["state"] == "PURGED" for e in purged["entries"]) == len(reads)
            gc(project, store, "gc-after-verified-purge")
            assert owners(store) == before - len(reads)
            heads, seen = project.heads(), len(requests)
            project.step("reuse-with-all-inputs-purged", "quant")
            assert project.heads() == heads and len(requests) == seen
            assert all(not Path(r["path"]).exists() for r in reads.values())
            assert all(digest(r["path"]) == r["checksum"] for r in projects[1][1].values())
            # Retention bookkeeping may add lawful pruning proof; scientific requests and heads stay fixed.
            results[-1]["cleanup"] = dict(files_purged=len(reads), owners_released=len(reads),
                                         restored_exact_bytes=True, peers_and_cached_counts_preserved=True)
        for case in [c for c in cases if not c["public_archive"]]:
            project = new(case, "published-0.3.1", old, None)
            all_projects.append(project)
            project.step("published-download", "download")
            project.step("published-native-trim-counts", "quant")
            original = probe.normalized(probe.frozen(project))
            files = inputs_state(project, False)
            assert len(files) == (4 if case["paired"] else 2)
            before = {r["path"]: digest(r["path"]) for _, r in outputs(project)}
            project.binary = args.binary
            store = Path(str(prefix) + "-" + case["name"] + "-retained-store")
            migrated = []
            for group in ["download", "preprocess"]:
                arguments = ["storage", "--shared-root", store, "migrate-views", "--generation", project.head(group)]
                preview = json.loads(project.step("retained-" + group + "-preview", *arguments).stdout)
                assert len(preview["entries"]) == (2 if case["paired"] else 1)
                assert probe.normalized(probe.frozen(project)) == original
                applied = json.loads(project.step("retained-" + group + "-apply", *arguments, "--apply").stdout)
                for e in applied["entries"]:
                    p, g = Path(e["path"]), Path(e["shared_path"])
                    m, gm = p.lstat(), g.lstat()
                    assert digest(p) == before[str(p)] == digest(g)
                    assert m.st_nlink == gm.st_nlink == 1 and not (m.st_mode | gm.st_mode) & 0o222
                    assert (m.st_dev, m.st_ino) != (gm.st_dev, gm.st_ino)
                repeat = json.loads(project.step("retained-" + group + "-repeat", *arguments, "--apply").stdout)
                assert all(e["action"] == "already_shared" for e in repeat["entries"])
                migrated.extend(applied["entries"])
            gc(project, store, "retained-global-gc")
            project.step("retained-quant-lineage", "lineage", "--group", "quant", "--subject", "RUN1", "--verify")
            assert probe.normalized(probe.frozen(project)) == original
            assert all(digest(p) == value for p, value in before.items())
            historical.append(dict(case=case["name"], producer=producer, migrated_files=len(migrated),
                                   original_payload_files_preserved=len(before), scientific_rows_heads_requests_seals_unchanged=True,
                                   new_fit_or_legacy_engine_equivalence_claimed=False))
        for project in all_projects:
            empty_pool(project)
        assert all(digest(p) == value for p, value in inputs.items())
        assert digest(args.binary) == build["binary_sha256"] and digest(old) == producer["binary_sha256"]
        report = dict(checked_at_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                      runtime=platform.platform(), binary_sha256=digest(args.binary),
                      build_receipt_sha256=digest(args.build_receipt), source_manifest_sha256=build["source_manifest_sha256"],
                      fixture_sha256=digest(args.fixtures), driver_sha256=digest(__file__),
                      cases=results, historical_migration=historical, checks=checks,
                      final_live_pool_reservations=0, caller_input_bytes_unchanged=True,
                      scope="Exact-source optimized native input views: fixed synthetic FASTQ and real public single/paired SRA, seeded descriptors, synthetic references, all-record pinned ENA comparison, one-CPU native trimming/count publication, private/shared parity, real blob-wait SIGKILL and lawful lease retry, verified cleanup, authentic published-0.3.1 FASTQ raw/trimmed migration. Does not qualify old SRA extraction support, live resolution, arbitrary scale, hard RSS, complete source-independent authority/pruning, physical power loss or the full original plan.")
        save(str(prefix) + "-verification.json", report)
        print("Native input qualification passed: " + str(prefix), flush=True)
    finally:
        server.shutdown()
        server.server_close()
        thread.join()


if __name__ == "__main__":
    main()
