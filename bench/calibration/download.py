"""Downloads from a loopback server."""
import sqlite3
import gzip
import random
import tempfile
import json
import os
from contextlib import closing
from datetime import datetime, timezone
from functools import partial
from hashlib import md5, sha256, shake_256
from itertools import product
from pathlib import Path

import run as runner
from calibration.common import (
    ASYMMETRIC_HEADER_BYTES,
    QuietOrigin,
    ReservationRss,
    clear_reservation_peaks,
    digest_file,
    instrument_memory,
    loopback_origin,
    measure,
    record_release_samples,
    reservation_peaks,
    rewrite_settings,
    sampled_memory_runs,
    verify_published_files,
    verify_sampled_reservation,
)


class InterruptedArchiveOrigin(QuietOrigin):
    def __init__(self, *args, prefix, requests, **kwargs):
        self.prefix = prefix
        self.requests = requests
        super().__init__(*args, **kwargs)

    def do_GET(self):
        validator = '"fixture"'
        received = (self.headers.get("Range"), self.headers.get("If-Range"))
        self.requests.append(received)
        archive = Path(self.directory) / "archive.sra"
        total = archive.stat().st_size
        if received == (None, None):
            start, remaining = 0, self.prefix
            self.send_response(200)
        elif received == (f"bytes={self.prefix}-", validator):
            start = self.prefix
            remaining = total - start
            self.send_response(206)
            self.send_header("Content-Range", f"bytes {start}-{total - 1}/{total}")
        else:
            self.send_error(416)
            return
        # The first response advertises the complete size and ends early.
        self.send_header("Content-Length", str(total - start))
        self.send_header("ETag", validator)
        self.end_headers()
        with archive.open("rb") as body:
            body.seek(start)
            block = 64 * 1024
            for offset in range(0, remaining, block):
                self.wfile.write(body.read(min(remaining - offset, block)))


def download_source(path, base_url, kind):
    return {"url": f"{base_url}/{path.name}", "basename": path.name,
            "bytes": path.stat().st_size, "md5": digest_file(path, md5(usedforsecurity=False)),
            "kind": kind}


def download_sources(origin, base_url, fragments, mates, read_length, lanes=1):
    sources = []
    quality = b"I" * read_length + b"\n"
    for lane, mate in product(range(lanes), range(1, mates + 1)):
        path = origin / f"L{lane:03}_R{mate}.fastq.gz"
        rng = random.Random(lane * mates + mate)
        with path.open("wb") as output, gzip.GzipFile(filename="", mode="wb", fileobj=output,
                                                       compresslevel=1, mtime=0) as fastq:
            for read in range(fragments):
                sequence = "".join(rng.choices("ACGT", k=read_length))
                fastq.write(f"@r{read}/{mate}\n{sequence}\n+\n".encode())
                fastq.write(quality)
        sources.append(download_source(path, base_url, f"FastqR{mate}" if mates == 2 else "Fastq"))
    return sources


def prepare_download(binary, project, sources, shared=None, *, config_overrides=None):
    command = [binary, "--root", project]
    runner.run([*command, "init"])
    pool = project / "pool" / "reservations.sqlite"
    settings = {"pool_root": json.dumps(str(pool.parent)), "cpu_threads": "1",
                "memory_mb": "1024", "disk_headroom_mb": "64"}
    settings.update(config_overrides or {})
    if shared:
        settings["shared_root"] = json.dumps(str(shared))
    rewrite_settings(project / "rnaa.toml", settings)
    instrument_memory(pool)
    with closing(sqlite3.connect(project / "state.sqlite")) as catalog, catalog:
        catalog.execute("""
            INSERT INTO runs (project_id, study_accession, run_accession, library_layout,
                remote_files_json, state, updated_at)
            SELECT project_id, 'STUDY', 'RUN1', ?, ?, 'RESOLVED', ? FROM projects
        """, ("PAIRED" if any(source["kind"] == "FastqR1" for source in sources) else "SINGLE",
              json.dumps(sources), datetime.now(timezone.utc).isoformat()))
    return command, pool


def measure_download(command, pool, project, expected, shared, *,
                     sampled_phase=None, cached=False, samplers=()):
    metrics_path = project / "download-metrics.json"
    args = [*command, "--metrics-json", metrics_path]
    log = project / "download-calibration.log"
    trace = bool(samplers)
    if trace:
        args.extend(("--log-file", log))
    if sampled_phase:
        samplers = [ReservationRss(pool, sampled_phase, active_cpu=True)]
    _, wall, peak = measure([*args, "download", "--concurrency", "1"], samplers, trace=trace)
    verify_published_files(project, "kind LIKE 'FASTQ%' OR kind='SRA'", expected, shared, "download")
    claims = reservation_peaks(pool)
    common = {"download.verify", "download.publication"}
    transfer = {"download.transfer_scan", "download.transfer"}
    if not common <= claims.keys() or (transfer & claims.keys()) != (set() if cached else transfer):
        raise RuntimeError(f"download calibration observed unexpected admission phases: {sorted(claims)}")
    estimate = max(claims.values())
    extra = {
        "phase_max_admitted_bytes": claims, "seconds": round(wall, 3),
        "payload_sha256": {name: checksum for name, (_, checksum) in expected.items()},
        "counters": json.loads(metrics_path.read_text())["metrics"]["counters"],
    }
    if sampled_phase:
        sampler, = samplers
        verify_sampled_reservation(sampler, claims.get(sampled_phase, 0), "download")
        extra.update(phase=sampled_phase, rss_samples=sampler.samples,
                     uncovered_rss_samples=sampler.uncovered_samples,
                     process_peak_bytes=peak, process_max_admitted_bytes=estimate)
        return sampler.claim_bytes, sampler.peak_bytes, extra
    if samplers:
        # A fresh transfer can check for a saved prefix between polling ticks.
        extra["release_rss_samples"] = record_release_samples(
            log.read_text(), claims, samplers, {"download.transfer_scan": len(expected)})
    return estimate, peak, extra


def write_download_archive(origin, size):
    archive = origin / "archive.sra"
    archive.write_bytes(shake_256(b"RNAA calibration opaque archive").digest(size))
    return archive


def download_resume_runs(binary, quick):
    phase = "download.transfer_scan"
    for mib in (16,) if quick else (16, 48, 128):
        with tempfile.TemporaryDirectory(prefix="rnaa-download-resume-") as work:
            root = Path(work).resolve()
            project, origin = root / "project", root / "origin"
            origin.mkdir()
            size = mib * 2**20
            archive = write_download_archive(origin, size)
            digest = digest_file(archive, sha256())
            expected = {archive.name: (size, digest)}
            prefix_bytes = size // 2
            requests = []
            handler = partial(InterruptedArchiveOrigin, prefix=prefix_bytes, requests=requests)
            with loopback_origin(origin, handler) as base_url:
                command, pool = prepare_download(
                    binary, project, [download_source(archive, base_url, "Sra")],
                    config_overrides={"retries": "0"})
                interrupted, _, _ = runner.run_measured([*command, "download", "--concurrency", "1"])
                (receipt,) = (project / ".rnaa_transfers").rglob("*.part.rnaa-resume.json")
                committed = json.loads(receipt.read_text())
                part = receipt.with_suffix("").with_suffix("")
                if (interrupted.returncode != 1 or requests != [(None, None)]
                        or part.stat().st_size != prefix_bytes
                        or committed["committed_bytes"] != prefix_bytes
                        or committed["prefix_sha256"] != digest_file(part, sha256())):
                    raise RuntimeError("interrupted download did not retain the expected prefix")
                clear_reservation_peaks(pool)
                estimate, peak, extra = measure_download(
                    command, pool, project, expected, None, sampled_phase=phase)
            with closing(sqlite3.connect(project / "state.sqlite")) as catalog:
                (state,) = catalog.execute("SELECT state FROM runs").fetchone()
                attempts = [attempt for (attempt,) in catalog.execute(
                    "SELECT state FROM job_attempts WHERE stage='download' ORDER BY fencing_token")]
            if (state != "EXTRACT_PENDING" or attempts != ["FAILED", "SUCCEEDED"]
                    or receipt.exists() or part.exists()):
                raise RuntimeError("resume calibration did not finalize the original transfer")
            if requests != [(None, None), (f"bytes={prefix_bytes}-", '"fixture"')]:
                raise RuntimeError(f"resume calibration did not consume the exact remaining range: {requests}")
            yield f"download resume {mib} MiB", estimate, peak, {
                "payload_bytes": size,
                "resumed_at_bytes": prefix_bytes, "prefix_sha256": committed["prefix_sha256"],
                "run_state": state, "attempts": attempts, **extra,
            }


def download_verify_runs(binary, quick):
    phase = "download.verify"
    for lanes in (16,) if quick else (8, 16, 32):
        yield from download_trial(binary, f"download verify {lanes} paired lanes", False, False,
                             lambda origin, url: download_sources(origin, url, 3200, 2, 100, lanes),
                             {"lanes": lanes}, sampled_phase=phase)
    for mib in (16,) if quick else (16, 48, 128):
        with tempfile.TemporaryDirectory(prefix="rnaa-download-verify-") as work:
            root = Path(work).resolve()
            project, origin = root / "project", root / "origin"
            origin.mkdir()
            size = mib * 2**20
            archive = write_download_archive(origin, size)
            expected = {archive.name: (size, digest_file(archive, sha256()))}
            metrics = root / "refused.json"
            with loopback_origin(origin) as url:
                # The transfer and cache verification fit. Final publication
                # must exceed this pool so the offline trial can reuse the cache.
                command, pool = prepare_download(
                    binary, project, [download_source(archive, url, "Sra")],
                    config_overrides={"memory_mb": "52", "retries": "0"})
                result, _, _ = runner.run_measured(
                    [*command, "--metrics-json", metrics, "download", "--concurrency", "1"])
            if result.returncode != 1 or json.loads(metrics.read_text())["error_condition"] != "resource_refused":
                raise RuntimeError(f"expected publication to exceed the cache seed allowance: {result.stderr}")
            (receipt,) = (project / ".rnaa_transfers").rglob("*.rnaa-verified.json")
            cache = receipt.with_suffix("").with_suffix("")
            if cache.stat().st_size != size or digest_file(cache, sha256()) != expected[archive.name][1]:
                raise RuntimeError("publication refusal did not retain the verified archive")
            rewrite_settings(project / "rnaa.toml", {"memory_mb": "1024"})
            clear_reservation_peaks(pool)
            # No origin remains. This verifies the complete cache before any
            # published generation exists, so selection cannot skip the scan.
            estimate, peak, extra = measure_download(
                command, pool, project, expected, None, sampled_phase=phase, cached=True)
            if cache.exists() or receipt.exists():
                raise RuntimeError("completed publication did not remove its private cache")
            yield f"download verify {mib} MiB cached archive", estimate, peak, {
                "payload_bytes": size, "cached": True, **extra,
            }


def download_publication_runs(binary, quick):
    layouts = [(32, True)] if quick else [(32, True), (128, False), (256, False)]
    for lanes, shared in layouts:
        store = "shared" if shared else "local"
        yield from download_trial(binary, f"download publication {lanes} paired lanes {store}",
                             shared, False,
                             lambda origin, url: download_sources(origin, url, 128, 2, 100, lanes),
                             {"lanes": lanes}, config_overrides={"memory_mb": "4096"},
                             sampled_phase="download.publication")
    yield from download_annotation_runs(binary, quick)


def download_annotation_runs(binary, quick):
    with tempfile.TemporaryDirectory(prefix="rnaa-download-annotations-") as work:
        root = Path(work).resolve()
        origin = root / "origin"
        origin.mkdir()
        archive = write_download_archive(origin, 9 * 2**20)
        expected = {archive.name: (archive.stat().st_size, digest_file(archive, sha256()))}
        with loopback_origin(origin) as url:
            source = [download_source(archive, url, "Sra")]
            control = None
            for mib in (0, 1) if quick else (0, 1, 4, 16):
                project = root / f"project-{mib:02}"
                command, pool = prepare_download(binary, project, source,
                                                 config_overrides={"memory_mb": "128"})
                catalog_path = project / "state.sqlite"
                note = "x" * (mib * 2**20)
                with closing(sqlite3.connect(catalog_path)) as catalog, catalog:
                    catalog.execute("INSERT INTO run_metadata SELECT project_id,run_accession,"
                                    "'research_notes',?,updated_at FROM runs", (note,))
                estimate, peak, extra = measure_download(
                    command, pool, project, expected, None, sampled_phase="download.publication")
                with closing(sqlite3.connect(catalog_path)) as catalog:
                    (request,) = catalog.execute("SELECT request_sha256 FROM artifact_generations "
                                                 "WHERE output_group='download' AND state='COMMITTED'").fetchone()
                    (stored,) = catalog.execute("SELECT field_value FROM run_metadata "
                                                "WHERE field_name='research_notes'").fetchone()
                control = control or request
                if request != control or stored != note:
                    raise RuntimeError("download changed the request identity or sample annotation")
                yield f"download publication with {mib} MiB sample annotation", estimate, peak, {
                    "annotation_bytes": len(note), "request_sha256": request, "pool_memory_bytes": 128 * 2**20,
                    **extra,
                }


def download_history_runs(binary, quick, *, pool_mib=1024):
    for mib in (4,) if quick else (0, 1, 4):
        with tempfile.TemporaryDirectory(prefix="rnaa-download-history-") as work:
            root = Path(work).resolve()
            project, origin = root / "project", root / "origin"
            origin.mkdir()
            archive = write_download_archive(origin, 3 * 2**20)
            prior_sha256 = digest_file(archive, sha256())
            with loopback_origin(origin) as url:
                command, pool = prepare_download(
                    binary, project, [download_source(archive, url, "Sra")],
                    config_overrides={"memory_mb": str(pool_mib)})
                measure_download(command, pool, project, {archive.name: (3 * 2**20, prior_sha256)}, None)
                archive = write_download_archive(origin, 9 * 2**20)
                expected = {archive.name: (9 * 2**20, digest_file(archive, sha256()))}
                with closing(sqlite3.connect(project / "state.sqlite")) as catalog, catalog:
                    (prior,) = catalog.execute("SELECT generation_id FROM generation_heads").fetchone()
                    (old_path,) = catalog.execute("SELECT path FROM artifacts WHERE kind='SRA'").fetchone()
                    (project_id,) = catalog.execute("SELECT project_id FROM projects").fetchone()
                    source = json.dumps([download_source(archive, url, "Sra")])
                    catalog.execute("UPDATE runs SET remote_files_json=?, state='RESOLVED'", (source,))
                    history = ""
                    if mib:
                        history = json.dumps({
                            "algorithm_version": 1, "dependencies": {}, "engines": {},
                            "inputs": [], "parameters": {"note": "x" * (mib * 2**20)},
                            "schema_version": 1, "stage": "calibration",
                        }, sort_keys=True, separators=(",", ":"))
                        digest = sha256(history.encode()).hexdigest()
                        catalog.execute("INSERT INTO scientific_requests VALUES (?,?,?,?,?)",
                                        (project_id, digest, "calibration", digest, history))
                clear_reservation_peaks(pool)
                estimate, peak, extra = measure_download(
                    command, pool, project, expected, None, sampled_phase="download.publication")
            with closing(sqlite3.connect(project / "state.sqlite")) as catalog:
                (selected,) = catalog.execute("SELECT generation_id FROM generation_heads").fetchone()
                (state,) = catalog.execute(
                    "SELECT state FROM artifact_generations WHERE generation_id=?", (prior,)).fetchone()
                unrelated = catalog.execute(
                    "SELECT request_json FROM scientific_requests WHERE stage='calibration'").fetchall()
            if (selected == prior or state != "COMMITTED" or unrelated != ([(history,)] if history else [])
                    or digest_file(Path(old_path), sha256()) != prior_sha256):
                raise RuntimeError("replacement did not preserve prior payload and unrelated catalog history")
            yield f"download publication {mib} MiB unrelated request", estimate, peak, {
                "unrelated_request_bytes": len(history), "pool_memory_bytes": pool_mib * 2**20,
                "unrelated_request_sha256": sha256(history.encode()).hexdigest() if history else None,
                "prior_payload_sha256": prior_sha256, **extra,
            }


def download_storage_runs(binary, quick):
    cases = [(1, 32), (12, 512)]
    if not quick:
        cases.append((40, 1536))
    for levels, width in cases:
        with tempfile.TemporaryDirectory(prefix="rnaa-storage-scan-") as work:
            root = Path(work).resolve()
            project = root / "project"
            source = root / "reads.fastq"
            source.write_bytes(b"@read\nACGT\n+\nIIII\n")
            command, pool = prepare_download(
                binary, project, [download_source(source, "http://127.0.0.1:1", "Fastq")],
                config_overrides={"max_active_size": '"1B"', "wait_seconds": "3"})
            directory = project / ".rnaa_generations"
            directory.mkdir(exist_ok=True)
            # One inode per level keeps physical usage low. The active-size
            # policy accounts for the logical bytes of each linked name.
            for level in range(levels):
                if level:
                    directory = directory / f"nested_{level:03d}"
                    directory.mkdir()
                seed = directory / "payload"
                seed.write_bytes(b"x")
                for index in range(1, width):
                    os.link(seed, directory / (f"payload-{index:05d}-" + "a" * 160))
            metrics = root / "metrics.json"
            phase = "download.storage-inspect"
            sampler = ReservationRss(pool, phase, active_cpu=True)
            result, wall, peak = runner.run_measured(
                [*command, "--metrics-json", metrics, "download", "--concurrency", "1"],
                observe=sampler.observe)
            report = json.loads(metrics.read_text())
            if result.returncode == 0 or report["error_condition"] != "resource_refused" or not peak:
                raise RuntimeError(f"expected active-size refusal: {result.stderr}")
            with closing(sqlite3.connect(project / "state.sqlite")) as catalog:
                wait = catalog.execute(
                    "SELECT context_json FROM events WHERE message='waiting for active storage capacity'"
                ).fetchone()
                run = catalog.execute("SELECT state FROM runs WHERE run_accession='RUN1'").fetchone()
                started = catalog.execute(
                    "SELECT 1 FROM events WHERE stage='download' AND message='download started'"
                ).fetchone()
            usage = json.loads(wait[0])["usage"] if wait else {}
            count = levels * width
            if usage.get("categories", {}).get(".rnaa_generations") != count:
                raise RuntimeError(f"expected {count} logical bytes from the fixture, got {usage}")
            claims = reservation_peaks(pool)
            if claims.keys() != {phase} or run != ("DOWNLOAD_FAILED",) or started is not None:
                raise RuntimeError(f"calibration escaped the active-size gate: {claims}, {run}")
            label = f"download storage {levels}x{width}"
            verify_sampled_reservation(sampler, claims[phase], label)
            yield label, claims[phase], sampler.peak_bytes, {
                "directory_levels": levels, "entries_per_level": width, "file_paths": count,
                "observed_usage": usage, "error_condition": report["error_condition"],
                "phase_max_admitted_bytes": claims, "seconds": round(wall, 3),
                "phase": phase, "rss_samples": sampler.samples,
                "uncovered_rss_samples": sampler.uncovered_samples, "process_peak_bytes": peak,
            }


def download_runs(binary, quick):
    # (fragments per lane, mates, read length, lanes, publish to shared store)
    cases = [(3200, 1, 100, 1, False), (3200, 2, 100, 1, False),
             (128, 2, 100, 16, True)]
    if not quick:
        cases.extend([(40_000, 2, 100, 1, False), (250_000, 2, 100, 1, False),
                      (4, 2, 2**20 - 1, 1, False), (128, 2, 100, 32, True)])
    for fragments, mates, read_length, lanes, shared in cases:
        label = f"download {fragments}x{mates} {read_length} nt"
        if shared:
            label += f" {lanes} lanes shared"
        yield from download_trial(binary, label, shared, False,
                             lambda origin, url: download_sources(
                                 origin, url, fragments, mates, read_length, lanes),
                             {"fragments": fragments, "mates": mates, "read_length": read_length,
                              "lanes": lanes})
    if not quick:
        yield from download_trial(binary, "download asymmetric paired header", False, False,
                             asymmetric_download_sources, {"header_bytes": ASYMMETRIC_HEADER_BYTES},
                             config_overrides={"fastq_max_line_mb": "16", "memory_mb": "144"})
    for size, seeded in [(9 * 2**20, False)] + ([] if quick else [(32 * 2**20, True)]):
        def archive(origin, url):
            return [download_source(write_download_archive(origin, size), url, "Sra")]

        label = f"download {size // 2**20} MiB shared archive"
        if seeded:
            label += " existing blob"
        yield from download_trial(binary, label, True, seeded, archive, {"archive_bytes": size})


def asymmetric_download_sources(origin, url):
    sources = []
    for mate in (1, 2):
        path = origin / f"reads_R{mate}.fastq"
        header = b" x" + b"x" * (ASYMMETRIC_HEADER_BYTES - 2) if mate == 1 else b""
        path.write_bytes(f"@first/{mate}".encode() + header + b"\n" + b"ACGT\n+\nIIII\n")
        sources.append(download_source(path, url, f"FastqR{mate}"))
    return sources


def download_trial(binary, label, shared, seeded, fixture, details, *,
                   config_overrides=None, sampled_phase=None):
    with tempfile.TemporaryDirectory(prefix="rnaa-download-calibration-") as work:
        root = Path(work).resolve()
        origin = root / "origin"
        origin.mkdir()
        store = root / "shared" if shared else None
        with loopback_origin(origin) as base_url:
            sources = fixture(origin, base_url)
            expected = {source["basename"]: (source["bytes"], digest_file(origin / source["basename"], sha256()))
                        for source in sources}
            if seeded:
                producer = root / "producer"
                command, pool = prepare_download(binary, producer, sources, store)
                measure_download(command, pool, producer, expected, store)
            project = root / "project"
            command, pool = prepare_download(binary, project, sources, store,
                                             config_overrides=config_overrides)
            phases = ("transfer_scan", "transfer", "verify", "publication") if not sampled_phase else ()
            samplers = [ReservationRss(pool, f"download.{phase}", active_cpu=True) for phase in phases]
            estimate, peak, extra = measure_download(
                command, pool, project, expected, store, sampled_phase=sampled_phase, samplers=samplers)
    observed = label, estimate, peak, {
        **details, "shared": shared, "existing_blob": seeded,
        "payload_bytes": sum(size for size, _ in expected.values()), **extra,
    }
    yield from sampled_memory_runs(observed, samplers, adaptive_phases=("download.verify",))
