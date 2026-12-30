"""Measuring a command, its reservations and its memory."""
import ctypes
import sqlite3
import json
import os
import re
import subprocess
import sys
from contextlib import closing, contextmanager
from functools import partial
from hashlib import sha256
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from threading import Event, Thread

import run as runner


MULTIPLE = 8.0


def measure(command, samplers=(), *, observe=None, trace=False):
    if samplers:
        observe = partial(observe_reservations, samplers)
    env = {**os.environ, "RUST_LOG": "rnaa::calibration=trace"} if trace else None
    result, wall, peak = runner.run_measured(command, observe=observe, env=env)
    if result.returncode != 0:
        raise RuntimeError(f"{command} failed: {result.stderr}")
    if not peak:
        raise RuntimeError("calibration needs OS peak resident memory measurements")
    return result, wall, peak


def measure_project(binary, project, command, samplers, *, log=None):
    args = [binary, "--root", project]
    if log is not None:
        args.extend(("--log-file", log))
    return measure([*args, *command], samplers, trace=log is not None)


def reservation_release_readings(log):
    pattern = r"reservation release RSS stage=(\S+) memory_bytes=(\d+) rss_bytes=(\d+)$"
    for phase, memory, rss in re.findall(pattern, log, flags=re.MULTILINE):
        yield phase, int(memory), int(rss)


def record_release_samples(log, claims, samplers, expected):
    # These short phases hold fixed, exclusive reservations. Capture the end
    # of their work even when the SQLite poll falls between grant and release.
    short = {sampler.phase: sampler for sampler in samplers if sampler.phase in expected}
    counts = dict.fromkeys(expected, 0)
    for phase, memory, rss in reservation_release_readings(log):
        if phase not in short:
            continue
        if memory != claims.get(phase) or rss == 0:
            raise RuntimeError(f"invalid RSS reading at the release of {phase}")
        short[phase].record(rss, memory)
        counts[phase] += 1
    if counts != expected:
        raise RuntimeError(f"calibration missed reservation releases: expected {expected}, measured {counts}")
    return counts


def invalidate_reference_annotation(project):
    with closing(sqlite3.connect(project / "state.sqlite")) as catalog:
        files, = catalog.execute("""
            SELECT g.artifacts_json FROM generation_heads h
            JOIN artifact_generations g USING (generation_id)
            WHERE h.output_group='refs'
        """).fetchone()
    annotation, = (item for item in json.loads(files) if item["kind"] == "ReferenceGeneAnnotation")
    path = Path(annotation["path"]).resolve(strict=True)
    if not path.is_relative_to(project / ".rnaa_generations"):
        raise RuntimeError("reference rebuild fixture lacks private annotation")
    path.unlink()


def sampled_memory_runs(observed, samplers, adaptive_phases=()):
    yield observed
    label, _, peak, details = observed
    claims = details["phase_max_admitted_bytes"]
    for sampler in samplers:
        admitted = claims.get(sampler.label, 0)
        verify_sampled_reservation(sampler, admitted, label, sampler.phase in adaptive_phases)
        yield f"{label} {sampler.label}", admitted, sampler.peak_bytes, {
            **details, "phase": sampler.label, "rss_samples": sampler.samples,
            "uncovered_rss_samples": sampler.uncovered_samples,
            "sampled_peak_claim_bytes": sampler.claim_bytes, "process_peak_bytes": peak,
        }


def verify_sampled_reservation(sampler, admitted, label, adaptive=False):
    if not sampler.samples or not 0 < sampler.claim_bytes <= admitted:
        raise RuntimeError(f"RSS sampler missed an active {sampler.label} claim for {label}")
    if not adaptive and sampler.claim_bytes != admitted:
        raise RuntimeError(f"RSS sampler missed the peak {sampler.label} claim for {label}")


def edge_export_fixture(bench, project, rows):
    return Path(runner.run([bench, "export-edges", project, str(rows)]).stdout.strip())


class QuietOrigin(SimpleHTTPRequestHandler):
    def log_message(self, *_):
        pass


def digest_file(path, checksum):
    with path.open("rb") as payload:
        for chunk in iter(lambda: payload.read(65536), b""):
            checksum.update(chunk)
    return checksum.hexdigest()


def instrument_memory(pool):
    # Only this disposable pool has the audit tables. Capturing at the SQLite
    # transition avoids missing claims that end between sampler ticks.
    pool.parent.mkdir(exist_ok=True)
    with sqlite3.connect(pool) as catalog:
        catalog.execute("CREATE TABLE IF NOT EXISTS reservations "
                        "(reservation_id TEXT PRIMARY KEY, descriptor_json TEXT NOT NULL)")
        if catalog.execute("SELECT count(*) FROM reservations").fetchone()[0]:
            raise RuntimeError("calibration requires an idle resource pool")
        catalog.execute("CREATE TABLE calibration_memory (phase TEXT NOT NULL, bytes INTEGER NOT NULL, "
                        "mapping_workers INTEGER NOT NULL, preprocess_workers INTEGER NOT NULL, "
                        "requested_cpus INTEGER NOT NULL)")
        for action in ("INSERT", "UPDATE"):
            catalog.executescript(f"""
                CREATE TRIGGER calibration_{action} AFTER {action} ON reservations BEGIN
                    INSERT INTO calibration_memory
                    SELECT json_extract(NEW.descriptor_json, '$.owner.stage'),
                           sum(json_extract(descriptor_json, '$.requested.memory_bytes')),
                           count(*) FILTER (WHERE json_extract(descriptor_json, '$.owner.stage') = 'quant.run'),
                           count(*) FILTER (WHERE json_extract(descriptor_json, '$.owner.stage') = 'preprocess.engine'),
                           json_extract(NEW.descriptor_json, '$.requested.cpu_threads')
                    FROM reservations;
                END;
            """)


def reservation_peaks(pool):
    with sqlite3.connect(pool) as catalog:
        claims = dict(catalog.execute("SELECT phase, max(bytes) FROM calibration_memory GROUP BY phase"))
        if catalog.execute("SELECT count(*) FROM reservations").fetchone()[0]:
            raise RuntimeError("calibration left a reservation active")
    return claims


def setup_shared_project(binary, data, project, shared, threads):
    runner.run([binary.with_name("rnaa-bench"), "setup", binary, data, project,
                "--cpu-threads", str(threads), "--memory-mb", "8192",
                "--disk-headroom-mb", "64"])
    config = project / "rnaa.toml"
    content, replaced = re.subn(r"^shared_root = .*$", f"shared_root = {json.dumps(str(shared))}",
                                config.read_text(), flags=re.MULTILINE)
    if replaced != 1:
        raise RuntimeError("shared calibration fixture requires one shared-root setting")
    config.write_text(content)


def verify_published_files(project, kind_filter, expected, shared, label):
    with closing(sqlite3.connect(project / "state.sqlite")) as catalog:
        files = catalog.execute(
            f"SELECT path, bytes, checksum, shared_path FROM artifacts WHERE {kind_filter}"
        ).fetchall()
    if (len(files) != len(expected)
            or {Path(path).name: (size, checksum) for path, size, checksum, _ in files} != expected):
        raise RuntimeError(f"{label} calibration did not register all the expected payloads")
    for path, size, checksum, shared_path in files:
        local = Path(path)
        if local.stat().st_size != size or digest_file(local, sha256()) != checksum:
            raise RuntimeError(f"{label} calibration changed the payload at {path}")
        if shared:
            blob = Path(shared_path)
            if (shared not in blob.parents or local.samefile(blob)
                    or blob.stat().st_mode & 0o222 or local.stat().st_mode & 0o222
                    or digest_file(blob, sha256()) != checksum):
                raise RuntimeError(f"{label} calibration did not publish an independent shared view for {path}")
    if shared:
        with closing(sqlite3.connect(shared / "catalog.sqlite3")) as catalog:
            owners = catalog.execute(
                "SELECT artifact_path, sha256, state FROM owners WHERE project_db=?",
                (str(project.resolve() / "state.sqlite"),),
            ).fetchall()
        if set(owners) != {(path, checksum, "COMMITTED") for path, _, checksum, _ in files}:
            raise RuntimeError(f"{label} calibration did not finalize every shared owner")


def rewrite_settings(config, settings):
    content = config.read_text()
    for name, value in settings.items():
        content, replaced = re.subn(rf"^{name} = .*", lambda _: f"{name} = {value}",
                                    content, count=1, flags=re.M)
        if replaced != 1:
            raise RuntimeError(f"missing calibration setting {name}")
    config.write_text(content)


def clear_reservation_peaks(pool):
    with closing(sqlite3.connect(pool)) as catalog, catalog:
        catalog.execute("DELETE FROM calibration_memory")


ASYMMETRIC_HEADER_BYTES = 12 * 2**20


@contextmanager
def loopback_origin(origin, handler=QuietOrigin):
    with ThreadingHTTPServer(("127.0.0.1", 0), partial(handler, directory=origin)) as server:
        thread = Thread(target=server.serve_forever, daemon=True)
        thread.start()
        try:
            yield f"http://127.0.0.1:{server.server_port}"
        finally:
            server.shutdown()
            thread.join()


@contextmanager
def observe_samples(sample, label, interval=0.01):
    done = Event()
    errors = []

    def poll():
        try:
            while not done.is_set():
                sample()
                done.wait(interval)
        except (ValueError, OSError, sqlite3.Error, subprocess.SubprocessError) as error:
            errors.append(error)

    worker = Thread(target=poll)
    worker.start()
    try:
        yield
    finally:
        done.set()
        worker.join()
    if errors:
        raise RuntimeError(f"cannot measure {label}") from errors[0]


class ReservationRss:
    def __init__(self, pool, phase, interval=0.002, active_cpu=None, label=None):
        self.pool = pool
        self.phase = phase
        self.label = label or phase
        self.interval = interval
        self.active_cpu = active_cpu
        self.samples = self.peak_bytes = self.claim_bytes = self.uncovered_samples = 0

    def observe(self, pid):
        return observe_reservations([self], pid)

    def record(self, rss, claim):
        self.samples += 1
        self.peak_bytes = max(self.peak_bytes, rss)
        self.claim_bytes = max(self.claim_bytes, claim)
        self.uncovered_samples += rss > claim


def sample_reservations(pid, catalog, samplers, rss_readers):
    def claims():
        return catalog.execute("""
            SELECT reservation_id, json_extract(descriptor_json, '$.owner.stage'),
                   json_extract(descriptor_json, '$.requested.memory_bytes'),
                   json_extract(descriptor_json, '$.requested.cpu_threads')
            FROM reservations ORDER BY reservation_id
        """).fetchall()

    before = claims()
    active = [sampler for sampler in samplers if any(
        stage == sampler.phase and (sampler.active_cpu is None or sampler.active_cpu == bool(cpus))
        for _, stage, _, cpus in before)]
    if active:
        read_rss = next((rss_readers[s.phase] for s in active if s.phase in rss_readers), process_rss)
        rss = read_rss(pid)
        # Reject a sample taken across a boundary where the claim changed.
        if rss and before == claims():
            claim = sum(size for _, _, size, _ in before)
            for sampler in active:
                sampler.record(rss, claim)


@contextmanager
def observe_reservations(samplers, pid, *, rss_readers=None):
    pool = samplers[0].pool
    if any(sampler.pool != pool for sampler in samplers):
        raise ValueError("a phase sampler requires one reservation pool")
    label = ", ".join(sampler.phase for sampler in samplers)
    interval = min(sampler.interval for sampler in samplers)
    with closing(sqlite3.connect(pool, timeout=0.1, check_same_thread=False)) as catalog:
        sample = partial(sample_reservations, pid, catalog, samplers, rss_readers or {})
        with observe_samples(sample, label, interval):
            yield


if sys.platform == "darwin":
    # RUSAGE_INFO_V0 from the macOS SDK. Read RSS without starting a child
    # process, which can outlast a brief catalog reservation.
    class DarwinUsage(ctypes.Structure):
        _fields_ = [("uuid", ctypes.c_uint8 * 16)] + [
            (name, ctypes.c_uint64) for name in (
                "user_time", "system_time", "pkg_idle_wkups", "interrupt_wkups",
                "pageins", "wired_size", "resident_size", "phys_footprint",
                "proc_start_abstime", "proc_exit_abstime",
            )
        ]

    proc_pid_rusage = ctypes.CDLL("/usr/lib/libproc.dylib").proc_pid_rusage
    proc_pid_rusage.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.POINTER(DarwinUsage)]
    proc_pid_rusage.restype = ctypes.c_int


def process_rss(pid):
    if sys.platform == "darwin":
        usage = DarwinUsage()
        return usage.resident_size if proc_pid_rusage(pid, 0, ctypes.byref(usage)) == 0 else None
    if sys.platform == "linux":
        try:
            pages = int(Path(f"/proc/{pid}/statm").read_text().split()[1])
        except (FileNotFoundError, ProcessLookupError):
            return None
        return pages * os.sysconf("SC_PAGE_SIZE")
    rss = subprocess.run(["ps", "-o", "rss=", "-p", str(pid)], capture_output=True,
                         text=True, timeout=5).stdout.strip()
    return int(rss) * 1024 if rss.isdecimal() else None


class ProcessTreePeak:
    def __init__(self):
        self.peak_bytes = 0
        self.max_processes = 0

    def sample(self, root):
        # RSS in ps is reported in KiB on both macOS and Linux. The command
        # also finds child processes that own a new group.
        rss, children = {}, {}
        rows = runner.run(["ps", "-axo", "pid=,ppid=,rss="], timeout=5).stdout.splitlines()
        for row in rows:
            pid, parent, resident = map(int, row.split())
            rss[pid] = resident * 1024
            children.setdefault(parent, []).append(pid)
        if root in rss:
            pending = [root]
            total, processes = 0, 0
            while pending:
                pid = pending.pop()
                total += rss[pid]
                processes += 1
                pending.extend(children.get(pid, ()))
            self.peak_bytes = max(self.peak_bytes, total)
            self.max_processes = max(self.max_processes, processes)
            return total
