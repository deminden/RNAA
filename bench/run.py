#!/usr/bin/env python3
"""Run RNAA benchmark scenarios on deterministic datasets and record the results.

Each scenario runs in a fresh temporary project. Setup (project creation,
reference preparation and any prerequisite stages) is timed separately from
the measured commands. Every measured command runs with --metrics-json, and
its peak resident memory comes from the OS's per-child usage counters.

Examples:
  python3 bench/run.py --dataset micro --scenario quant-only --scenario de
  python3 bench/run.py --dataset matrix --scenario de --scenario corr-topk --baseline
  python3 bench/run.py --dataset micro-ci --scenario quant-only --check bench/ci-counters.json
"""
import argparse
import contextlib
import datetime
import gzip
import hashlib
import json
import os
import platform
import re
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import public_yeast

ROOT = Path(__file__).resolve().parent.parent
CACHE = ROOT / "bench" / ".cache"

# name -> (generator arguments, has reads); None denotes pinned public inputs.
DATASETS = {
    "micro": (["reads"], True),
    "micro-ci": (["reads", "--genes", "400", "--fragments", "20000"], True),
    "matrix": (["matrix"], False),
    "matrix-ci": (["matrix", "--samples", "12", "--transcripts", "8000"], False),
    # Intermediate sizes for resource calibration (bench/calibrate.py --de).
    "matrix-48": (["matrix", "--samples", "48", "--transcripts", "50000"], False),
    "matrix-96": (["matrix", "--samples", "96", "--transcripts", "100000"], False),
    # Large per-run FASTQ for preprocessing/quant calibration (calibrate.py --quant).
    "reads-large": (["reads", "--samples", "2", "--fragments", "2000000"], True),
    # Cohort-shaped reads for choosing the quant worker/thread split (WP1.6).
    "reads-cohort": (["reads", "--samples", "16", "--fragments", "500000"], True),
    "reads-cohort-200": (
        ["reads", "--genes", "2000", "--samples", "200", "--fragments", "50000", "--seed", "20261117"],
        True,
    ),
    "yeast": (None, True),
}

CONTRAST = ["--contrast", "condition", "B", "A"]


def corr(out, geneset, extra=()):
    return ["corr", "--method", "pearson", "--out", out, "--geneset", geneset, *extra]


def scenarios(dataset, reads):
    """name -> (setup options, prerequisite commands, measured commands)."""
    quant = [["quant"]] if reads else []
    genes = "topvar:2000"
    modules = ["--module-gmt", str(dataset / "pathways.gmt"), "--module-top", "500",
               "--module-min-size", "10", "--fgsea-min-size", "5", "--fgsea-permutations", "1000"]
    return {
        "quant-only": ({}, [], [["quant"]]),
        "quant-with-preprocess": ({"preprocess": True}, [], [["quant"]]),
        "de": ({}, quant, [["deseq2", *CONTRAST]]),
        "corr-topk": ({}, quant + [["normalize"]], [corr("edges:topk=20", genes)]),
        "corr-dense": ({}, quant + [["normalize"]], [corr("dense", "topvar:1000")]),
        "corr-modules": ({}, quant + [["normalize"]], [corr("edges:topk=20", genes, modules)]),
        "run-all": ({}, [], [["run"]]),
    }


def run(command, **kwargs):
    return subprocess.run(command, check=True, text=True, capture_output=True, **kwargs)


def build(profile):
    args = ["cargo", "build", "-p", "rnaa", "-p", "rnaa-bench", "--locked"]
    if profile == "release":
        args.append("--release")
    started = time.monotonic()
    subprocess.run(args, cwd=ROOT, check=True)
    target = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target")) / profile
    return target / "rnaa", target / "rnaa-bench", time.monotonic() - started


def manifest_entries(path):
    entries = {}
    for line in path.read_text().splitlines():
        digest, name = line.split("  ", 1)
        if name in entries or not re.fullmatch("[a-f0-9]{64}", digest):
            raise SystemExit(f"invalid checksum manifest entry in {path}: {name}")
        entries[name] = digest
    return entries


def verify_dataset_files(directory, manifest):
    root = directory.resolve()
    uncompressed = " (uncompressed)"
    for name, expected in manifest.items():
        unpacked = name.endswith(uncompressed)
        path = root / (f"{name.removesuffix(uncompressed)}.gz" if unpacked else name)
        if not path.resolve().is_relative_to(root):
            raise SystemExit(f"dataset manifest path is outside the dataset: {name}")
        if not path.is_file():
            raise SystemExit(f"dataset file is missing: {path}")
        if unpacked:
            with gzip.open(path, "rb") as stream:
                actual = public_yeast.sha256_stream(stream)
        else:
            actual = public_yeast.sha256(path)
        if actual != expected:
            raise SystemExit(f"dataset SHA-256 mismatch: {name} in {directory}")


def dataset(bench_binary, name):
    """Generate a dataset once into the cache and check it against the committed digests."""
    arguments, reads = DATASETS[name]
    directory = CACHE / "datasets" / name
    expected_path = ROOT / "bench" / "datasets" / f"{name}.sha256"
    if arguments is None:
        expected = manifest_entries(expected_path)
        public_yeast.prepare(directory, expected)
        shutil.copyfile(expected_path, directory / "MANIFEST.sha256")
        return directory, reads, expected
    if not (directory / "MANIFEST.sha256").exists():
        if directory.exists():
            shutil.rmtree(directory)
        started = time.monotonic()
        run([str(bench_binary), arguments[0], str(directory), *arguments[1:]])
        print(f"generated {name} in {time.monotonic() - started:.1f}s", file=sys.stderr)
    observed = manifest_entries(directory / "MANIFEST.sha256")
    if expected_path.exists():
        expected = manifest_entries(expected_path)
        # Compressed bytes depend on library versions; the uncompressed
        # payloads, tables and sample sheet define the dataset.
        stable = {k: v for k, v in expected.items() if not k.endswith(".gz")}
        observed_stable = {k: v for k, v in observed.items() if not k.endswith(".gz")}
        drift = {k for k in stable.keys() | observed_stable.keys()
                 if stable.get(k) != observed_stable.get(k)}
        if drift:
            raise SystemExit(f"dataset {name} differs from {expected_path}: {sorted(drift)}")
    verify_dataset_files(directory, observed)
    return directory, reads, observed


def run_measured(command, measure=True, observe=None, *, env=None):
    """Return result, wall time and peak RSS, with an optional observer for the PID."""
    started = time.monotonic()
    if not measure or not hasattr(os, "wait4"):
        result = subprocess.run(command, text=True, capture_output=True, env=env)
        return result, time.monotonic() - started, None
    # Files allow the child to finish even when its output exceeds pipe capacity.
    with tempfile.TemporaryFile() as stdout, tempfile.TemporaryFile() as stderr:
        with subprocess.Popen(command, stdout=stdout, stderr=stderr, env=env) as process:
            with observe(process.pid) if observe else contextlib.nullcontext():
                _, status, usage = os.wait4(process.pid, 0)
                process.returncode = os.waitstatus_to_exitcode(status)
        wall = time.monotonic() - started
        stdout.seek(0)
        stderr.seek(0)
        result = subprocess.CompletedProcess(
            command, process.returncode,
            stdout.read().decode(errors="replace"), stderr.read().decode(errors="replace"),
        )
    scale = 1 if sys.platform == "darwin" else 1024
    return result, wall, usage.ru_maxrss * scale


def rnaa(binary, project, arguments, measure, metrics_path=None):
    command = [str(binary), "--root", str(project), *arguments]
    if metrics_path is not None:
        command[1:1] = ["--metrics-json", str(metrics_path)]
    result, wall, rss = run_measured(command, measure)
    if result.returncode != 0:
        raise SystemExit(f"rnaa {' '.join(arguments)} failed in {project}:\n"
                         f"{result.stdout[-4000:]}\n{result.stderr[-4000:]}")
    return wall, rss


def tree_bytes(root, predicate):
    total, count = 0, 0
    for path in Path(root).rglob("*"):
        if path.is_file() and not path.is_symlink() and predicate(path.name):
            total += path.stat().st_size
            count += 1
    return total, count


def derived(scenario, totals, wall, project, samples):
    counters = totals["counters"]
    fastq_bytes, fastq_files = tree_bytes(project / "raw", lambda n: ".fastq" in n)
    index_bytes, _ = tree_bytes(project, lambda n: n == "kallisto.index")
    h5_bytes, _ = tree_bytes(project, lambda n: n.endswith(".h5"))
    def ratio(a, b):
        return a / b if a is not None and b else None

    values = {
        "hashed_bytes_per_fastq_input_byte": ratio(counters.get("digest_bytes_fastq"), fastq_bytes),
        "index_bytes_hashed_per_index_byte": ratio(counters.get("digest_bytes_index"), index_bytes),
        "fastq_decode_passes_per_file": ratio(counters.get("fastq_decode_passes"), fastq_files),
        "private_copy_bytes_per_project_hdf5_byte": ratio(counters.get("private_copy_bytes"), h5_bytes),
        "cancellation_probes_reaching_db_per_second": ratio(
            counters.get("cancellation_probes_reaching_db"), wall),
        "sqlite_connections_per_second": ratio(counters.get("sqlite_connections_opened"), wall),
    }
    if scenario.startswith("quant"):
        values["samples_per_hour"] = ratio(samples * 3600, wall)
    return values


def add_snapshots(total, part):
    if total["counters"] and total["counters"].keys() != part["counters"].keys():
        raise SystemExit("command reports disagree on the set of execution counters")
    for key, value in part["counters"].items():
        total["counters"][key] = total["counters"].get(key, 0) + value
    for name, phase in part["phases"].items():
        entry = total["phases"].setdefault(name, {"calls": 0, "wall_ns": 0})
        entry["calls"] += phase["calls"]
        entry["wall_ns"] += phase["wall_ns"]


def quant_outputs(project, samples):
    # Fresh projects should have one current, sealed abundance payload per run.
    uri = (project / "state.sqlite").resolve().as_uri() + "?mode=rw"
    with contextlib.closing(sqlite3.connect(uri, uri=True)) as catalog:
        catalog.execute("PRAGMA query_only=ON")
        rows = catalog.execute("""
            SELECT h.subject, a.checksum
            FROM generation_heads h
            JOIN artifact_generations g USING (generation_id)
            JOIN artifacts a ON a.project_id = h.project_id AND a.run_accession = h.subject
                AND substr(a.path, 1, length(g.payload_path) + 1) = g.payload_path || '/'
            WHERE h.output_group = 'quant' AND g.state = 'COMMITTED'
                AND a.kind = 'ABUNDANCE_H5' AND a.checksum_type = 'sha256'
            ORDER BY h.subject
        """).fetchall()
    if len(rows) != samples or len(dict(rows)) != samples:
        raise SystemExit(f"expected {samples} distinct current quantification outputs in {project}")
    return dict(rows)


def scenario(binaries, name, dataset_dir, reads, options):
    binary, bench_binary = binaries
    setup_options, prerequisites, measured = scenarios(dataset_dir, reads)[name]
    if name.startswith("quant") and not reads:
        raise SystemExit(f"scenario {name} needs a reads dataset")
    if name == "corr-modules" and not (dataset_dir / "pathways.gmt").is_file():
        raise SystemExit(f"scenario {name} needs a dataset with a pathways.gmt file")
    if options.quant_threads is not None and name.startswith("quant"):
        for arguments in measured:
            arguments.extend(["--threads", str(options.quant_threads)])
            if options.cpu_threads:
                arguments.extend(["--worker-budget", str(options.cpu_threads)])
    work = Path(tempfile.mkdtemp(prefix=f"rnaa-bench-{name}-", dir=options.work_dir))
    project = work / "project"
    try:
        started = time.monotonic()
        setup = [str(bench_binary), "setup", str(binary), str(dataset_dir), str(project),
                 "--cpu-threads", str(options.cpu_threads), "--memory-mb", str(options.memory_mb)]
        if setup_options.get("preprocess"):
            setup.append("--preprocess")
        run(setup)
        for arguments in prerequisites:
            rnaa(binary, project, arguments, measure=False)
        setup_seconds = time.monotonic() - started
        commands, totals, wall_total, peak = [], {"counters": {}, "phases": {}}, 0.0, 0
        for index, arguments in enumerate(measured):
            metrics_path = work / f"metrics-{index}.json"
            wall, rss = rnaa(binary, project, arguments, measure=not options.wall_only,
                             metrics_path=metrics_path)
            report = json.loads(metrics_path.read_text())
            add_snapshots(totals, report["metrics"])
            wall_total += wall
            peak = max(peak, rss or 0)
            commands.append({"arguments": arguments, "wall_seconds": round(wall, 3),
                             "peak_rss_bytes": rss, "metrics": report["metrics"],
                             "wall_ns": report["wall_ns"],
                             "ownership_probe_interval_ns": report.get("ownership_probe_interval_ns")})
        samples = len((dataset_dir / "samplesheet.tsv").read_text().splitlines()) - 1
        report = {
            "scenario": name,
            "setup_seconds": round(setup_seconds, 3),
            "wall_seconds": round(wall_total, 3),
            "peak_rss_bytes": peak or None,
            "samples": samples,
            "commands": commands,
            "totals": totals,
            "derived": derived(name, totals, wall_total, project, samples),
        }
        if name.startswith("quant"):
            report["quant_output_sha256"] = quant_outputs(project, samples)
        if name == "de" and all(command["ownership_probe_interval_ns"] for command in commands):
            periodic = totals["counters"].get("periodic_ownership_queries")
            if periodic is not None:
                budget = 0
                for command in commands:
                    interval = command["ownership_probe_interval_ns"]
                    elapsed_periods = (command["wall_ns"] + interval - 1) // interval
                    # The stage fence and direct catalog polls share the job,
                    # with a small allowance for startup and invalidations.
                    budget += 2 * elapsed_periods + 8
                report["derived"]["periodic_ownership_query_budget"] = budget
                report["derived"]["periodic_ownership_queries_over_budget"] = max(0, periodic - budget)
        return report
    finally:
        if options.keep:
            print(f"kept {work}", file=sys.stderr)
        else:
            shutil.rmtree(work, ignore_errors=True)


def filesystem_type(path):
    path = Path(path).resolve()
    try:
        if sys.platform == "darwin":
            best = ("", "unknown")
            for line in run(["mount"]).stdout.splitlines():
                match = re.match(r".+ on (.+) \(([^,)]+)", line)
                if match and str(path).startswith(match.group(1)) and len(match.group(1)) > len(best[0]):
                    best = (match.group(1), match.group(2))
            return best[1]
        return run(["stat", "-f", "-c", "%T", str(path)]).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def machine(work_dir):
    info = {"os": platform.platform(), "machine": platform.machine(),
            "logical_cpus": os.cpu_count(), "work_filesystem": filesystem_type(work_dir)}
    try:
        if sys.platform == "darwin":
            info["cpu"] = run(["sysctl", "-n", "machdep.cpu.brand_string"]).stdout.strip()
            info["memory_bytes"] = int(run(["sysctl", "-n", "hw.memsize"]).stdout)
        else:
            text = Path("/proc/cpuinfo").read_text()
            match = re.search(r"model name\s*:\s*(.+)", text)
            info["cpu"] = match.group(1) if match else platform.processor()
            mem = re.search(r"MemTotal:\s+(\d+) kB", Path("/proc/meminfo").read_text())
            info["memory_bytes"] = int(mem.group(1)) * 1024 if mem else None
    except (OSError, subprocess.CalledProcessError, ValueError):
        pass
    return info


def check_counters(results, path):
    """Check I/O counters and the elapsed-time ownership polling budget."""
    limits = json.loads(Path(path).read_text())
    failures = []
    for result in results:
        scenario = result["scenario"]
        if not limits.get(scenario):
            failures.append(f"{scenario}: no counter limits configured")
            continue
        for key, maximum in limits[scenario].items():
            value = result["derived"].get(key, result["totals"]["counters"].get(key))
            if value is None:
                failures.append(f"{scenario}: missing counter {key}")
            elif value > maximum:
                failures.append(f"{scenario}: {key}={value} exceeds {maximum}")
    if failures:
        raise SystemExit("counter regressions:\n" + "\n".join(failures))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dataset", choices=sorted(DATASETS), required=True)
    parser.add_argument("--scenario", action="append", required=True)
    parser.add_argument("--profile", choices=["release", "debug"], default="release")
    parser.add_argument("--cpu-threads", type=int, default=0)
    parser.add_argument("--quant-threads", type=int,
                        help="Threads per run in quantification scenarios; derives workers from the CPU budget")
    parser.add_argument("--memory-mb", type=int, default=0)
    parser.add_argument("--work-dir", default=None, help="Parent of temporary projects")
    parser.add_argument("--wall-only", action="store_true",
                        help="Measure wall time and counters without the OS peak-RSS wrapper")
    parser.add_argument("--keep", action="store_true", help="Keep temporary projects")
    parser.add_argument("--output", type=Path, help="Write the JSON result here")
    parser.add_argument("--baseline", action="store_true",
                        help="Write to bench/baselines/<date>-<commit>-<dataset>.json")
    parser.add_argument("--check", type=Path, help="Counter limits to enforce (CI)")
    options = parser.parse_args()
    if options.quant_threads is not None and options.quant_threads < 1:
        parser.error("--quant-threads must be positive")
    rnaa_binary, bench_binary, build_seconds = build(options.profile)
    dataset_dir, reads, manifest = dataset(bench_binary, options.dataset)
    commit = run(["git", "rev-parse", "--short=12", "HEAD"], cwd=ROOT).stdout.strip()
    dirty = bool(run(["git", "status", "--porcelain", "--untracked-files=no"], cwd=ROOT).stdout.strip())
    results = [scenario((rnaa_binary, bench_binary), name, dataset_dir, reads, options)
               for name in options.scenario]
    report = {
        "schema_version": 1,
        "recorded_at": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "git_commit": commit + ("-dirty" if dirty else ""),
        "profile": options.profile,
        "build_seconds": round(build_seconds, 1),
        "machine": machine(options.work_dir or tempfile.gettempdir()),
        "dataset": {"name": options.dataset,
                    "manifest_sha256": hashlib.sha256(
                        (dataset_dir / "MANIFEST.sha256").read_bytes()).hexdigest()},
        "resources": {"cpu_threads": options.cpu_threads, "memory_mb": options.memory_mb,
                      "quant_threads": options.quant_threads},
        "results": results,
    }
    text = json.dumps(report, indent=2) + "\n"
    output = options.output
    if options.baseline:
        day = datetime.date.today().isoformat()
        output = ROOT / "bench" / "baselines" / f"{day}-{commit}-{options.dataset}.json"
    if output:
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(text)
        print(f"wrote {output}", file=sys.stderr)
    for result in results:
        print(f"{result['scenario']}\t{result['wall_seconds']}s\tpeak_rss={result['peak_rss_bytes']}\t"
              + " ".join(f"{k}={v:.3f}" if isinstance(v, float) else f"{k}={v}"
                         for k, v in result["derived"].items() if v is not None))
    if options.check:
        check_counters(results, options.check)
    if not output:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
