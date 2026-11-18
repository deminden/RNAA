#!/usr/bin/env python3
"""Run RNAA benchmark scenarios on deterministic datasets and record the results.

Each scenario runs in a fresh temporary project. Setup (project creation,
reference preparation and any prerequisite stages) is timed separately from
the measured commands. Every measured command runs with --metrics-json, and
its peak resident memory comes from /usr/bin/time when available.

Examples:
  python3 bench/run.py --dataset micro --scenario quant-only --scenario de
  python3 bench/run.py --dataset matrix --scenario de --scenario corr-topk --baseline
  python3 bench/run.py --dataset micro-ci --scenario quant-only --check bench/ci-counters.json
"""
import argparse
import datetime
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CACHE = ROOT / "bench" / ".cache"

# name -> (generator arguments, has reads)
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
        entries[name] = digest
    return entries


def dataset(bench_binary, name):
    """Generate a dataset once into the cache and check it against the committed digests."""
    arguments, reads = DATASETS[name]
    directory = CACHE / "datasets" / name
    if not (directory / "MANIFEST.sha256").exists():
        if directory.exists():
            shutil.rmtree(directory)
        started = time.monotonic()
        run([str(bench_binary), arguments[0], str(directory), *arguments[1:]])
        print(f"generated {name} in {time.monotonic() - started:.1f}s", file=sys.stderr)
    observed = manifest_entries(directory / "MANIFEST.sha256")
    expected_path = ROOT / "bench" / "datasets" / f"{name}.sha256"
    if expected_path.exists():
        expected = manifest_entries(expected_path)
        # Compressed and HDF5 bytes depend on library versions; the uncompressed
        # payloads, tables and sample sheet define the dataset.
        stable = {k: v for k, v in expected.items() if not k.endswith((".gz", ".h5"))}
        drift = {k for k, v in stable.items() if observed.get(k) != v}
        if drift:
            raise SystemExit(f"dataset {name} differs from {expected_path}: {sorted(drift)}")
    return directory, reads, observed


def time_command():
    if sys.platform == "darwin" and Path("/usr/bin/time").exists():
        return ["/usr/bin/time", "-l"]
    if Path("/usr/bin/time").exists():
        return ["/usr/bin/time", "-v"]
    return []


def peak_rss(stderr):
    match = re.search(r"(\d+)\s+maximum resident set size", stderr)
    if match:
        return int(match.group(1))  # bytes on macOS
    match = re.search(r"Maximum resident set size \(kbytes\):\s+(\d+)", stderr)
    if match:
        return int(match.group(1)) * 1024
    return None


def rnaa(binary, project, arguments, measure, metrics_path=None):
    command = [str(binary), "--root", str(project), *arguments]
    if metrics_path is not None:
        command[1:1] = ["--metrics-json", str(metrics_path)]
    if measure:
        command = time_command() + command
    started = time.monotonic()
    result = subprocess.run(command, text=True, capture_output=True)
    wall = time.monotonic() - started
    if result.returncode != 0:
        raise SystemExit(f"rnaa {' '.join(arguments)} failed in {project}:\n"
                         f"{result.stdout[-4000:]}\n{result.stderr[-4000:]}")
    return wall, peak_rss(result.stderr)


def tree_bytes(root, predicate):
    total, count = 0, 0
    for path in Path(root).rglob("*"):
        if path.is_file() and not path.is_symlink() and predicate(path.name):
            total += path.stat().st_size
            count += 1
    return total, count


def derived(scenario, totals, wall, project, dataset_dir, samples):
    counters = totals["counters"]
    fastq_bytes, fastq_files = tree_bytes(dataset_dir, lambda n: ".fastq" in n)
    index_bytes, _ = tree_bytes(project, lambda n: n == "kallisto.index")
    h5_bytes, _ = tree_bytes(project, lambda n: n.endswith(".h5"))
    ratio = lambda a, b: round(a / b, 3) if b else None
    values = {
        "hashed_bytes_per_fastq_input_byte": ratio(counters.get("digest_bytes_fastq", 0), fastq_bytes),
        "index_bytes_hashed_per_index_byte": ratio(counters.get("digest_bytes_index", 0), index_bytes),
        "fastq_decode_passes_per_file": ratio(counters.get("fastq_decode_passes", 0), fastq_files),
        "private_copy_bytes_per_project_hdf5_byte": ratio(counters.get("private_copy_bytes", 0), h5_bytes),
        "cancellation_probes_reaching_db_per_second": ratio(
            counters.get("cancellation_probes_reaching_db", 0), wall),
        "sqlite_connections_per_second": ratio(counters.get("sqlite_connections_opened", 0), wall),
    }
    if scenario.startswith("quant"):
        values["samples_per_hour"] = ratio(samples * 3600, wall)
    return values


def add_snapshots(total, part):
    for key, value in part["counters"].items():
        total["counters"][key] = total["counters"].get(key, 0) + value
    for name, phase in part["phases"].items():
        entry = total["phases"].setdefault(name, {"calls": 0, "wall_ns": 0})
        entry["calls"] += phase["calls"]
        entry["wall_ns"] += phase["wall_ns"]


def scenario(binaries, name, dataset_dir, reads, options):
    binary, bench_binary = binaries
    setup_options, prerequisites, measured = scenarios(dataset_dir, reads)[name]
    if name.startswith("quant") and not reads:
        raise SystemExit(f"scenario {name} needs a reads dataset")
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
            wall, rss = rnaa(binary, project, arguments, measure=True, metrics_path=metrics_path)
            report = json.loads(metrics_path.read_text())
            add_snapshots(totals, report["metrics"])
            wall_total += wall
            peak = max(peak, rss or 0)
            commands.append({"arguments": arguments, "wall_seconds": round(wall, 3),
                             "peak_rss_bytes": rss, "metrics": report["metrics"]})
        samples = len((dataset_dir / "samplesheet.tsv").read_text().splitlines()) - 1
        return {
            "scenario": name,
            "setup_seconds": round(setup_seconds, 3),
            "wall_seconds": round(wall_total, 3),
            "peak_rss_bytes": peak or None,
            "samples": samples,
            "commands": commands,
            "totals": totals,
            "derived": derived(name, totals, wall_total, project, dataset_dir, samples),
        }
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
    """Fail on deterministic counter regressions; wall time is never gated."""
    limits = json.loads(Path(path).read_text())
    failures = []
    for result in results:
        for key, maximum in limits.get(result["scenario"], {}).items():
            value = result["derived"].get(key, result["totals"]["counters"].get(key))
            if value is not None and value > maximum:
                failures.append(f"{result['scenario']}: {key}={value} exceeds {maximum}")
    if failures:
        raise SystemExit("counter regressions:\n" + "\n".join(failures))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dataset", choices=sorted(DATASETS), required=True)
    parser.add_argument("--scenario", action="append", required=True)
    parser.add_argument("--profile", choices=["release", "debug"], default="release")
    parser.add_argument("--cpu-threads", type=int, default=0)
    parser.add_argument("--memory-mb", type=int, default=0)
    parser.add_argument("--work-dir", default=None, help="Parent of temporary projects")
    parser.add_argument("--keep", action="store_true", help="Keep temporary projects")
    parser.add_argument("--output", type=Path, help="Write the JSON result here")
    parser.add_argument("--baseline", action="store_true",
                        help="Write to bench/baselines/<date>-<commit>-<dataset>.json")
    parser.add_argument("--check", type=Path, help="Counter limits to enforce (CI)")
    options = parser.parse_args()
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
        "resources": {"cpu_threads": options.cpu_threads, "memory_mb": options.memory_mb},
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
              + " ".join(f"{k}={v}" for k, v in result["derived"].items() if v is not None))
    if options.check:
        check_counters(results, options.check)
    if not output:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
