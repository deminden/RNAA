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

With --refs it instead runs `rnaa refs prepare` (release binary) on the
benchmark transcriptomes in bench/.cache/datasets (micro, matrix-ci, matrix;
create them with bench/run.py) and on two generated stress transcriptomes
(`branchy`: transcripts assembled from a shared pool of short exons, so
unitigs are short; `tiny`: 1.5 million 40 bp transcripts), at 1 and 8 index
threads, and applies the same bounds to the reference-build reservation.

With --de it runs the `de` scenario of bench/run.py on matrix-ci, matrix-48,
matrix-96 and matrix (12 to 200 samples, 8,000 to 200,000 transcripts) and
compares the DE stage's admitted memory (from the project's catalog events)
with the peak of the `rnaa deseq2` process.

With --quant it runs `rnaa quant` with one worker on micro, micro-ci and
reads-large (2 samples x 2 million fragments), at 1 and 8 threads, with and
without preprocessing. Quantification is checked (runs without preprocessing) as one run's
reservation, mapping/EM plus the shared index, against the command's peak;
preprocessing as the fasterp reservation against the peak of a command that
also quantifies, so its lower bound is conservative.
"""
import argparse
import sqlite3
import glob
import gzip
import random
import tempfile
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


def stress_transcriptome(kind, directory, transcripts):
    """Write a synthetic transcriptome and matching GTF (deterministic)."""
    if os.path.exists(os.path.join(directory, "transcripts.fa.gz")):
        return
    os.makedirs(directory, exist_ok=True)
    rng = random.Random(11)
    exons = ["".join(rng.choice("ACGT") for _ in range(rng.randint(35, 120))) for _ in range(20000)] \
        if kind == "branchy" else []
    with gzip.open(os.path.join(directory, "transcripts.fa.gz"), "wt", compresslevel=1) as fasta, \
            gzip.open(os.path.join(directory, "annotation.gtf.gz"), "wt", compresslevel=1) as gtf:
        for t in range(transcripts):
            if kind == "branchy":
                sequence = "".join(rng.choice(exons) for _ in range(rng.randint(4, 12)))
            else:
                sequence = "".join(rng.choice("ACGT") for _ in range(40))
            name = f"T{t:08d}"
            fasta.write(f">{name}\n{sequence}\n")
            gtf.write(f'chrS\tsynthetic\ttranscript\t1\t{len(sequence)}\t.\t+\t.\tgene_id "G{t // 3:08d}"; '
                      f'transcript_id "{name}"; gene_name "S{t // 3}"; gene_type "protein_coding"; '
                      f'transcript_type "protein_coding";\n')


def reference_runs(target_dir):
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    datasets = os.path.join(root, "bench", ".cache", "datasets")
    stress_transcriptome("branchy", os.path.join(datasets, "branchy"), 150_000)
    stress_transcriptome("tiny", os.path.join(datasets, "tiny"), 1_500_000)
    binary = os.path.join(target_dir, "release", "rnaa")
    time_flag = "-l" if platform.system() == "Darwin" else "-v"
    for threads in (1, 8):
        for name in ("micro", "matrix-ci", "matrix", "branchy", "tiny"):
            data = os.path.join(datasets, name)
            if not os.path.exists(os.path.join(data, "transcripts.fa.gz")):
                print(f"skipping {name}: dataset not generated (bench/run.py --dataset {name})")
                continue
            with tempfile.TemporaryDirectory() as work:
                project = os.path.join(work, "project")
                subprocess.run([binary, "--root", project, "init"], check=True, capture_output=True)
                config = os.path.join(project, "rnaa.toml")
                text = open(config).read()
                text = re.sub(r'custom_cdna = ".*"', f'custom_cdna = "{data}/transcripts.fa.gz"', text)
                text = re.sub(r'custom_gtf = ".*"', f'custom_gtf = "{data}/annotation.gtf.gz"', text)
                text = re.sub(r"memory_mb = \d+", "memory_mb = 400000", text, count=1)
                text = re.sub(r"index_threads = \d+", f"index_threads = {threads}", text)
                text = re.sub(r'pool_root = ".*"', f'pool_root = "{project}/resources"', text)
                open(config, "w").write(text)
                run = subprocess.run(["/usr/bin/time", time_flag, binary, "--root", project, "refs", "prepare"],
                                     capture_output=True, text=True, check=True)
                manifest = glob.glob(project + "/.rnaa_generations/*/payload/manifests/refs/*.json")[0]
                estimate = json.load(open(manifest))["parameters"]["resource_execution"]["estimate"]
                index = glob.glob(project + "/.rnaa_generations/*/payload/refs/*/kallisto.index")[0]
                yield (f"refs {name} t{threads}", estimate["memory_bytes"], peak_bytes(run.stderr),
                       {"index_estimate_bytes": estimate["index_bytes"], "index_bytes": os.path.getsize(index),
                        "kmer_positions": estimate["fasta"]["kmer_positions"],
                        "unique_kmers_upper": estimate["fasta"]["unique_kmers_upper"],
                        "transcripts": estimate["fasta"]["transcripts"]})


def de_runs():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    for name in ("matrix-ci", "matrix-48", "matrix-96", "matrix"):
        with tempfile.TemporaryDirectory() as work:
            output = os.path.join(work, "result.json")
            subprocess.run([sys.executable, os.path.join(root, "bench", "run.py"), "--dataset", name,
                            "--scenario", "de", "--keep", "--work-dir", work, "--output", output],
                           check=True, capture_output=True)
            peak = json.load(open(output))["results"][0]["commands"][0]["peak_rss_bytes"]
            catalog = glob.glob(os.path.join(work, "rnaa-bench-de-*", "project", "state.sqlite"))[0]
            admitted = None
            for (context,) in sqlite3.connect(catalog).execute(
                    "SELECT context_json FROM events WHERE stage = 'deseq2' "
                    "AND message = 'abundance input resources admitted'"):
                admitted = json.loads(context)
            yield (f"de {name}", admitted["memory_bytes"], peak,
                   {"output_estimate_bytes": admitted["estimate"]["output_bytes"]})


def find_estimate(value):
    if isinstance(value, dict):
        estimate = value.get("resource_estimate")
        if isinstance(estimate, dict) and "native_threads" in estimate:
            return estimate
        value = list(value.values())
    if isinstance(value, list):
        for item in value:
            found = find_estimate(item)
            if found:
                return found
    return None


def quant_runs(target_dir):
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    datasets = os.path.join(root, "bench", ".cache", "datasets")
    binary = os.path.join(target_dir, "release", "rnaa")
    bench = os.path.join(target_dir, "release", "rnaa-bench")
    time_flag = "-l" if platform.system() == "Darwin" else "-v"
    for name in ("micro", "micro-ci", "reads-large"):
        data = os.path.join(datasets, name)
        if not os.path.exists(os.path.join(data, "samplesheet.tsv")):
            print(f"skipping {name}: dataset not generated (bench/run.py --dataset {name})")
            continue
        for threads, preprocess in ((1, False), (8, False), (1, True), (8, True)):
            with tempfile.TemporaryDirectory() as work:
                project = os.path.join(work, "project")
                setup = [bench, "setup", binary, data, project, "--cpu-threads", "10", "--memory-mb", "24576"]
                subprocess.run(setup + (["--preprocess"] if preprocess else []), check=True, capture_output=True)
                config = os.path.join(project, "rnaa.toml")
                text = open(config).read()
                text = re.sub(r"(?m)^workers = \d+", "workers = 1", text)
                text = re.sub(r"(?m)^threads = \d+", f"threads = {threads}", text, count=1)
                text = re.sub(r"(?m)^preprocess_threads = \d+", f"preprocess_threads = {threads}", text)
                open(config, "w").write(text)
                run = subprocess.run(["/usr/bin/time", time_flag, binary, "--root", project, "quant"],
                                     capture_output=True, text=True, check=True)
                peak = peak_bytes(run.stderr)
                generations = os.path.join(project, ".rnaa_generations")
                quant = [json.load(open(path))["parameters"]["resource_execution"]["estimate"]
                         for path in glob.glob(generations + "/*/payload/quant/*/*/rnaa_quant_manifest.json")]
                one_run = max(e["run_memory_bytes"] for e in quant) + max(e["index_resident_bytes"] for e in quant)
                label = f"{name} t{threads}{' +pre' if preprocess else ''}"
                if not preprocess:
                    # With preprocessing the command's peak is fasterp's, not quant's.
                    yield (f"quant {label}", one_run, peak, {"runs": len(quant)})
                else:
                    estimates = [find_estimate(json.load(open(path)))
                                 for path in glob.glob(generations + "/*/payload/preprocess/*/fasterp/fasterp.json")]
                    reserved = max(e["memory_bytes"] for e in estimates if e)
                    yield (f"preprocess {label}", reserved, peak, {"runs": len(estimates)})


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--target-dir", default=os.environ.get("CARGO_TARGET_DIR", "target"))
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--json")
    parser.add_argument("--refs", action="store_true", help="calibrate reference index builds")
    parser.add_argument("--de", action="store_true", help="calibrate the DE stage")
    parser.add_argument("--quant", action="store_true", help="calibrate quantification and preprocessing")
    args = parser.parse_args()
    if args.refs or args.de or args.quant:
        results, failed = [], False
        if args.refs:
            runs = reference_runs(args.target_dir)
        elif args.de:
            runs = de_runs()
        else:
            runs = quant_runs(args.target_dir)
        for label, estimate, peak, extra in runs:
            ratio = estimate / peak
            ok = peak <= estimate <= MULTIPLE * peak
            failed |= not ok
            results.append({"probe": label, "estimate_bytes": estimate, "peak_bytes": peak,
                            "ratio": round(ratio, 2), "ok": ok, **extra})
            print(f"{label:22} reserved {estimate / 2**20:9.1f} MiB  peak {peak / 2**20:8.1f} MiB  "
                  f"ratio {ratio:5.2f}  {'ok' if ok else 'OUT OF BOUNDS'}")
        if args.json:
            with open(args.json, "w") as handle:
                json.dump({"multiple": MULTIPLE, "machine": platform.platform(), "runs": results}, handle, indent=2)
        return 1 if failed else 0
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
