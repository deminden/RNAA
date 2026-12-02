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

    cargo build --release -p rnaa-bench
    python3 bench/calibrate.py [--target-dir DIR] [--quick] [--json out.json]

With --refs it instead runs `rnaa refs prepare` (release binary) on the
benchmark transcriptomes in bench/.cache/datasets (micro, matrix-ci, matrix;
create them with bench/run.py) and on two generated stress transcriptomes
(`branchy`: transcripts assembled from a shared pool of short exons, so
unitigs are short; `tiny`: 1.5 million 40 bp transcripts), at 1 and 8 index
threads, and applies the same bounds to the reference-build reservation.
With --refs-human DIRECTORY it uses the pinned GENCODE 48 human files in
that directory and checks equality of the published digests across both builds.

With --refs-shared it measures local and shared reference builds across
scaled synthetic transcriptomes. It checks RSS against each phase's claim,
including short phases at release, then verifies the published payloads.

With --de it measures Wald fits on 12- to 200-sample cohorts, likelihood-ratio
fits on 12- to 96-sample cohorts, and Cook's refitting with ashr shrinkage.
The probe checks the completed fit, its registered HDF5 outputs, and its peak
combined reservation. Use --quick for the 12-sample Wald and likelihood-ratio
fits and the 48-sample shrinkage fit, or --de debug for the debug profile.

With --de-reference-rebuild it removes an annotation from the prepared
reference in a disposable project. It measures the rebuild and subsequent DE
within the same process.
With --corr-reference-rebuild it exercises the same repair with and without
correlation history, including the validation of the historical candidate.
With --shared-analysis-reference-rebuild it measures DE and correlation
consumers that repair a reference before reusing another project's results.
With --shared-quant-reference-rebuild it measures the same handoff for
shared count results.

With --normalize it measures native normalization over 12-, 48-, and
96-sample cohorts with four fitting threads and records all pool claims
and the digests of the resulting matrices. Use --normalize debug for a
locally built debug binary.

With --de-request it samples RSS while preparing normalization requests
for increasingly wide designs and sample sheets. With --de-publication it
measures final publication. Use --de-phases to check all seven reservations
in the same run of each fixture.

With --quant it tests micro-ci, micro, and reads-large at 1 and 8 threads.
Quantification runs with one worker and records the largest combined memory
reservation in the resource pool, including index loading. The preprocess probe
runs fasterp on one registered run in its own process and reads the actual engine
reservation. Add --quant-auto to measure quantification with automatic strand
inference and the positional index.
Use --quick to check only micro-ci or --quant-dataset NAME to select one
fixture. Use --quant-profile debug to measure locally built debug binaries.
With --quant-phase, check cold index loading, input scanning, mapping,
publication inspection and publication separately. Each phase checks the
combined reservation. Use --quant-phase debug for local debug binaries.
With --quant-reference-rebuild, check the same-process reference repair and
quantification handoff with one or two workers.

With --quant-concurrent it measures overlapping quantification and
preprocessing reservations. It compares one- and four-worker runs on the
same cohort, checks scientific request and output digests, and records
overlap from the resource catalog. Use --quick for micro-ci alone or
--quant-concurrent-mb to measure a particular pool capacity.

With --preprocess-long it measures isolated paired preprocessing with reads
up to 262,144 bases. It checks output digests and one decode per mate.

With --preprocess-publication it measures native preprocessing through the
quantification command, including publication with inactive run metadata.
Use --preprocess-publication debug to measure locally built debug binaries.

With --export it normalizes synthetic matrix datasets and measures TSV, CSV,
and AnnData exports. Each measured export reserves its own resources.
--quick checks only the 12-sample matrix.

With --export-large it measures the same formats on sealed native expression
matrices, including a source over 512 MiB, with separate inspection and write
measurements. Use --export-large debug for debug binaries or --quick for the
smaller matrix.

With --export-edges it measures TSV and CSV exports of sealed native sparse
edge tables by phase. Use --export-edges debug for debug binaries.

With --annotations it measures correlation annotation planning and writing
on prepared native edge tables and gene annotations. Use --annotations debug
for debug binaries.

With --selection it measures gene-selection inspection separately, then
checks the process peak of inspection plus writing against the selection
execution estimate. Use --selection debug for locally built debug binaries.

With --adjustment it measures residualization against a prepared nuisance
design, including a wide design with many batch levels. Use --adjustment
debug for locally built debug binaries.

With --corr-metadata it measures fresh CLI correlation over custom matrices
with wide samplesheets. It records the highest simultaneous reservation,
the admitted phases, and the model and numerical output digests.
With --corr-metadata-phase it samples resident memory during metadata
preparation, model planning, and model preparation on wider cohorts.
With --corr-execution-phase it measures model preparation, request
verification, adjustment, and top-k network preparation and execution.
With --corr-modules-phase it measures module enrichment, network preparation,
network execution, annotation, and publication in the same correlation command.

With --corr-publication it samples RSS during publication of dense results
from scaled native matrices, including a matrix with 8,192 samples.

With --module-pathways it measures module enrichment with many narrow
pathways and with wide pathways in the parallel permutation engine.

With --survey it measures combined exports and stratified surveys over
synthetic DE and correlation outputs, plus strict exports that validate
external matrices. Use --survey debug for debug binaries.

With --report it measures project Markdown over sealed analysis outputs and
wide run catalogs. The wide-run cases use a 128 MiB pool.
Use --report debug for debug binaries.

With --shared-quant and --shared-analysis it samples source discovery,
verification, copying, and publication under their combined active claims.
It verifies each consumer's scientific request and copied bytes.

With --retained it measures retained-view preview, migration and verification
over sealed correlation histories. Use --retained debug for debug binaries.

With --download one worker downloads synthetic gzip FASTQs and opaque
archives from a loopback server. The temporary resource pool records the
highest combined reservation. The RSS probe covers prefix scanning, transfer,
verification, and publication in local and shared stores.
Use --download debug for a locally built debug binary.

With --download-resume it interrupts an archive download, then samples
RSS while a new worker verifies the durable prefix before requesting a range.

With --download-verify it samples the verification phase in fresh
multi-lane downloads and when reusing complete archive caches offline.

With --download-publication it measures publication separately for
increasingly wide paired FASTQ groups in local and shared stores.

With --download-history it measures replacement publication with unrelated
scientific requests already recorded in the project catalog.

With --download-storage it measures the admitted active-size scan on
deep and wide synthetic project inventories. The gate refuses the download
before transfer and the RSS probe observes the active inspection claim.

With --archive-lookup PATH it gives the rnaa-ingest test executable a
loopback archive descriptor and checks its memory reservation and result.

With --extract it measures the owned extraction adapter and its child
processes on the two pinned public SRA archives. Supply --xsra and --sra-data.
Add --extract-retained to measure fresh extraction, reuse, and downstream
source validation with retained generations for each run.
"""
import argparse
import ctypes
import sqlite3
import gzip
import random
import tempfile
import json
import os
import platform
import re
import shutil
import subprocess
import sys
from contextlib import closing, contextmanager
from datetime import datetime, timezone
from functools import partial
from hashlib import md5, sha256, shake_256
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from io import TextIOWrapper
from itertools import product
from pathlib import Path
from threading import Event, Thread

import run as runner

MULTIPLE = 8.0
# Memory the stage reserves on top of the probe's reported working estimate:
# correlation adds a fixed 64 MiB process allowance
# (crates/rnaa/src/analysis/corr_execution.rs); modules reserve the plan as is.
RESERVED_EXTRA = {"correlation": 64 * 2**20, "modules": 0}

# (probe, genes, samples, k or top, block_rows, threads, method)
FULL = [
    ("correlation", 2000, 50, 20, 64, 4, "pearson"),
    ("correlation", 8000, 100, 20, 64, 4, "pearson"),
    ("correlation", 20000, 500, 20, 64, 8, "pearson"),
    ("correlation", 8000, 100, 20, 64, 4, "spearman"),
    ("correlation", 8000, 100, 20, 64, 4, "bicor"),
    ("correlation", 1500, 30, 20, 64, 4, "kendall"),
    ("correlation", 1000, 600, 20, 64, 4, "kendall"),
    ("correlation", 1000, 128, 20, 64, 4, "gaussian-rank"),
    ("correlation", 500, 64, 20, 64, 4, "dcor"),
    ("correlation", 1000, 128, 20, 64, 4, "dcor"),
    ("correlation", 500, 64, 20, 64, 4, "xi"),
    ("correlation", 1000, 128, 20, 64, 4, "xi"),
    ("modules", 2000, 30, 10, 64, 4, "spearman"),
    ("modules", 8000, 50, 10, 64, 4, "spearman"),
    ("modules", 60, 2000, 10, 64, 4, "spearman"),
]
QUICK = [run for run in FULL if run[1] <= 2000]
QUANT_DATASETS = ("micro-ci", "micro", "reads-large")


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


def scale_command(bench, probe, genes, samples, neighbors, block, threads, method):
    count = "--k" if probe == "correlation" else "--top"
    command = [bench, "analysis", probe, "--genes", str(genes), "--samples", str(samples),
               count, str(neighbors), "--block-rows", str(block), "--threads", str(threads)]
    if probe == "correlation":
        command.extend(["--method", method])
    return command


def scale_runs(bench, quick):
    for probe, genes, samples, k, block, threads, method in QUICK if quick else FULL:
        command = scale_command(bench, probe, genes, samples, k, block, threads, method)
        result, wall, peak = measure(command)
        report = json.loads(result.stdout)
        estimate = report["resource_estimate"]["working_bytes"] + RESERVED_EXTRA[probe]
        yield probe, estimate, peak, {
            "method": method, "genes": genes, "samples": samples, "threads": threads,
            "seconds": round(wall, 3), "output_sha256": report["output_sha256"],
        }


def module_pathway_runs(bench, quick):
    cases = [(512, 32, 2048, 20, 10000, 4)]
    if not quick:
        cases.extend([(512, 24, 256, 20, 1000, 1), (2048, 24, 128, 1500, 4000, 4)])
    for genes, samples, pathways, members, permutations, threads in cases:
        command = scale_command(bench, "modules", genes, samples, 10, 64, threads, "spearman")
        result, wall, peak = measure([*command, "--pathways", str(pathways), "--members",
                                      str(members), "--permutations", str(permutations)])
        report = json.loads(result.stdout)
        admission = report["resource_estimate"]
        if (admission["input_pathways"] != pathways or admission["filtered_pathways"]
                or admission["unmatched_gene_entries"] or not report["modules"]
                or len(report["output_sha256"]) != 6):
            raise RuntimeError("module calibration did not exercise the requested pathway shape")
        yield f"modules {pathways}x{members}", admission["working_bytes"], peak, {
            "genes": genes, "samples": samples, "pathways": pathways, "pathway_members": members,
            "permutations": permutations, "threads": threads, "modules": len(report["modules"]),
            "seconds": round(wall, 3), "output_bytes": report["output_bytes"],
            "output_sha256": report["output_sha256"],
        }


def stress_transcriptome(kind, directory, transcripts):
    """Write a synthetic transcriptome and matching GTF (deterministic)."""
    if os.path.exists(os.path.join(directory, "transcripts.fa.gz")):
        return
    os.makedirs(directory, exist_ok=True)
    rng = random.Random(11)
    exons = ["".join(rng.choice("ACGT") for _ in range(rng.randint(35, 120))) for _ in range(20000)] \
        if kind == "branchy" else []
    def writer(name):
        gzip_file = gzip.GzipFile(Path(directory) / name, "wb", compresslevel=1, mtime=0)
        return TextIOWrapper(gzip_file, encoding="ascii")

    with writer("transcripts.fa.gz") as fasta, writer("annotation.gtf.gz") as gtf:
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


def reference_runs(binary, human_dir):
    source_digests = {}
    if human_dir:
        cdna = human_dir / "gencode.v48.transcripts.fa.gz"
        gtf = human_dir / "gencode.v48.annotation.gtf.gz"
        for source, expected in (
            (cdna, "2eba5229ac297477577af52cd1e6ac7d9e353c741abfa5a8757d9af24331367f"),
            (gtf, "37a298c2b57e41988cfe12667134106523c69c24a1807347679d19e88aa1f4a9"),
        ):
            actual = digest_file(source, sha256())
            if actual != expected:
                raise ValueError(f"GENCODE 48 SHA-256 differs for {source}")
            source_digests[source.name] = actual
        cases = [("gencode-human-v48", cdna, gtf)]
    else:
        datasets = runner.ROOT / "bench" / ".cache" / "datasets"
        stress_transcriptome("branchy", datasets / "branchy", 150_000)
        stress_transcriptome("tiny", datasets / "tiny", 1_500_000)
        cases = [(name, datasets / name / "transcripts.fa.gz", datasets / name / "annotation.gtf.gz")
                 for name in ("micro", "matrix-ci", "matrix", "branchy", "tiny")]
    verified = {}
    memory_mb = 24 * 1024 if human_dir else 400000
    for threads, (name, cdna, gtf) in product((1, 8), cases):
        if not cdna.exists():
            print(f"skipping {name}: dataset not generated (bench/run.py --dataset {name})")
            continue
        with tempfile.TemporaryDirectory() as work:
            project = Path(work) / "project"
            command = [binary, "--root", project]
            runner.run([*command, "init"])
            config = project / "rnaa.toml"
            settings = config.read_text()
            for label, path in [("custom_cdna", cdna), ("custom_gtf", gtf), ("pool_root", project / "resources")]:
                value = json.dumps(str(path), ensure_ascii=False)
                settings = re.sub(rf'^{label} = .*$', lambda _: f"{label} = {value}", settings,
                                  flags=re.MULTILINE)
            settings = re.sub(r"^memory_mb = \d+", f"memory_mb = {memory_mb}", settings, flags=re.MULTILINE)
            settings = re.sub(r"^index_threads = \d+", f"index_threads = {threads}", settings, flags=re.MULTILINE)
            config.write_text(settings)
            _, wall, peak = measure([*command, "refs", "prepare"])
            manifest_path, = project.glob(".rnaa_generations/*/payload/manifests/refs/*.json")
            manifest = json.loads(manifest_path.read_text())
            params = manifest["parameters"]
            reservation = params["resource_execution"]["build_reservation"]["requested"]["memory_bytes"]
            estimate = params["resource_execution"]["estimate"]
            index, = project.glob(".rnaa_generations/*/payload/refs/*/kallisto.index")
            if params["index_threads"] != threads or index.stat().st_size > estimate["index_bytes"]:
                raise ValueError(f"{name} build differs from its admitted thread count or output size")
            extra = {"index_estimate_bytes": estimate["index_bytes"], "index_bytes": index.stat().st_size,
                     "kmer_positions": estimate["fasta"]["kmer_positions"],
                     "unique_kmers_upper": estimate["fasta"]["unique_kmers_upper"],
                     "transcripts": estimate["fasta"]["transcripts"], "wall_seconds": wall}
            if human_dir:
                payload = {Path(file["path"]).name: file["checksum"] for file in manifest["output_artifacts"]}
                if set(payload) != {"transcriptome.fa.gz", "annotations.gtf.gz", "kallisto.index",
                                    "tx2gene.tsv", "gene_annotation.tsv"} or len(manifest["output_artifacts"]) != 5:
                    raise ValueError(f"{name} reference manifest has an incomplete payload inventory")
                for file in manifest["output_artifacts"]:
                    actual = digest_file(Path(file["path"]), sha256())
                    if actual != file["checksum"]:
                        raise ValueError(f"published digest differs for {file['path']}")
                science = {"request_sha256": params["request_sha256"], "output_sha256": payload}
                if verified and verified != science:
                    raise ValueError(f"{name} reference changed with the index thread count")
                verified = science
                extra.update(science, input_sha256=source_digests, pool_memory_mb=memory_mb)
            yield f"refs {name} t{threads}", reservation, peak, extra


def shared_reference_runs(binary, quick):
    cases = [(20_000, 1), (80_000, 4)]
    if not quick:
        cases.append((320_000, 8))
    roles = {"transcriptome.fa.gz", "annotations.gtf.gz", "kallisto.index",
             "tx2gene.tsv", "gene_annotation.tsv"}
    phases = ("planning_setup", "fasta_plan", "gtf_plan", "build", "publication")
    for transcripts, threads in cases:
        with tempfile.TemporaryDirectory(prefix="rnaa-shared-ref-") as work:
            root = Path(work).resolve()
            inputs = root / "inputs"
            stress_transcriptome("tiny", inputs, transcripts)
            fasta = inputs / "transcripts.fa.gz"
            gtf = inputs / "annotation.gtf.gz"
            stable = None
            for shared in (None, root / "shared"):
                project = root / ("shared-project" if shared else "local-project")
                command = [binary, "--root", project]
                runner.run([*command, "init"])
                pool = project / "resources" / "reservations.sqlite"
                settings = {
                    "custom_cdna": json.dumps(str(fasta)), "custom_gtf": json.dumps(str(gtf)),
                    "pool_root": json.dumps(str(pool.parent)), "cpu_threads": str(threads),
                    "index_threads": str(threads), "memory_mb": "4096", "disk_headroom_mb": "64",
                }
                if shared:
                    settings["shared_root"] = json.dumps(str(shared))
                rewrite_settings(project / "rnaa.toml", settings)
                instrument_memory(pool)
                # The build owner keeps a zero-CPU control frame during publication.
                samplers = [ReservationRss(pool, f"refs.{phase}", active_cpu=(phase == "build") or None)
                            for phase in phases]
                log = project / "calibration.log"
                _, seconds, peak = measure_project(binary, project, ["refs", "prepare"], samplers, log=log)
                claims = reservation_peaks(pool)
                if "refs.source_verify" in claims:
                    raise RuntimeError("local reference calibration used remote source verification")
                trace = log.read_text()
                release_order = [phase for phase, _, _ in reservation_release_readings(trace)
                                 if phase in ("refs.publication", "refs.build")]
                if release_order != ["refs.publication", "refs.build"]:
                    raise RuntimeError(f"reference work outlived retained build memory: {release_order}")
                releases = record_release_samples(trace, claims, samplers, {"refs.planning_setup": 1})
                manifest_path, = project.glob(".rnaa_generations/*/payload/manifests/refs/*.json")
                manifest = json.loads(manifest_path.read_text())
                params = manifest["parameters"]
                files = manifest["output_artifacts"]
                expected = {Path(file["path"]).name: (file["bytes"], file["checksum"]) for file in files}
                if (expected.keys() != roles or len(files) != len(roles)
                        or params["index_threads"] != threads
                        or params["resource_execution"]["estimate"]["fasta"]["transcripts"] != transcripts):
                    raise RuntimeError("reference calibration did not produce the expected reference")
                verify_published_files(project, "kind GLOB 'REFERENCE_*'", expected, shared, "reference")
                science = {"request_sha256": params["request_sha256"],
                           "payload_sha256": {name: digest for name, (_, digest) in expected.items()}}
                if stable is not None and science != stable:
                    raise RuntimeError("shared reference publication changed the scientific payloads")
                stable = science
                kind = "shared" if shared else "local"
                details = {"transcripts": transcripts, "threads": threads, "shared": bool(shared),
                           "seconds": round(seconds, 3), "phase_max_admitted_bytes": claims,
                           "release_rss_samples": releases,
                           "process_peak_bytes": peak, **science}
                observed = (f"refs {kind} {transcripts} t{threads}", max(claims.values()), peak, details)
                yield from sampled_memory_runs(observed, samplers)


def reference_source_runs(probe, quick):
    phase = "refs.source_verify"
    block = (b"ACGT" * 31 + b"ACG\n") * 8192
    for mib in ((8,) if quick else (8, 32, 96)):
        with tempfile.TemporaryDirectory(prefix="rnaa-reference-source-") as work:
            root = Path(work).resolve()
            source = root / "reference.fa"
            with source.open("wb") as stream:
                stream.write(b">calibration\n")
                for _ in range(mib):
                    stream.write(block)
            size = source.stat().st_size
            publisher = digest_file(source, md5())
            expected = digest_file(source, sha256())
            pool = root / "pool" / "reservations.sqlite"
            instrument_memory(pool)
            samplers = [ReservationRss(pool, phase, interval=0.0005)]
            result, wall, peak = measure([
                "env", f"RNAA_CALIBRATION_ROOT={root}", f"RNAA_CALIBRATION_MD5={publisher}",
                probe, "--ignored", "--exact", "refs::source::tests::calibrate_cached_reference_source",
                "--nocapture",
            ], samplers)
            [resolution] = [line.removeprefix("reference source ") for line in result.stdout.splitlines()
                            if line.startswith("reference source ")]
            witness = json.loads(resolution)
            claims = reservation_peaks(pool)
            if (claims.keys() != {phase} or witness["kind"] != "REFERENCE_CDNA"
                    or witness["bytes"] != size or witness["checksum"] != expected):
                raise RuntimeError(f"reference source calibration observed an unexpected claim or input: {claims}")
            details = {"source_bytes": size, "publisher_md5": publisher, "source_sha256": expected,
                       "phase_max_admitted_bytes": claims, "seconds": round(wall, 3)}
            observed = f"cached reference {mib} MiB", claims[phase], peak, details
            yield from sampled_memory_runs(observed, samplers)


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


def de_runs(binary, quick):
    bench = binary.with_name("rnaa-bench")
    nested = ("matrix-ci",) if quick else ("matrix-ci", "matrix-48", "matrix-96")
    wald = nested if quick else (*nested, "matrix")
    refit = "matrix-48" if quick else "matrix-96"
    cases = [(name, "wald") for name in wald]
    cases.extend((name, "likelihood_ratio") for name in nested)
    cases.append((refit, "ashr"))
    for name, mode in cases:
        with tempfile.TemporaryDirectory(prefix="rnaa-de-calibration-") as work:
            project = Path(work) / "project"
            if mode == "ashr":
                data = Path(work) / "dataset"
                generator, _ = runner.DATASETS[name]
                runner.run([bench, generator[0], data, *generator[1:], "--spike-outliers"])
            else:
                data, _, _ = runner.dataset(bench, name)
            runner.run([bench, "setup", binary, data, project])
            yield from measure_de(binary, project, name, mode)


def de_reference_rebuild_runs(binary, quick):
    bench = binary.with_name("rnaa-bench")
    datasets = ("matrix-ci",) if quick else ("matrix-ci", "matrix-48", "matrix-96")
    for name in datasets:
        with tempfile.TemporaryDirectory(prefix="rnaa-de-rebuild-") as work:
            project = Path(work).resolve() / "project"
            data, _, _ = runner.dataset(bench, name)
            runner.run([bench, "setup", binary, data, project])
            invalidate_reference_annotation(project)
            yield from measure_de(binary, project, name, "wald", rebuild=True)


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


def measure_de(binary, project, name, mode, *, rebuild=False):
    pool = project / "resources" / "reservations.sqlite"
    instrument_memory(pool)
    lrt = mode == "likelihood_ratio"
    args = ["--reduced-design", "~ batch"] if lrt else runner.CONTRAST.copy()
    if mode == "ashr":
        args += ["--lfc-shrinkage", "ashr"]
    samplers = [ReservationRss(pool, f"deseq2.{phase}", interval=0.0005, active_cpu=True)
                for phase in DE_PHASES]
    if rebuild:
        samplers.extend(ReservationRss(pool, f"refs.{phase}", active_cpu=True)
                        for phase in ("build", "publication"))
    log = project / "calibration.log"
    _, wall, peak = measure_project(binary, project, ["deseq2", *args], samplers, log=log)
    phases = reservation_peaks(pool)
    releases = record_release_samples(log.read_text(), phases, samplers,
                                      {"deseq2.request-plan": 1,
                                       "deseq2.publication.inspect": 1})
    with closing(sqlite3.connect(project / "state.sqlite")) as catalog:
        claims = {
            message: json.loads(context)
            for message, context in catalog.execute(
                "SELECT message, context_json FROM events WHERE stage = 'deseq2' "
                "AND message IN ('abundance input resources admitted', 'shrinkage resources extended') "
                "ORDER BY rowid"
            )
        }
        [(request, artifacts)] = catalog.execute(
            "SELECT g.request_sha256, g.artifacts_json FROM generation_heads h "
            "JOIN artifact_generations g USING (generation_id) "
            "WHERE h.output_group='de' AND g.stage='deseq2'"
        ).fetchall()
    outputs = {Path(record["path"]).name: record for record in json.loads(artifacts)}
    manifest = Path(outputs["deseq2_manifest.json"]["path"])
    params = json.loads(manifest.read_text())["parameters"]
    refitted = params["outlier_refitted_genes"]
    initial = claims["abundance input resources admitted"]
    growth = claims.get("shrinkage resources extended")
    if mode == "ashr" and (not refitted or params["lfc_shrinkage"] != "ashr" or growth is None):
        raise RuntimeError("DE shrinkage fixture did not exercise both refitting and admitted shrinkage")
    if params["test"] != ("likelihood_ratio" if lrt else "wald"):
        raise RuntimeError(f"DE {mode} did not complete the expected statistical test")
    tables = {filename for filename in outputs if filename.startswith("de_") and filename.endswith(".h5")}
    if len(tables) != 1 or lrt != (tables == {"de_lrt.h5"}):
        raise RuntimeError(f"DE {mode} did not publish the expected result table: {tables}")
    digests = {}
    matrices = {"gene_counts.h5", "gene_norm_counts.h5", "size_factors.h5", "vst.h5"}
    for filename in sorted(matrices | tables):
        record = outputs[filename]
        digest = digest_file(Path(record["path"]), sha256())
        if digest != record["checksum"]:
            raise RuntimeError(f"DE {mode} output differs from its registered checksum: {filename}")
        digests[filename] = digest
    fit = (growth or initial)["memory_bytes"]
    if phases.get("deseq2.DE fit", 0) < fit:
        raise RuntimeError(f"DE {mode} calibration missed the fit reservation: {phases}")
    label = f"de {name}" + {"ashr": " ashr", "likelihood_ratio": " lrt"}.get(mode, "")
    if rebuild:
        label += " after reference rebuild"
    observed = label, max(phases.values()), peak, {
        "samples": len(params["samples"]), "genes": params["genes"],
        "test": params["test"], "reduced_design": params["reduced_design"],
        "refitted_genes": refitted, "shrinkage": params["lfc_shrinkage"],
        "initial_memory_bytes": initial["memory_bytes"],
        "lrt_memory_bytes": initial["estimate"]["lrt_memory_bytes"] if lrt else 0,
        "fit_admitted_bytes": fit, "phase_max_admitted_bytes": phases,
        "release_rss_samples": releases,
        "output_estimate_bytes": initial["estimate"]["output_bytes"],
        "request_sha256": request, "output_digests": digests,
        "seconds": round(wall, 3),
    }
    yield from sampled_memory_runs(observed, samplers)


def normalization_runs(binary, quick):
    bench = binary.with_name("rnaa-bench")
    datasets = ("matrix-ci",) if quick else ("matrix-ci", "matrix-48", "matrix-96")
    for name in datasets:
        data, _, _ = runner.dataset(bench, name)
        with tempfile.TemporaryDirectory(prefix="rnaa-normalize-calibration-") as work:
            project = Path(work) / "project"
            try:
                runner.run([bench, "setup", binary, data, project, "--cpu-threads", "4",
                            "--memory-mb", "6144", "--disk-headroom-mb", "64"])
            except subprocess.CalledProcessError as error:
                raise RuntimeError(f"normalization fixture setup failed for {name}: {error.stderr}") from error
            pool = project / "resources" / "reservations.sqlite"
            instrument_memory(pool)
            _, wall, peak = measure([binary, "--root", project, "normalize"])
            claims = reservation_peaks(pool)
            fit = claims.get("normalize.DE fit")
            if fit is None:
                raise RuntimeError("normalization calibration missed the fitting reservation")
            with closing(sqlite3.connect(project / "state.sqlite")) as catalog:
                (payload, request) = catalog.execute(
                    "SELECT g.payload_path, g.request_sha256 FROM generation_heads h "
                    "JOIN artifact_generations g ON h.generation_id=g.generation_id "
                    "WHERE h.output_group='de' AND g.stage='normalize'"
                ).fetchone()
                (gene_bound,) = catalog.execute(
                    "SELECT json_extract(context_json, '$.estimate.genes_upper') FROM events "
                    "WHERE stage='normalize' AND message='abundance input resources admitted' "
                    "ORDER BY rowid DESC LIMIT 1"
                ).fetchone()
            (manifest,) = Path(payload).rglob("deseq2_manifest.json")
            params = json.loads(manifest.read_text())["parameters"]
            if not isinstance(gene_bound, int) or gene_bound < params["genes"]:
                raise RuntimeError("normalization exceeded its admitted gene count")
            matrices = ("gene_counts.h5", "gene_norm_counts.h5", "vst.h5", "size_factors.h5")
            yield f"normalize {name}", max(claims.values()), peak, {
                "samples": len(params["samples"]), "genes": params["genes"], "admitted_genes": gene_bound,
                "dataset_manifest_sha256": digest_file(data / "MANIFEST.sha256", sha256()),
                "request_sha256": request,
                "fit_admitted_bytes": fit, "phase_max_admitted_bytes": claims,
                "seconds": round(wall, 3),
                "matrix_digests": {name: digest_file(manifest.with_name(name), sha256()) for name in matrices},
            }


DE_PHASES = (
    "request-plan", "request-prepare", "DE input inspection",
    "DE fit", "publication.inspect", "publication",
)


def de_request_runs(binary, quick, phases=("request-prepare",)):
    bench = binary.with_name("rnaa-bench")
    cases = [(48, 8, 256), (256, 32, 4096), (512, 24, 8192), (1024, 24, 8192)]
    for samples, levels, note_width in cases[1:2] if quick else cases:
        with tempfile.TemporaryDirectory(prefix="rnaa-de-request-") as work:
            root = Path(work).resolve()
            dataset, project = root / "data", root / "project"
            runner.run([bench, "matrix", dataset, "--samples", str(samples),
                        "--transcripts", "384"])
            runner.run([bench, "setup", binary, dataset, project, "--cpu-threads", "4",
                        "--memory-mb", "6144", "--disk-headroom-mb", "64"])
            with (project / "rnaa.toml").open("a") as config:
                config.write('\n[metadata.columns.group]\ntype = "factor"\n')
            sheet = project / "metadata" / "samplesheet.tsv"
            header, *rows = sheet.read_text().splitlines()
            with sheet.open("w") as stream:
                stream.write(f"{header}\tgroup\tnote\n")
                for index, row in enumerate(rows):
                    stream.write(f"{row}\tG{index % levels:03}\t{'x' * note_width}\n")
            pool = project / "resources" / "reservations.sqlite"
            instrument_memory(pool)
            samplers = [ReservationRss(pool, f"normalize.{phase}", interval=0.0001)
                        for phase in phases]
            _, wall, peak = measure_project(
                binary, project, ["normalize", "--design", "~ group + condition"], samplers,
            )
            claims = reservation_peaks(pool)
            with closing(sqlite3.connect(project / "state.sqlite")) as catalog:
                request, payload, artifacts, policy, request_json = catalog.execute(
                    "SELECT g.request_sha256, g.payload_path, g.artifacts_json, r.policy_sha256, r.request_json "
                    "FROM generation_heads h "
                    "JOIN artifact_generations g USING (generation_id) "
                    "JOIN scientific_requests r ON r.project_id=g.project_id AND r.request_sha256=g.request_sha256 "
                    "WHERE h.output_group='de' AND g.stage='normalize'"
                ).fetchone()
            (design,) = Path(payload).rglob("model_design.json")
            model = json.loads(design.read_text())
            if len(model["samples"]) != samples or len(model["coefficient_names"]) != levels + 1:
                raise RuntimeError("normalization did not publish the planned model dimensions")
            names = {"gene_counts.h5", "gene_norm_counts.h5", "size_factors.h5", "vst.h5"}
            files = {Path(record["path"]): record["checksum"] for record in json.loads(artifacts)
                     if Path(record["path"]).name in names}
            digests = {path.name: digest_file(path, sha256()) for path in files}
            if digests.keys() != names or digests != {path.name: digest for path, digest in files.items()}:
                raise RuntimeError("normalization matrices differ from the registered checksums")
            detail = {
                "samples": samples, "coefficients": levels + 1, "samplesheet_bytes": sheet.stat().st_size,
                "note_bytes_per_sample": note_width, "seconds": round(wall, 3), "process_peak_bytes": peak,
                "phase_max_admitted_bytes": claims,
                "request_sha256": request, "policy_sha256": policy,
                "catalog_request_sha256": sha256(request_json.encode()).hexdigest(), "output_sha256": digests,
            }
            for phase, sampler in zip(phases, samplers):
                name = "request" if phase == "request-prepare" else phase
                label = f"normalize {name} {samples}x{levels + 1}"
                admitted = claims.get(sampler.phase, 0)
                verify_sampled_reservation(sampler, admitted, label)
                yield label, admitted, sampler.peak_bytes, {
                    **detail, "phase": sampler.phase, "rss_samples": sampler.samples,
                    "uncovered_rss_samples": sampler.uncovered_samples,
                }


def quant_runs(binary, names, auto=False, phase_samples=False):
    bench = binary.with_name("rnaa-bench")
    modes = (False,) if auto or phase_samples else (False, True)
    for name in names:
        data, _, _ = runner.dataset(bench, name)
        rows = (data / "samplesheet.tsv").read_text().splitlines()[1:]
        runs = [line.split("\t", 1)[0] for line in rows]
        control = None
        for threads, preprocess in product((1, 8), modes):
            with tempfile.TemporaryDirectory() as work:
                project = Path(work) / "project"
                runner.run([bench, "setup", binary, data, project, "--cpu-threads", str(threads),
                            "--memory-mb", "24576"])
                if preprocess:
                    yield f"preprocess {name} t{threads}", *measure_preprocess(bench, project, runs[0], threads)
                    continue
                samplers = quant_samplers(project) if phase_samples else []
                observed = measure_quant(binary, project, name, runs, threads, auto,
                                         samplers=samplers)
                label, _, peak, details = observed
                if samplers:
                    if details["decoder_opens"] != 2 * len(runs) or details["decoded_scratch_bytes"]:
                        raise RuntimeError("quant phase calibration needs one decoder open per mate")
                    identity = (details["request_without_sampling_threads_sha256"],
                                details["abundance_sha256"])
                    if control is None:
                        control = identity
                    else:
                        if identity[0] != control[0]:
                            raise RuntimeError("quant requests differ outside the paired sampling thread count")
                        details["abundance_matches_single_thread"] = identity[1] == control[1]
                yield from sampled_memory_runs(observed, samplers, adaptive_phases=("quant.scan",))
                if samplers:
                    load = details["index_load_memory"]
                    yield f"{label} quant.index load", load["admitted_bytes"], load["peak_through_bytes"], {
                        **details, "phase": "quant.index load", "minimum_peak_bytes": load["resident_bytes"],
                        "process_peak_bytes": peak,
                    }


def quant_reference_rebuild_runs(binary, quick):
    bench = binary.with_name("rnaa-bench")
    with tempfile.TemporaryDirectory(prefix="rnaa-quant-repair-") as work:
        root = Path(work).resolve()
        data = root / "reads"
        runner.run([bench, "reads", data, "--genes", "4000", "--samples", "2", "--fragments", "18000"])
        runs = [row.split("\t", 1)[0] for row in (data / "samplesheet.tsv").read_text().splitlines()[1:]]
        previous = None
        for workers in ((1,) if quick else (1, 2)):
            project = root / f"workers-{workers}"
            runner.run([bench, "setup", binary, data, project, "--cpu-threads", "2", "--memory-mb", "4096"])
            observed, samplers = measure_quant_reference_rebuild(binary, project, runs, workers)
            details = observed[3]
            identity = details["request_sha256"], details["abundance_sha256"]
            if previous is not None and previous != identity:
                raise RuntimeError("concurrent quantification changed the repaired fixture's science")
            previous = identity
            phases = tuple(sampler.phase for sampler in samplers if sampler.phase.startswith("quant."))
            yield from sampled_memory_runs(observed, samplers, adaptive_phases=phases)


def measure_quant_reference_rebuild(binary, project, runs, workers):
    invalidate_reference_annotation(project)
    pool = project / "resources" / "reservations.sqlite"
    samplers = quant_samplers(project)
    samplers.extend(ReservationRss(pool, f"refs.{phase}", active_cpu=True)
                    for phase in ("build", "publication"))
    observed = measure_quant(binary, project, "reference rebuild", runs, 1, False,
                             workers=workers, samplers=samplers)
    _, claim, peak, details = observed
    with closing(sqlite3.connect(pool)) as catalog:
        active_workers, = catalog.execute(
            "SELECT max(mapping_workers) FROM calibration_memory WHERE phase='quant.run'"
        ).fetchone()
    if active_workers != workers:
        raise RuntimeError(f"quantification repair probe observed {active_workers} mapping workers, expected {workers}")
    details["max_mapping_workers"] = active_workers
    # The first cold scans can finish between pool polls. Before the loader
    # reports its first result, each scan's own claim must cover its RSS.
    log = (project / "quant-calibration.log").read_text()
    before_index_load, _, _ = log.partition("quant index load RSS")
    scan = samplers[0]
    cold_releases = [(memory, rss) for phase, memory, rss in reservation_release_readings(before_index_load)
                     if phase == scan.phase]
    if not cold_releases or any(rss <= 0 for _, rss in cold_releases):
        raise RuntimeError("quantification repair probe missed cold scan release RSS")
    for memory, rss in cold_releases:
        scan.record(rss, memory)
    details["cold_scan_release_rss"] = [{"claim_bytes": memory, "rss_bytes": rss}
                                        for memory, rss in cold_releases]
    # The pool audit keys a transition by its new claim. A scan can still be
    # active when a concurrent index grant raises the combined reservation.
    claims = details["phase_max_admitted_bytes"]
    for sampler in samplers:
        if sampler.phase in claims:
            claims[sampler.phase] = max(claims[sampler.phase], sampler.claim_bytes)
    if details["decoder_opens"] != 2 * len(runs) or details["decoded_scratch_bytes"]:
        raise RuntimeError("reference repair changed quantification's one-pass FASTQ read")
    return (f"quant reference rebuild workers={workers}", claim, peak, details), samplers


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


def measure_preprocess(bench, project, run, threads):
    pool = project / "resources" / "reservations.sqlite"
    instrument_memory(pool)
    result, _, peak = measure([bench, "preprocess", project, run, "--threads", str(threads)])
    claims = reservation_peaks(pool)
    path = Path(result.stdout.strip())
    report = json.loads(path.read_text())
    manifest_path = path.with_name("rnaa_preprocess_manifest.json")
    manifest = json.loads(manifest_path.read_text())
    execution = manifest["parameters"]["resource_execution"]
    estimate = execution["resource_estimate"]
    reserved = execution["resource_reservation"]["requested"]["memory_bytes"]
    if reserved != estimate["memory_bytes"]:
        raise RuntimeError("preprocess resource estimate differs from its engine reservation")
    if claims.get("preprocess.engine", 0) < reserved:
        raise RuntimeError("preprocess calibration missed its engine reservation")
    metadata_bytes = path.stat().st_size + manifest_path.stat().st_size
    if metadata_bytes > estimate["metadata_bytes"]:
        raise RuntimeError("preprocess metadata exceeded its admitted byte count")
    payloads = {}
    for output in manifest["output_artifacts"]:
        file = Path(output["path"])
        if file.name.endswith(".fastq.gz"):
            payloads[file.name] = digest_file(file, sha256())
            if payloads[file.name] != output["checksum"]:
                raise RuntimeError(f"trimmed output differs from its manifest: {file}")
    counters = manifest["parameters"]["execution_metrics"]["process_delta"]["counters"]
    return max(claims.values()), peak, {
        "runs": 1, "model": estimate["model"], "trimmed_sha256": payloads,
        "qc_sha256": sha256(json.dumps(report, sort_keys=True).encode()).hexdigest(),
        "report_bytes": path.stat().st_size, "metadata_cap_bytes": estimate["metadata_bytes"],
        "metadata_bytes": metadata_bytes, "phase_max_admitted_bytes": claims,
        "decoder_opens": counters["fastq_decode_passes"],
    }


def preprocess_long_runs(binary, quick):
    bench = binary.with_name("rnaa-bench")
    data, _, _ = runner.dataset(bench, "micro-ci")
    run = (data / "samplesheet.tsv").read_text().splitlines()[1].split("\t", 1)[0]
    cases = [(131072, 8, 2)] if quick else [
        (32768, 8, 1), (32768, 8, 2), (131072, 8, 1), (131072, 8, 2), (262144, 4, 2),
    ]
    memory = 512 if quick else 12288
    for length, fragments, threads in cases:
        with tempfile.TemporaryDirectory(prefix="rnaa-preprocess-long-") as name:
            project = Path(name) / "project"
            runner.run([bench, "setup", binary, data, project, "--cpu-threads", str(threads),
                        "--memory-mb", str(memory), "--disk-headroom-mb", "32"])
            with closing(sqlite3.connect(project / "state.sqlite")) as catalog:
                mates = catalog.execute(
                    "SELECT path FROM artifacts WHERE run_accession=? AND kind IN ('FASTQ_R1','FASTQ_R2') "
                    "ORDER BY kind", (run,)).fetchall()
                if len(mates) != 2:
                    raise RuntimeError("long-read calibration needs a paired fixture")
                for mate, ((filename,), pattern) in enumerate(zip(mates, (b"ACGT", b"TGCA")), 1):
                    path = Path(filename)
                    record = (f"@long/{mate}\n".encode() + pattern * (length // 4)
                              + b"\n+\n" + b"I" * length + b"\n")
                    encoded = gzip.compress(record * fragments, mtime=0)
                    staged = path.with_suffix(".long-read")
                    staged.write_bytes(encoded)
                    staged.replace(path)
                    catalog.execute("UPDATE artifacts SET bytes=?, checksum=? WHERE path=?",
                                    (len(encoded), sha256(encoded).hexdigest(), filename))
                catalog.commit()
            reserved, peak, extra = measure_preprocess(bench, project, run, threads)
            if extra["decoder_opens"] != 2 or len(extra["trimmed_sha256"]) != 2:
                raise RuntimeError("long-read preprocessing must produce both mates in one pass")
            with closing(sqlite3.connect(project / "state.sqlite")) as catalog:
                request, = catalog.execute(
                    "SELECT request_sha256 FROM job_attempts WHERE stage='preprocess'").fetchone()
            yield f"preprocess {length}bp t{threads}", reserved, peak, {
                "sequence_bases": length, "fragments": fragments, "threads": threads,
                "memory_mib": memory, "request_sha256": request, **extra,
            }


def quant_samplers(project):
    pool = project / "resources" / "reservations.sqlite"
    return [ReservationRss(pool, f"quant.{phase}", interval=0.0005)
            for phase in ("scan", "run", "publication.inspect", "publication")]


def quant_index_load_memory(log, claims, process_peak):
    pattern = (r"quant index load RSS memory_bytes=(\d+) peak_before_bytes=(\d+) "
               r"resident_bytes=(\d+) peak_through_bytes=(\d+)$")
    readings = re.findall(pattern, log.read_text(), flags=re.MULTILINE)
    if len(readings) != 1:
        raise RuntimeError(f"quant calibration needs one cold index load, observed {len(readings)}")
    admitted, before, resident, through = map(int, readings[0])
    if not (0 < admitted <= claims["quant.run"] and 0 < before <= through <= process_peak and resident > 0):
        raise RuntimeError(f"invalid cold index load measurement: {readings[0]}")
    return {"admitted_bytes": admitted, "peak_before_bytes": before,
            "resident_bytes": resident, "peak_through_bytes": max(resident, through)}


def quant_requests_without_sampling_threads(manifests, threads):
    digests = {}
    for manifest in manifests:
        params = manifest["parameters"]
        request = params["request"]
        scientific = request["parameters"].copy()
        if scientific.pop("paired_sampling_threads", None) != threads or params["threads"] != threads:
            raise RuntimeError(f"{manifest['id']} did not record {threads} paired sampling threads")
        comparable = {**request, "parameters": scientific}
        encoded = json.dumps(comparable, sort_keys=True, separators=(",", ":")).encode()
        digests[manifest["id"]] = sha256(encoded).hexdigest()
    return digests


def measure_quant(binary, project, name, runs, threads, auto, *, workers=1, preprocess=False,
                  samplers=()):
    pool = project / "resources" / "reservations.sqlite"
    instrument_memory(pool)
    strand = "auto" if auto else "unstranded"
    metrics_path = project / "quant-metrics.json"
    flags = ["--preprocess", "--preprocess-strict", "--preprocess-threads", str(threads)] \
        if preprocess else ["--no-preprocess"]
    command = [binary, "--root", project, "--metrics-json", metrics_path,
               "quant", *flags, "--strand", strand, "--workers", str(workers),
               "--threads", str(threads), "--worker-budget", str(threads * workers)]
    log = project / "quant-calibration.log"
    if samplers:
        command[1:1] = ["--log-file", log]
    _, wall, peak = measure(command, samplers, trace=bool(samplers))
    claims = reservation_peaks(pool)
    if not {"quant.index", "quant.run"} <= claims.keys():
        raise RuntimeError(f"quant calibration missed an admission phase: {sorted(claims)}")
    manifests = [json.loads(path.read_text()) for path in project.glob(
        ".rnaa_generations/*/payload/quant/*/*/rnaa_quant_manifest.json")]
    if sorted(runs) != sorted(manifest["id"] for manifest in manifests):
        raise RuntimeError("quant calibration did not publish every requested library")
    extra = {"runs": len(runs), "strand": strand, "seconds": round(wall, 3),
             "request_sha256": {m["id"]: m["parameters"]["request_sha256"] for m in manifests},
             "phase_max_admitted_bytes": claims}
    if samplers:
        extra["index_load_memory"] = quant_index_load_memory(log, claims, peak)
        extra["request_without_sampling_threads_sha256"] = quant_requests_without_sampling_threads(
            manifests, threads,
        )
    if auto:
        orientations = [manifest["parameters"]["library_orientation"] for manifest in manifests]
        if any(not item or not item["position_annotations"] or not item["sampled_fragments"]
               for item in orientations):
            raise RuntimeError("quant calibration did not sample a positional index")
        extra["applied_orientation"] = {manifest["id"]: item["applied"]
                                        for manifest, item in zip(manifests, orientations)}
    abundance = {}
    for manifest in manifests:
        [artifact] = [item for item in manifest["output_artifacts"] if item["kind"] == "ABUNDANCE.H5"]
        digest = digest_file(Path(artifact["path"]), sha256())
        if digest != artifact["checksum"]:
            raise RuntimeError(f"quant abundance differs from its manifest: {artifact['path']}")
        abundance[manifest["id"]] = digest
    extra["abundance_sha256"] = abundance
    counters = json.loads(metrics_path.read_text())["metrics"]["counters"]
    extra["decoder_opens"] = counters["fastq_decode_passes"]
    extra["decoded_scratch_bytes"] = counters["temp_bytes_written"]
    label = "quant auto" if auto else "quant"
    return f"{label} {name} t{threads}", max(claims.values()), peak, extra


def quant_concurrent_runs(binary, quick, memory_mib=None):
    """Measure both the solo and shared-index cases at a fixed thread count."""
    bench = binary.with_name("rnaa-bench")
    require_overlap = memory_mib is None
    memory_mib = 1024 if memory_mib is None else memory_mib
    for name in ("micro-ci",) if quick else ("micro-ci", "micro"):
        data, _, _ = runner.dataset(bench, name)
        runs = [line.split("\t", 1)[0] for line in (data / "samplesheet.tsv").read_text().splitlines()[1:]]
        for preprocess in (False, True):
            control = None
            for workers in (1, 4):
                with tempfile.TemporaryDirectory(prefix="rnaa-concurrent-memory-") as work:
                    project = Path(work) / "project"
                    runner.run([bench, "setup", binary, data, project, "--cpu-threads", str(workers),
                                "--memory-mb", str(memory_mib), "--disk-headroom-mb", "64"])
                    _, admitted, peak, extra = measure_quant(
                        binary, project, name, runs, 1, False, workers=workers, preprocess=preprocess,
                    )
                    pool = project / "resources" / "reservations.sqlite"
                    with closing(sqlite3.connect(pool)) as catalog:
                        mapping, trimming, mixed = catalog.execute(
                            "SELECT max(mapping_workers), max(preprocess_workers), "
                            "max(mapping_workers>0 AND preprocess_workers>0) FROM calibration_memory"
                        ).fetchone()
                    overlap = require_overlap and workers > 1
                    if not 1 <= mapping <= workers or (overlap and mapping < 2):
                        raise RuntimeError(f"unexpected mapping overlap for {workers} workers: {mapping}")
                    if preprocess and (not 1 <= trimming <= workers or (overlap and (trimming < 2 or not mixed))):
                        raise RuntimeError("preprocessing calibration did not exercise the expected overlap")
                    trimmed = concurrent_preprocess_outputs(project, runs) if preprocess else {}
                    outputs = (extra["request_sha256"], extra["abundance_sha256"], trimmed)
                    if control is not None and outputs != control:
                        raise RuntimeError("changing scheduler concurrency changed scientific results")
                    control = outputs
                    if (extra["decoder_opens"] != len(runs) * (4 if preprocess else 2)
                            or extra["decoded_scratch_bytes"]):
                        raise RuntimeError("cohort calibration expected one decoder open per mate per stage")
                    stage = "preprocess + quant" if preprocess else "quant"
                    yield f"{stage} {name} w{workers}", admitted, peak, {
                        **extra, "workers": workers, "memory_mib": memory_mib,
                        "max_mapping_workers": mapping, "max_preprocess_workers": trimming,
                        "mixed_engine_overlap": bool(mixed), "preprocessing": trimmed,
                    }


def concurrent_preprocess_outputs(project, runs):
    with closing(sqlite3.connect(project / "state.sqlite")) as catalog:
        requests = dict(catalog.execute(
            "SELECT g.subject,g.request_sha256 FROM generation_heads h JOIN artifact_generations g "
            "ON g.generation_id=h.generation_id WHERE h.output_group='preprocess'"
        ))
        members = catalog.execute(
            "SELECT run_accession,kind,path,checksum,bytes FROM artifacts "
            "WHERE kind IN ('FASTQ_TRIMMED_R1','FASTQ_TRIMMED_R2','PREPROCESS_REPORT')"
        ).fetchall()
    if requests.keys() != set(runs):
        raise RuntimeError("preprocessing did not publish a generation for each library")
    outputs = {run: {} for run in runs}
    for run, kind, name, checksum, size in members:
        path = Path(name)
        if path.stat().st_size != size or digest_file(path, sha256()) != checksum:
            raise RuntimeError(f"preprocessing output differs from its registration: {path}")
        if kind in outputs[run]:
            raise RuntimeError(f"duplicate {kind} registration for {run}")
        outputs[run][kind] = checksum
    if any(len(files) != 3 for files in outputs.values()):
        raise RuntimeError("preprocessing calibration expected two trimmed mates and one QC report")
    return {"request_sha256": requests, "output_sha256": outputs}


def split_preprocess_mates(catalog, project_id, lanes):
    pairs = catalog.execute(
        "SELECT kind, path FROM artifacts WHERE run_accession='SYN0001' "
        "AND kind IN ('FASTQ_R1','FASTQ_R2') ORDER BY kind"
    ).fetchall()
    if len(pairs) != 2:
        raise RuntimeError("preprocessing phase calibration needs paired reads")
    for mate, (kind, name) in enumerate(pairs, 1):
        path = Path(name)
        lines = gzip.decompress(path.read_bytes()).splitlines(keepends=True)
        fragments, remainder = divmod(len(lines), 4)
        if remainder or fragments < lanes:
            raise RuntimeError("preprocessing fixture cannot fill all its lanes")
        for lane in range(lanes):
            start = 4 * (lane * fragments // lanes)
            end = 4 * ((lane + 1) * fragments // lanes)
            output = path.with_name(f"SYN0001.L{lane:03d}.R{mate}.fastq.gz")
            encoded = gzip.compress(b"".join(lines[start:end]), mtime=0)
            output.write_bytes(encoded)
            catalog.execute(
                "INSERT INTO artifacts (project_id,run_accession,kind,path,checksum_type,checksum,bytes,created_at) "
                "VALUES (?,'SYN0001',?,?,'sha256',?,?,'2026-01-01')",
                (project_id, kind, str(output), sha256(encoded).hexdigest(), len(encoded)),
            )
        catalog.execute("DELETE FROM artifacts WHERE project_id=? AND path=?", (project_id, name))
        path.unlink()


def preprocess_publication_runs(binary, quick, phase_samples=False):
    bench = binary.with_name("rnaa-bench")
    with tempfile.TemporaryDirectory(prefix="rnaa-preprocess-publication-") as work:
        root = Path(work).resolve()
        data = root / "reads"
        runner.run([bench, "reads", data, "--genes", "4", "--samples", "1", "--fragments", "4000"])
        cases = [(0, 4096)] if quick else [(0, 4096), (64, 4096), (256, 4096), (256, 512)]
        for inactive, memory_mb in cases:
            project = root / f"runs-{inactive}-{memory_mb}"
            pool = project / "resources" / "reservations.sqlite"
            phases = ("capture", "engine", "publication.inspect", "publication") if phase_samples else ()
            samplers = [ReservationRss(pool, f"preprocess.{phase}", interval=0.0005,
                                       active_cpu=(phase == "publication.inspect") or None) for phase in phases]
            lanes = (64 if inactive >= 256 else 32) if phase_samples else 1
            observed = measure_preprocess_publication(binary, data, project, inactive, memory_mb,
                                                       samplers, lanes)
            yield from sampled_memory_runs(observed, samplers)


def measure_preprocess_publication(binary, data, project, inactive, memory_mb, samplers=(), lanes=1):
    runner.run([binary.with_name("rnaa-bench"), "setup", binary, data, project,
                "--cpu-threads", "1", "--memory-mb", str(memory_mb), "--disk-headroom-mb", "64",
                "--preprocess"])
    with closing(sqlite3.connect(project / "state.sqlite")) as catalog:
        project_id, = catalog.execute("SELECT project_id FROM projects").fetchone()
        if lanes > 1:
            split_preprocess_mates(catalog, project_id, lanes)
        catalog.executemany(
            "INSERT INTO runs(project_id,study_accession,run_accession,library_layout,"
            "remote_files_json,state,updated_at) "
            "VALUES(?,'INACTIVE',?,'PAIRED','[]','RESOLVED','2026-01-01')",
            ((project_id, f"INACTIVE{i:04}") for i in range(inactive)),
        )
        catalog.executemany("INSERT INTO run_metadata VALUES(?,?,'archived_description',?,'2026-01-01')",
                            ((project_id, f"INACTIVE{i:04}", "é" * 16384) for i in range(inactive)))
        catalog.commit()
    pool = project / "resources" / "reservations.sqlite"
    instrument_memory(pool)
    metrics_path = project / "metrics.json"
    command = [binary, "--root", project, "--metrics-json", metrics_path, "quant", "--preprocess",
               "--preprocess-strict", "--strand", "unstranded", "--workers", "1", "--threads", "1",
               "--preprocess-threads", "1", "--worker-budget", "1"]
    _, wall, peak = measure(command, samplers)
    claims = reservation_peaks(pool)
    if not {"preprocess.engine", "preprocess.publication", "quant.publication"} <= claims.keys():
        raise RuntimeError(f"preprocessing calibration missed a reservation: {claims}")
    with closing(sqlite3.connect(project / "state.sqlite")) as catalog:
        requests = dict(catalog.execute(
            "SELECT g.output_group,g.request_sha256 FROM generation_heads h "
            "JOIN artifact_generations g ON g.generation_id=h.generation_id WHERE h.subject='SYN0001'"
        ))
        qc, = catalog.execute(
            "SELECT mode,total_reads_before,passed_reads,failed_reads,gate_passed FROM preprocess_qc "
            "WHERE run_accession='SYN0001'"
        ).fetchall()
        outputs = catalog.execute(
            "SELECT kind,path,checksum FROM artifacts WHERE run_accession='SYN0001' "
            "AND kind IN ('FASTQ_TRIMMED_R1','FASTQ_TRIMMED_R2','ABUNDANCE_H5')"
        ).fetchall()
    if requests.keys() != {"preprocess", "quant"} or not (qc[2] and qc[-1]) or len(outputs) != 3:
        raise RuntimeError("calibration did not publish a passing paired library and its counts")
    digests = {kind: digest_file(Path(path), sha256()) for kind, path, _ in outputs}
    if digests != {kind: checksum for kind, _, checksum in outputs}:
        raise RuntimeError("calibration output files differ from their registered digests")
    counters = json.loads(metrics_path.read_text())["metrics"]["counters"]
    if samplers and (counters["fastq_decode_passes"] != 2 * (lanes + 1) or counters["temp_bytes_written"]):
        raise RuntimeError("preprocessing calibration needs one decoder open per mate per stage")
    return f"preprocess publication {inactive} at {memory_mb} MiB", max(claims.values()), peak, {
        "inactive_runs": inactive, "lanes": lanes, "memory_mb": memory_mb, "phase_max_admitted_bytes": claims,
        "seconds": round(wall, 3), "request_sha256": requests, "output_sha256": digests,
        "qc": dict(zip(("mode", "total_reads", "passed_reads", "failed_reads", "gate_passed"), qc)),
        "decoder_opens": counters["fastq_decode_passes"], "decoded_scratch_bytes": counters["temp_bytes_written"],
    }


def export_runs(target_dir, quick):
    binary = Path(target_dir).resolve() / "release" / "rnaa"
    bench = binary.with_name("rnaa-bench")
    datasets = ("matrix-ci",) if quick else ("matrix-ci", "matrix-48", "matrix-96", "matrix")
    for name in datasets:
        data, _, _ = runner.dataset(bench, name)
        with tempfile.TemporaryDirectory(prefix="rnaa-export-calibration-") as work:
            project = Path(work) / "project"
            subprocess.run(
                [bench, "setup", binary, data, project, "--cpu-threads", "8",
                 "--memory-mb", "24576"],
                check=True, capture_output=True,
            )
            runner.rnaa(binary, project, ["normalize"], measure=False)
            yield from normalized_exports(binary, project, name)


def normalized_exports(binary, project, name, expected=None):
    pool = export_phase_pool(project) if expected else None
    for fmt in ("tsv", "csv", "h5ad"):
        result, peak, admission, phases = measure_export(
            binary, project, ["export", "--what", "normalized", "--format", fmt], pool
        )
        detail = {"format": fmt, **admission}
        if expected:
            detail.update(verify_matrix_export(result.stdout, fmt, *expected))
        # Each projection has its own disk claim. Use the same available space
        # for the next format in this disposable project.
        directory = export_directory(result.stdout, "export")
        if directory.resolve().parent != (project / "exports").resolve():
            raise RuntimeError("export returned a path outside the calibration project's exports")
        shutil.rmtree(directory)
        yield from export_memory_runs(f"export {name} {fmt}", peak, detail, phases)


def large_export_runs(binary, quick):
    bench = binary.with_name("rnaa-bench")
    shapes = [(16_384, 128)]
    if not quick:
        shapes.append((131_072, 520))
    for genes, samples in shapes:
        with tempfile.TemporaryDirectory(prefix="rnaa-large-export-") as work:
            project = Path(work) / "project"
            result = runner.run([bench, "export-matrix", project,
                                 "--genes", str(genes), "--samples", str(samples)])
            matrix = Path(result.stdout.strip())
            if (matrix.stat().st_size > 512 * 2**20) != (genes * samples * 8 > 512 * 2**20):
                raise RuntimeError("fixture falls on the wrong side of the 512 MiB threshold")
            name = f"{genes}x{samples}"
            yield from normalized_exports(binary, project, name, (matrix, genes, samples))


def verify_matrix_export(stdout, fmt, matrix, genes, samples):
    manifest, _ = verified_export(stdout, "export")
    # The export manifest records the source order; AnnData transposes X.
    dimensions = ({"gene_norm_counts.h5ad": (genes, samples)} if fmt == "h5ad" else
                  {f"gene_norm_counts.{fmt}": (genes, samples + 1),
                   f"gene_norm_counts_annotated.{fmt}": (genes, samples + 3)})
    entries = {Path(entry["output"]).name: entry for entry in manifest["files"]
               if entry["source"]["kind"] == "NORM_COUNTS"}
    matrix_bytes = matrix.stat().st_size
    if entries.keys() != dimensions.keys():
        raise RuntimeError("export is missing a native matrix projection")
    matrix_sha256 = digest_file(matrix, sha256())
    for name, entry in entries.items():
        source = entry["source"]
        if (entry["rows"], entry["columns"]) != dimensions[name] or (
            Path(source["path"]) != matrix or source["bytes"] != matrix_bytes
                or source["checksum"] != matrix_sha256
        ):
            raise RuntimeError(f"{name} differs from the sealed benchmark matrix")
    return {"genes": genes, "samples": samples, "matrix_bytes": matrix_bytes,
            "matrix_sha256": matrix_sha256,
            "output_sha256": {name: entry["output_sha256"] for name, entry in entries.items()}}


def edge_export_runs(binary, quick):
    for rows in (50_000,) if quick else (50_000, 400_000, 1_000_000):
        with tempfile.TemporaryDirectory(prefix="rnaa-sparse-export-") as work:
            project = Path(work) / "project"
            source = edge_export_fixture(binary.with_name("rnaa-bench"), project, rows)
            rewrite_settings(project / "rnaa.toml", {"memory_mb": "128"})
            pool = export_phase_pool(project)
            for fmt in ("tsv", "csv"):
                yield from measure_edge_export(binary, project, source, rows, fmt, pool)


def edge_export_fixture(bench, project, rows):
    return Path(runner.run([bench, "export-edges", project, str(rows)]).stdout.strip())

def annotation_runs(bench, quick):
    cases = [(2_000, 50_000, 16)]
    if not quick:
        cases.extend([(20_000, 400_000, 32), (96_000, 400_000, 160),
                      (96_000, 50_000, 480)])
    for genes, rows, width in cases:
        with tempfile.TemporaryDirectory(prefix="rnaa-annotations-") as work:
            root = Path(work).resolve()
            source = edge_export_fixture(bench, root / "project", rows)
            table = root / source.name
            shutil.copyfile(source, table)
            annotation = root / "gene_annotation.tsv"
            with annotation.open("w") as output:
                output.write("gene_id\tgene_name\tgene_biotype\n")
                for gene in range(genes):
                    # Put the wide names outside the edge table's gene range.
                    label = f"Symbol{gene:06}"
                    if gene >= rows // 1_000 + 1_000:
                        label = label.ljust(width, "N")
                    output.write(f"GENE{gene:06}\t{label}\tprotein_coding\n")
            result, wall, peak = measure([bench, "analysis", "annotate", annotation, table])
            report = json.loads(result.stdout)
            (sidecar,) = map(Path, report["outputs"])
            if sidecar != root / "edges_topk_annotated.h5":
                raise RuntimeError(f"unexpected correlation annotation output: {sidecar}")
            inspection = 64 * 2**20
            estimate = max(inspection, report["execution_bytes"])
            yield f"annotate {genes}x{rows}/{width}", estimate, peak, {
                "genes": genes, "rows": rows, "wide_symbol_bytes": width,
                "seconds": round(wall, 3), "inspection_bytes": inspection,
                "execution_bytes": report["execution_bytes"],
                "annotation_bytes": annotation.stat().st_size,
                "output_limit_bytes": report["output_limit_bytes"],
                "output_bytes": sidecar.stat().st_size,
                "output_sha256": digest_file(sidecar, sha256()),
            }

def selection_runs(bench, quick):
    cases = [(4_096, 32, "topvar:512")]
    if not quick:
        cases.extend([(32_768, 128, "topvar:8192"), (65_536, 64, "regex:^GENE0[0-3]")])
    for genes, samples, selector in cases:
        with tempfile.TemporaryDirectory(prefix="rnaa-selection-calibration-") as work:
            root = Path(work).resolve()
            fixture = runner.run([bench, "export-matrix", root / "project", "--genes", str(genes),
                                  "--samples", str(samples)])
            source = Path(fixture.stdout.strip())
            command = [bench, "analysis", "select", source, selector]
            label = f"selection {genes}x{samples}"
            detail = {"genes": genes, "samples": samples, "selector": selector,
                      "source_bytes": source.stat().st_size}
            result, wall, peak = measure(command)
            plan = json.loads(result.stdout)
            yield (f"{label} inspect", plan["inspection_bytes"], peak,
                   {**detail, "seconds": round(wall, 3)})
            output = root / "selection.h5"
            result, wall, peak = measure([*command, output])
            actual = output.stat().st_size
            if json.loads(result.stdout) != plan or not 0 < actual <= plan["output_limit_bytes"]:
                raise RuntimeError(f"{label} disagrees with its selection plan")
            yield (f"{label} execute", plan["execution_bytes"], peak,
                   {**detail, "seconds": round(wall, 3), "output_bytes": actual,
                    "output_limit_bytes": plan["output_limit_bytes"],
                    "output_sha256": digest_file(output, sha256())})

def adjustment_runs(bench, quick):
    cases = [(2_048, 32, 4)]
    if not quick:
        cases.extend([(32_768, 96, 8), (256, 2_048, 128)])
    for genes, samples, coefficients in cases:
        with tempfile.TemporaryDirectory(prefix="rnaa-adjustment-calibration-") as work:
            root = Path(work).resolve()
            project, sheet, design = root / "project", root / "samples.tsv", root / "design.json"
            fixture = runner.run([bench, "export-matrix", project, "--genes", str(genes),
                                  "--samples", str(samples)])
            source = Path(fixture.stdout.strip())
            with sheet.open("w") as stream:
                stream.write("sample_id\tbatch\n")
                for sample in range(samples):
                    stream.write(f"SAMPLE{sample:04}\tB{sample % coefficients:03}\n")
            runner.run([bench, "analysis", "prepare-adjustment", source, sheet, design])
            command = [bench, "analysis", "adjust", source, sheet, design]
            label = f"adjust {genes}x{samples}/{coefficients}"
            detail = {"genes": genes, "samples": samples, "coefficients": coefficients,
                      "source_bytes": source.stat().st_size}
            result, wall, peak = measure(command)
            plan = json.loads(result.stdout)
            if plan["coefficients"] != coefficients:
                raise RuntimeError(f"{label} did not build the intended model")
            yield (f"{label} inspect", plan["inspection_bytes"], peak,
                   {**detail, "seconds": round(wall, 3)})
            result, wall, peak = measure([*command, project])
            matrix, model = (project / "corr" / name
                             for name in ("adjusted_matrix.h5", "model_design.json"))
            if (json.loads(result.stdout) != plan
                    or not 0 < matrix.stat().st_size <= plan["matrix_limit_bytes"]
                    or not 0 < model.stat().st_size == plan["model_limit_bytes"]):
                raise RuntimeError(f"{label} disagrees with its output plan")
            yield (f"{label} execute", plan["execution_bytes"], peak,
                   {**detail, "seconds": round(wall, 3),
                    "matrix_limit_bytes": plan["matrix_limit_bytes"],
                    "matrix_bytes": matrix.stat().st_size,
                    "model_bytes": model.stat().st_size,
                    "matrix_sha256": digest_file(matrix, sha256()),
                    "model_sha256": digest_file(model, sha256())})


def correlation_runs(binary, quick, phase_samples=None):
    bench = binary.with_name("rnaa-bench")
    phases = ("corr.metadata-prepare", "corr.model-plan", "corr.model-prepare")
    modules = phase_samples == "modules"
    rebuild = phase_samples == "reference-rebuild"
    cache = phase_samples == "cache" or rebuild
    if rebuild:
        handoff = ("refs.build", "refs.publication", "corr.metadata-inspect", "corr.metadata-prepare")
        phases = (*handoff, "corr.compute", "corr.model-plan", "corr.model-prepare", "corr.execution-check",
                  "corr.selection-inspect", "corr.select", "corr.adjust-inspect", "corr.adjust",
                  "corr.prepare-network", "corr.network", "corr.annotation-inspect", "corr.annotate",
                  "corr.publication-inspect", "corr.publish")
        datasets = {12: "matrix-ci", 48: "matrix-48"}
        cases = [(12, 4, 2, 8192, 256), (48, 8, 4, 4096, 512)]
        if quick:
            cases = cases[:1]
    elif modules:
        phases = ("corr.prepare-network", "corr.modules", "corr.network",
                  "corr.annotation-inspect", "corr.annotate", "corr.publish")
        cases = [(24, 4, 0, 0, 128), (64, 8, 0, 0, 384), (128, 12, 0, 0, 1024),
                 (256, 32, 8, 24576, 256)]
        if quick:
            cases = cases[-1:]
    elif phase_samples == "execution":
        phases = ("corr.model-prepare", "corr.execution-check", "corr.adjust-inspect",
                  "corr.adjust", "corr.prepare-network", "corr.network")
        cases = [(128, 8, 8, 1024, 512), (384, 16, 8, 1024, 1024), (768, 24, 8, 1024, 1536)]
        if quick:
            cases = cases[1:2]
    elif phase_samples == "metadata":
        cases = [(192, 16, 8, 4096, 64), (512, 24, 8, 4096, 64), (1024, 32, 8, 4096, 64)]
        if quick:
            cases = cases[1:2]
    elif cache:
        phases = ("corr.metadata-inspect", "corr.compute", "corr.selection-inspect",
                  "corr.select", "corr.publication-inspect")
        # Each sheet exceeds the small cache-validation envelope.
        cases = [(48, 4, 2, 2048, 128), (192, 8, 4, 1024, 256), (384, 16, 8, 2048, 512)]
        if quick:
            cases = cases[:1]
    else:
        cases = [(24, 4, 16, 1024, 64), (96, 8, 24, 512, 64), (192, 32, 24, 512, 64),
                 (192, 16, 8, 4096, 64)]
        if quick:
            cases = cases[:1]
    for samples, batches, fields, width, genes in cases:
        with tempfile.TemporaryDirectory(prefix="rnaa-corr-metadata-") as work:
            root = Path(work).resolve()
            dataset, project = root / "dataset", root / "project"
            if rebuild:
                dataset, _, _ = runner.dataset(bench, datasets[samples])
            else:
                runner.run([bench, "matrix", dataset, "--samples", str(samples),
                            "--transcripts", str(genes)])
            runner.run([bench, "setup", binary, dataset, project, "--cpu-threads", "2",
                        "--memory-mb", "4096", "--disk-headroom-mb", "64"])
            sheet = project / "metadata" / "samplesheet.tsv"
            original = sheet.read_text().splitlines()
            if len(original) != samples + 1:
                raise RuntimeError("wrong cohort size in correlation fixture")
            with sheet.open("w") as stream:
                stream.write(original[0] + "".join(f"\tnote{i:02}" for i in range(fields)) + "\n")
                for i, line in enumerate(original[1:]):
                    run, condition, _ = line.split("\t")
                    note = (f"n{i:04}" * width)[:width]
                    stream.write(f"{run}\t{condition}\tB{i % batches:03}" + ("\t" + note) * fields + "\n")
            matrix = root / "expression.tsv"
            rng = random.Random(20261123)
            with matrix.open("w") as stream:
                stream.write("gene_id" + "".join(f"\tBIO{i:04}" for i in range(samples)) + "\n")
                for gene in range(genes):
                    expression = (str(rng.randrange(1, 100_000)) for _ in range(samples))
                    stream.write(f"SYNG{gene:06}\t" + "\t".join(expression) + "\n")
            pool = project / "resources" / "reservations.sqlite"
            instrument_memory(pool)

            command = ["corr", "--matrix", matrix, "--model", "~ batch", "--out", "edges:topk=10"]
            if modules:
                gmt = root / "pathways.gmt"
                module_shape = write_module_pathways(gmt, genes)
                command.extend(["--module-gmt", gmt, "--module-min-size", "4", "--module-top", "16",
                                "--fgsea-permutations", str(module_shape["permutations"])])
            log = root / "calibration.log"
            if cache:
                command.extend(("--geneset", f"topvar:{genes // 2}"))
            names = ("model_design.json", "adjusted_matrix.h5", "edges_topk.h5", "sample_metadata.tsv")
            if cache:
                names += ("selected_matrix.h5",)
            if rebuild:
                names += ("edges_topk_annotated.h5",)
            if modules:
                names += ("edges_topk_annotated.h5", "modules_top_genes.tsv",
                          "module_membership.tsv", "module_eigengenes.tsv",
                          "module_t_values.tsv", "module_fgsea.tsv", "module_ora.tsv")
            shape = {
                "samples": samples, "genes": genes, "coefficients": batches,
                "note_fields": fields, "note_width_bytes": width,
                "samplesheet_bytes": sheet.stat().st_size,
            }
            if rebuild:
                yield from correlation_reference_rebuild(
                    binary, project, pool, command, log, phases, names, shape,
                )
                continue
            samplers = [ReservationRss(pool, phase, interval=0.0001)
                        for phase in phases] if phase_samples else []
            _, wall, peak = measure_project(binary, project, command, samplers, log=log if cache else None)
            claims = reservation_peaks(pool)
            if not set(phases) <= claims.keys():
                raise RuntimeError(f"correlation did not admit every measured phase: {claims}")
            head, files, digests = correlation_payload(project, names, shape)
            _, payload, request, _ = head
            details = {**shape, "seconds": round(wall, 3), "phase_max_admitted_bytes": claims,
                       "request_sha256": request, "output_sha256": digests}
            label = (f"corr {genes}x{samples}" if phase_samples == "execution"
                     else f"corr metadata {samples}x{fields}/{width}")
            if modules:
                details.update(module_calibration_result(Path(payload), module_shape))
                label = f"corr modules {genes}x{samples}"
            if cache:
                label = f"corr cache {genes}x{samples}"
                short = ("corr.metadata-inspect", "corr.compute", "corr.publication-inspect")
                details["release_rss_samples"] = record_release_samples(
                    log.read_text(), claims, samplers, dict.fromkeys(short, 1))
                yield from sampled_memory_runs((f"{label} fresh", max(claims.values()), peak, details), samplers)
                yield from correlation_cache_reuse(binary, project, pool, command, head, files, details, label)
                continue
            if not samplers or modules:
                yield label, max(claims.values()), peak, details
            for sampler in samplers:
                verify_sampled_reservation(sampler, claims[sampler.phase], label)
                yield f"{label} {sampler.phase}", sampler.claim_bytes, sampler.peak_bytes, {
                    **details, "phase": sampler.phase, "rss_samples": sampler.samples,
                    "uncovered_rss_samples": sampler.uncovered_samples, "process_peak_bytes": peak,
                }


def correlation_head(project):
    with closing(sqlite3.connect(project / "state.sqlite")) as catalog:
        return catalog.execute("""
            SELECT g.generation_id, g.payload_path, g.request_sha256, g.inventory_json
            FROM generation_heads h JOIN artifact_generations g ON h.generation_id=g.generation_id
            WHERE h.output_group='corr'
        """).fetchone()


def correlation_payload(project, names, shape):
    head = correlation_head(project)
    _, payload, _, inventory = head
    files = [next(Path(payload).rglob(name)) for name in names]
    model = json.loads(files[0].read_text())
    if len(model["samples"]) != shape["samples"] or len(model["coefficient_names"]) != shape["coefficients"]:
        raise RuntimeError("unexpected correlation model dimensions")
    digests = {path.name: digest_file(path, sha256()) for path in files}
    sealed = {Path(item["path"]): item["checksum"] for item in json.loads(inventory)["files"]}
    if any(sealed.get(path) != digests[path.name] for path in files):
        raise RuntimeError("correlation metadata or matrix differs from its sealed digest")
    return head, files, digests


def correlation_reference_rebuild(binary, project, pool, command, log, fresh_phases, names, shape):
    previous = None
    short_phases = ("corr.metadata-inspect", "corr.compute", "corr.model-plan", "corr.execution-check",
                    "corr.selection-inspect", "corr.adjust-inspect", "corr.prepare-network",
                    "corr.annotation-inspect", "corr.publication-inspect")
    for label in ("fresh", "with history"):
        invalidate_reference_annotation(project)
        clear_reservation_peaks(pool)
        log.unlink(missing_ok=True)
        samplers = [ReservationRss(pool, phase, interval=0.0005, active_cpu=True)
                    for phase in (*fresh_phases, "corr.cache-inspect", "corr.cache-validate")]
        _, wall, peak = measure_project(binary, project, command, samplers, log=log)
        claims = reservation_peaks(pool)
        required = set(fresh_phases)
        if previous is not None:
            required = {"refs.build", "refs.publication", "corr.metadata-inspect",
                        "corr.metadata-prepare", "corr.cache-inspect", "corr.cache-validate"}
        if not required <= claims.keys():
            raise RuntimeError(f"missing correlation handoff reservations: {required - claims.keys()}")
        samplers = [sampler for sampler in samplers if sampler.phase in claims]
        expected = {phase: 1 for phase in (*short_phases, "corr.cache-inspect") if phase in claims}
        releases = record_release_samples(log.read_text(), claims, samplers, expected)
        head, _, digests = correlation_payload(project, names, shape)
        if previous is not None and digests != previous[1]:
            raise RuntimeError("a repeated reference repair changed correlation payloads")
        details = {**shape, "seconds": round(wall, 3), "phase_max_admitted_bytes": claims,
                   "request_sha256": head[2], "output_sha256": digests, "release_rss_samples": releases,
                   "reused_generation": previous is not None and head[0] == previous[0]}
        previous = (head[0], digests)
        probe = f"corr reference rebuild {shape['genes']}x{shape['samples']} {label}"
        yield from sampled_memory_runs((probe, max(claims.values()), peak, details), samplers)


def correlation_cache_reuse(binary, project, pool, command, head, files, details, label):
    clear_reservation_peaks(pool)
    phases = ("corr.cache-inspect", "corr.cache-validate")
    samplers = [ReservationRss(pool, phase, interval=0.0005, active_cpu=True) for phase in phases]
    log = project / "cache-calibration.log"
    _, wall, peak = measure_project(binary, project, command, samplers, log=log)
    claims = reservation_peaks(pool)
    metadata = {"corr.metadata-inspect", "corr.metadata-prepare"}
    if not set(phases) <= claims.keys() <= set(phases) | metadata or correlation_head(project) != head:
        raise RuntimeError(f"warm {label} did not reuse its sealed generation: {claims}")
    releases = record_release_samples(log.read_text(), claims, samplers, {phases[0]: 1})
    digests = {path.name: digest_file(path, sha256()) for path in files}
    if digests != details["output_sha256"]:
        raise RuntimeError(f"warm {label} changed its sealed output files")
    observed = f"{label} reused", max(claims.values()), peak, {
        **details, "seconds": round(wall, 3), "phase_max_admitted_bytes": claims,
        "release_rss_samples": releases,
    }
    yield from sampled_memory_runs(observed, samplers)


def write_module_pathways(gmt, genes):
    members = genes // 8
    with gmt.open("w") as stream:
        for index in range(genes):
            group = (f"SYNG{(index + offset) % genes:06}" for offset in range(members))
            stream.write(f"SET_{index:06}\tsynthetic\t" + "\t".join(group) + "\n")
    return {"input_pathways": genes, "members_per_pathway": members, "permutations": 2 * genes}


def module_calibration_result(payload, expected):
    manifest, = payload.rglob("module_fgsea_manifest.json")
    params = json.loads(manifest.read_text())["parameters"]
    admission = params["admission"]
    if (params["permutations"] != expected["permutations"]
            or admission["input_pathways"] != expected["input_pathways"]
            or admission["filtered_pathways"] or admission["unmatched_gene_entries"]
            or not params["modules"]):
        raise RuntimeError("module calibration did not enrich the expected pathways")
    return {**expected, "detected_modules": len(params["modules"]),
            "module_plan_bytes": admission["working_bytes"]}


def correlation_publication_runs(binary, quick):
    bench = binary.with_name("rnaa-bench")
    dataset, _, _ = runner.dataset(bench, "matrix-ci")
    cases = [(768, 4096)] if quick else [(128, 128), (256, 2048), (768, 4096), (1536, 8192)]
    names = {"adjusted_matrix.h5", "corr_dense.h5"}
    phase = "corr.publish"
    for genes, samples in cases:
        with tempfile.TemporaryDirectory(prefix="rnaa-corr-publication-") as work:
            root = Path(work).resolve()
            fixture = runner.run([bench, "export-matrix", root / "source", "--genes", str(genes),
                                  "--samples", str(samples)])
            matrix = root / "expression.h5"
            shutil.copyfile(fixture.stdout.strip(), matrix)
            project = root / "project"
            runner.run([bench, "setup", binary, dataset, project, "--cpu-threads", "4",
                        "--memory-mb", "4096", "--disk-headroom-mb", "0"])
            pool = project / "resources" / "reservations.sqlite"
            instrument_memory(pool)
            publication = ReservationRss(pool, phase)
            metrics = root / "metrics.json"
            _, wall, peak = measure([binary, "--metrics-json", metrics, "--root", project,
                                     "corr", "--matrix", matrix, "--geneset", "all",
                                     "--adjust", "none", "--method", "pearson", "--out", "dense"],
                                    observe=publication.observe)
            claims = reservation_peaks(pool)
            if not publication.samples or publication.claim_bytes != claims.get(phase):
                raise RuntimeError(f"RSS sampler missed the peak {phase} claim for {genes}x{samples}")
            with closing(sqlite3.connect(project / "state.sqlite")) as catalog:
                request, = catalog.execute(
                    "SELECT g.request_sha256 FROM generation_heads h JOIN artifact_generations g "
                    "USING(generation_id) WHERE h.output_group='corr'"
                ).fetchone()
                files = catalog.execute(
                    "SELECT path,checksum FROM artifacts WHERE kind IN ('ADJUSTED_MATRIX','CORR_DENSE')"
                ).fetchall()
            digests = {Path(path).name: digest_file(Path(path), sha256()) for path, _ in files}
            expected = {Path(path).name: checksum for path, checksum in files}
            if len(files) != len(names) or digests.keys() != names or digests != expected:
                raise RuntimeError(f"correlation payloads differ from their registrations for {genes}x{samples}")
            counters = json.loads(metrics.read_text())["metrics"]["counters"]
            yield f"corr publication {genes}x{samples}", publication.claim_bytes, publication.peak_bytes, {
                "genes": genes, "samples": samples, "matrix_bytes": matrix.stat().st_size,
                "seconds": round(wall, 3), "process_peak_bytes": peak,
                "phase_max_admitted_bytes": claims, "publication_rss_samples": publication.samples,
                "request_sha256": request, "output_sha256": digests,
                "digest_bytes_hdf5": counters["digest_bytes_hdf5"],
            }


def measure_edge_export(binary, project, source, rows, fmt, pool):
    result, peak, admission, phases = measure_export(
        binary, project, ["export", "--what", "correlation", "--format", fmt], pool
    )
    manifest, _ = verified_export(result.stdout, "export")
    (entry,) = (entry for entry in manifest["files"] if entry["source"]["kind"] == "CORR_EDGES")
    observed = entry["source"]
    if ((entry["rows"], entry["columns"]) != (rows, 5)
            or Path(observed["path"]) != source or observed["bytes"] != source.stat().st_size
            or observed["checksum"] != digest_file(source, sha256())):
        raise RuntimeError("export differs from the sealed benchmark edge table")
    yield from export_memory_runs(f"export edges-{rows} {fmt}", peak, {
        "rows": rows, "format": fmt, "source_bytes": observed["bytes"],
        "source_sha256": observed["checksum"], "output_bytes": entry["output_bytes"],
        "output_sha256": entry["output_sha256"], **admission,
    }, phases)


def export_directory(stdout, stage):
    return Path(next(line.split("\t", 1)[1] for line in stdout.splitlines()
                     if line.startswith(f"{stage}\t")))


def verified_export(stdout, stage):
    directory = export_directory(stdout, stage)
    manifest = json.loads((directory / f"{stage}-manifest.json").read_text())
    digests = {}
    for entry in manifest["files"]:
        name = entry["output"]
        path = directory / name
        if (name in digests or path.stat().st_size != entry["output_bytes"]
                or digest_file(path, sha256()) != entry["output_sha256"]):
            raise RuntimeError(f"{stage} payload differs from its manifest: {name}")
        digests[name] = entry["output_sha256"]
    return manifest, digests


def export_admission(project, stage):
    with sqlite3.connect(project / "state.sqlite") as catalog:
        (context,) = catalog.execute("""
            SELECT context_json FROM events WHERE stage = ? AND message = 'export resources admitted'
            ORDER BY id DESC LIMIT 1
        """, (stage,)).fetchone()
    return json.loads(context)


def export_phase_pool(project):
    pool = project / "resources" / "reservations.sqlite"
    instrument_memory(pool)
    return pool


def measure_export(binary, project, arguments, pool):
    stage = arguments[0]
    samplers = []
    if pool is not None:
        clear_reservation_peaks(pool)
        samplers = [ReservationRss(pool, f"{stage}.{phase}", interval=0.0001)
                    for phase in ("inspect", "write")]
    result, wall, peak = measure_project(binary, project, arguments, samplers)
    admission = export_admission(project, stage)
    if samplers:
        claims = reservation_peaks(pool)
        expected = {f"{stage}.inspect": admission["inspection_memory_bytes"],
                    f"{stage}.write": admission["memory_bytes"]}
        if claims != expected:
            raise RuntimeError(f"{stage} reservations differ from its admission event: {claims} != {expected}")
        for sampler in samplers:
            verify_sampled_reservation(sampler, claims[sampler.phase], stage)
    return result, peak, {"seconds": round(wall, 3), **admission}, samplers


def export_memory_runs(label, peak, detail, samplers):
    yield label, max(detail["memory_bytes"], detail["inspection_memory_bytes"]), peak, detail
    for sampler in samplers:
        yield (f"{label} {sampler.phase}", sampler.claim_bytes, sampler.peak_bytes,
               {**detail, "phase": sampler.phase, "rss_samples": sampler.samples,
                "uncovered_rss_samples": sampler.uncovered_samples,
                "process_peak_bytes": peak})


def measure_assembled_export(binary, project, arguments, pool):
    stage = arguments[0]
    result, peak, admission, phases = measure_export(binary, project, arguments, pool)
    manifest, digests = verified_export(result.stdout, stage)
    if {head["output_group"] for head in manifest["generations"]} != {"de", "corr"}:
        raise RuntimeError(f"{stage} calibration must include both DE and correlation")
    tables = {entry["output"]: digests[entry["output"]] for entry in manifest["files"]
              if entry["source"]["kind"] != "MANIFEST"}
    return peak, {"output_sha256": tables, **admission}, phases


def survey_runs(binary, quick):
    bench = binary.with_name("rnaa-bench")
    transcripts = 8000
    for samples in (12,) if quick else (12, 48, 96):
        with tempfile.TemporaryDirectory(prefix="rnaa-survey-calibration-") as work:
            root = Path(work)
            data, project = root / "matrix", root / "project"
            runner.run([bench, "matrix", data, "--samples", str(samples),
                        "--transcripts", str(transcripts)])
            runner.run([bench, "setup", binary, data, project, "--cpu-threads", "4",
                        "--memory-mb", "6144", "--disk-headroom-mb", "64"])
            runner.rnaa(binary, project, ["deseq2", *runner.CONTRAST], measure=False)
            pool = export_phase_pool(project)
            for network, genes in (("edges:topk=8", 400), ("dense", 1300)):
                runner.rnaa(binary, project, runner.corr(network, f"topvar:{genes}"), measure=False)
                for arguments in (["export", "--what", "all"], ["survey", "--stratify", "condition"]):
                    peak, extra, phases = measure_assembled_export(
                        binary, project, [*arguments, "--require-current-design"], pool,
                    )
                    yield from export_memory_runs(f"{arguments[0]} {samples} {network}", peak, {
                        "samples": samples, "transcripts": transcripts, "network": network,
                        "correlation_genes": genes, **extra,
                    }, phases)
    yield from external_export_runs(binary, quick)


def external_export_runs(binary, quick):
    bench = binary.with_name("rnaa-bench")
    data, _, _ = runner.dataset(bench, "matrix-ci")
    samples = 12
    cases = [(12000, "tsv")]
    if not quick:
        cases.extend([(60000, "tsv"), (60000, "h5")])
    for genes, fmt in cases:
        with tempfile.TemporaryDirectory(prefix="rnaa-external-export-") as work:
            root = Path(work).resolve()
            project = root / "project"
            runner.run([bench, "setup", binary, data, project, "--cpu-threads", "2",
                        "--memory-mb", "6144", "--disk-headroom-mb", "64"])
            if fmt == "h5":
                source = root / "source"
                runner.run([bench, "export-matrix", source, "--genes", str(genes),
                            "--samples", str(samples)])
                payload, = source.glob(".rnaa_generations/*/payload/gene_norm_counts.h5")
                matrix = root / "expression.h5"
                shutil.move(payload, matrix)
                sheet = project / "metadata" / "samplesheet.tsv"
                header, *rows = sheet.read_text().splitlines()
                rows = [line + f"\tSAMPLE{i:04}" for i, line in enumerate(rows)]
                sheet.write_text("\n".join([header + "\tsample_id", *rows]) + "\n")
            else:
                matrix = root / "expression.tsv"
                write_external_matrix(matrix, genes, samples)
            config = project / "rnaa.toml"
            text = config.read_text().replace("[corr]\n", f"[corr]\nmatrix = {json.dumps(str(matrix))}\n", 1)
            text = re.sub(r"^geneset = .*", 'geneset = "topvar:100"', text, flags=re.M)
            config.write_text(re.sub(r"^output = .*", 'output = "edges:topk=5"', text, flags=re.M))
            runner.rnaa(binary, project, ["corr"], measure=False)
            arguments = ["export", "--what", "correlation", "--require-current"]
            result, peak, admission, phases = measure_export(
                binary, project, arguments, export_phase_pool(project)
            )
            manifest, outputs = verified_export(result.stdout, "export")
            proof = manifest["current_request_validation"]
            if not proof["external_matrix"]["bytes_match_request"]:
                raise RuntimeError("external matrix export did not check the recorded request")
            yield from export_memory_runs(f"current external {fmt} export {genes}x{samples}", peak, {
                "genes": genes, "samples": samples, "matrix_bytes": matrix.stat().st_size,
                "format": fmt, "output_sha256": outputs,
                "request_proof": proof, **admission,
            }, phases)


def write_external_matrix(path, genes, samples):
    with path.open("w") as out:
        out.write("gene_id" + "".join(f"\tBIO{i:04}" for i in range(samples)) + "\n")
        for gene in range(genes):
            values = ((gene * (17 + s) + s * 37 + gene % 107 * (s + 5)) % 99991
                      for s in range(samples))
            row = "\t".join(f"{value}.000000000000000000000" for value in values)
            out.write(f"SYNG{gene:06}\t{row}\n")


class QuietOrigin(SimpleHTTPRequestHandler):
    def log_message(self, *_):
        pass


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


def digest_file(path, checksum):
    with path.open("rb") as payload:
        for chunk in iter(lambda: payload.read(65536), b""):
            checksum.update(chunk)
    return checksum.hexdigest()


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


def measure_shared_quant_reuse(binary, consumer, command, *, rebuild=False):
    pool = consumer / "resources" / "reservations.sqlite"
    instrument_memory(pool)
    phases = ("quant.shared_result.inspect", "quant.shared_result.validate",
              "quant.shared_result.copy", "quant.publication")
    log = None
    if rebuild:
        invalidate_reference_annotation(consumer)
        log = consumer / "shared-quant-calibration.log"
        phases += ("refs.build", "refs.publication", "quant.publication.inspect")
    samplers = [ReservationRss(pool, phase, interval=0.0005,
                               active_cpu=(phase == "refs.build" or phase.endswith(".inspect")) or None)
                for phase in phases]
    _, wall, peak = measure_project(binary, consumer, command, samplers, log=log)
    claims = reservation_peaks(pool)
    if log is not None:
        runs = (consumer / "metadata/samplesheet.tsv").read_text().splitlines()[1:]
        record_release_samples(log.read_text(), claims, samplers, {"quant.publication.inspect": len(runs)})
    return peak, {"phase_max_admitted_bytes": claims, "seconds": round(wall, 3)}, samplers


def shared_quant_runs(binary, quick, *, rebuild=False):
    command = ["quant", "--no-preprocess", "--strand", "unstranded", "--workers", "1",
               "--threads", "2", "--worker-budget", "2"]

    def outputs(project):
        with closing(sqlite3.connect(project / "state.sqlite")) as catalog:
            heads = catalog.execute(
                "SELECT g.subject,g.generation_id,g.request_sha256,g.payload_path FROM generation_heads h "
                "JOIN artifact_generations g ON g.generation_id=h.generation_id WHERE h.output_group='quant'"
            ).fetchall()
        if {row[0] for row in heads} != expected_runs:
            raise RuntimeError("shared quantification fixture did not publish every library")
        outputs = {}
        for run, generation, request, payload in heads:
            (manifest,) = Path(payload).rglob("rnaa_quant_manifest.json")
            parameters = json.loads(manifest.read_text())["parameters"]
            digests = {name: digest_file(manifest.with_name(name), sha256())
                       for name in ("abundance.h5", "run_info.json")}
            run_info = json.loads(manifest.with_name("run_info.json").read_text())
            del run_info["start_time"]
            digests["run_info_without_start_time"] = sha256(
                json.dumps(run_info, sort_keys=True, separators=(",", ":")).encode()
            ).hexdigest()
            outputs[run] = (generation, request, digests, parameters)
        return outputs

    with tempfile.TemporaryDirectory(prefix="rnaa-shared-quant-") as work:
        root = Path(work).resolve()
        bench = binary.with_name("rnaa-bench")
        if rebuild:
            data = root / "reads"
            runner.run([bench, "reads", data, "--genes", "4000", "--samples", "2", "--fragments", "18000"])
        else:
            data, _, _ = runner.dataset(bench, "micro-ci")
        expected_runs = {line.split("\t", 1)[0] for line in (data / "samplesheet.tsv").read_text().splitlines()[1:]}
        for history in ((0,) if quick or rebuild else (0, 192, 384)):
            case = root / f"history-{history}"
            case.mkdir()
            producer, consumer, shared = (case / name for name in ("producer", "consumer", "shared"))
            setup_shared_project(binary, data, producer, shared, 2)
            measure([binary, "--root", producer, *command])
            expected = outputs(producer)
            with closing(sqlite3.connect(producer / "state.sqlite")) as catalog:
                # Synthetic unrelated requests exercise the old project-wide
                # byte sum without fabricating files in the verified generation.
                project_id, = catalog.execute("SELECT project_id FROM projects").fetchone()
                for index in range(history):
                    value = json.dumps({"algorithm_version": 1, "dependencies": {}, "engines": {},
                                        "inputs": [], "parameters": {"id": index, "note": "x" * 16384},
                                        "schema_version": 1, "stage": "calibration"},
                                       separators=(",", ":"), sort_keys=True)
                    digest = sha256(value.encode()).hexdigest()
                    catalog.execute("INSERT INTO scientific_requests VALUES (?,?,?,?,?)",
                                    (project_id, digest, "calibration", digest, value))
                catalog.commit()
            setup_shared_project(binary, data, consumer, shared, 2)
            peak, measurements, samplers = measure_shared_quant_reuse(binary, consumer, command, rebuild=rebuild)
            actual = outputs(consumer)
            for run, (generation, request, digests, _) in expected.items():
                _, current_request, current_digests, metadata = actual[run]
                if ((current_request, current_digests) != (request, digests)
                        or metadata.get("execution") != "shared_result_reuse"
                        or metadata["shared_result"]["generation"]["generation_id"] != generation):
                    raise RuntimeError(f"{run} did not reuse its original sealed count result")
            claims = measurements["phase_max_admitted_bytes"]
            required = {f"quant.shared_result.{phase}" for phase in ("inspect", "source", "validate", "copy")}
            if not required.union({"quant.publication"}) <= claims.keys() or "quant.run" in claims:
                raise RuntimeError(f"shared quantification did not record the expected phases: {claims}")
            details = {
                **measurements,
                "requests": {run: values[1] for run, values in actual.items()},
                "output_sha256": {run: values[2] for run, values in actual.items()},
            }
            label = "shared quant reference rebuild" if rebuild else f"shared quant history {history}"
            observed = (label, max(claims.values()), peak, details)
            yield from sampled_memory_runs(observed, samplers, adaptive_phases=tuple(s.phase for s in samplers))


def shared_analysis_runs(binary, quick, *, rebuild=False):
    bench = binary.with_name("rnaa-bench")
    datasets = ("matrix-ci", "matrix-48", "matrix-96")
    datasets = datasets[:1] if quick else (datasets[:2] if rebuild else datasets)

    def outputs(project, group, expected):
        with closing(sqlite3.connect(project / "state.sqlite")) as catalog:
            (generation, payload, request), = catalog.execute(
                "SELECT g.generation_id,g.payload_path,g.request_sha256 FROM generation_heads h "
                "JOIN artifact_generations g ON g.generation_id=h.generation_id WHERE h.output_group=?",
                (group,),
            )
        payload = Path(payload)
        files = sorted([*payload.rglob("*.h5"), *payload.rglob("module*.tsv")])
        digests = {path.name: digest_file(path, sha256()) for path in files}
        if len(digests) != len(files) or not expected <= digests.keys():
            raise RuntimeError(f"shared {group} fixture lacks distinct scientific outputs: {files}")
        (manifest,) = (payload.rglob("deseq2_manifest.json") if group == "de"
                       else (payload / "manifests" / "corr").glob("*.json"))
        return generation, request, digests, json.loads(manifest.read_text())["parameters"]

    def measure_analysis(project, phases, command, publication_inspection=None):
        pool = project / "resources" / "reservations.sqlite"
        clear_reservation_peaks(pool)
        log = None
        if publication_inspection:
            invalidate_reference_annotation(project)
            log = project / f"{publication_inspection}.log"
        samplers = [ReservationRss(pool, phase, interval=0.0005,
                                   active_cpu=(phase == "refs.build" or
                                               phase.endswith(".shared_result.inspect")) or None)
                    for phase in phases]
        _, wall, peak = measure_project(binary, project, command, samplers, log=log)
        claims = reservation_peaks(pool)
        details = {"phase_max_admitted_bytes": claims, "seconds": round(wall, 3)}
        if log is not None:
            details["release_rss_samples"] = record_release_samples(
                log.read_text(), claims, samplers, {publication_inspection: 1})
        return peak, details, samplers

    for name in datasets:
        data, _, _ = runner.dataset(bench, name)
        commands = (
            ("de", "de", "deseq2", "publication", ["deseq2", *runner.CONTRAST],
             {"gene_counts.h5", "gene_norm_counts.h5", "vst.h5", "size_factors.h5", "de_condition_B_vs_A.h5"}),
            ("corr", "corr", "corr", "publish", ["corr", "--out", "edges:topk=10", "--geneset", "topvar:2000"],
             {"adjusted_matrix.h5", "edges_topk.h5", "edges_topk_annotated.h5"}),
            ("corr-dense", "corr", "corr", "publish", runner.corr("dense", "topvar:1000"),
             {"adjusted_matrix.h5", "selected_matrix.h5", "corr_dense.h5"}),
            ("corr-modules", "corr", "corr", "publish", runner.corr("edges:topk=20", "topvar:1000", (
                "--adjust", "residualize", "--module-gmt", data / "pathways.gmt",
                "--module-min-size", "10", "--fgsea-permutations", "1000",
            )), {"adjusted_matrix.h5", "selected_matrix.h5", "edges_topk.h5", "module_membership.tsv",
                 "module_fgsea.tsv", "module_ora.tsv"}),
        )
        with tempfile.TemporaryDirectory(prefix="rnaa-shared-analysis-") as work:
            root = Path(work).resolve()
            producer, consumer, shared = (root / project for project in ("producer", "consumer", "shared"))
            for project in (producer, consumer):
                setup_shared_project(binary, data, project, shared, 4)
                instrument_memory(project / "resources" / "reservations.sqlite")
            # Correlation consumes the DE matrix already published in these
            # projects. Repairing the current reference again still exercises
            # a native build because the older annotation remains invalid.
            for label, group, stage, publish, command, expected in commands[:2] if rebuild else commands:
                phase = f"{stage}.{publish}"
                fresh = measure_analysis(producer, (phase,), command)
                generation, request, digests, _ = outputs(producer, group, expected)
                reuse_phases = (f"{stage}.shared_result.inspect", f"{stage}.shared-{group}.inspect",
                                f"{stage}.shared-{group}.copy", phase)
                inspection = None
                if rebuild:
                    inspection = "deseq2.publication.inspect" if group == "de" else "corr.publication-inspect"
                    reuse_phases += ("refs.build", "refs.publication", inspection)
                reused = measure_analysis(consumer, reuse_phases, command, inspection)
                _, actual_request, actual_digests, parameters = outputs(consumer, group, expected)
                if (actual_request != request or actual_digests != digests
                        or parameters.get("execution") != "shared_result_reuse"
                        or parameters["shared_result"]["generation"]["generation_id"] != generation):
                    raise RuntimeError(f"{name} {label} did not reuse the sealed producer outputs")
                claims = reused[1]["phase_max_admitted_bytes"]
                if f"{stage}.shared-{group}.source" not in claims:
                    raise RuntimeError(f"{name} {label} did not record every reuse phase: {claims}")
                science = {"request_sha256": request, "output_sha256": digests}
                context = "shared reference rebuild" if rebuild else "shared"
                for kind, (peak, detail, samplers) in (("fresh", fresh), ("reused", reused)):
                    reserved = max(detail["phase_max_admitted_bytes"].values())
                    observed = (f"{context} {label} {name} {kind}", reserved, peak, {**science, **detail})
                    yield from sampled_memory_runs(observed, samplers)


def retained_view_runs(binary, quick):
    for generations in (1,) if quick else (1, 32, 384):
        with tempfile.TemporaryDirectory(prefix="rnaa-retained-calibration-") as work:
            root = Path(work).resolve()
            project, shared = root / "project", root / "shared"
            result = runner.run([binary.with_name("rnaa-bench"), "export-edges", project, "128",
                                 "--generations", str(generations)])
            sources = list(map(Path, result.stdout.splitlines()))
            expected = {str(path): digest_file(path, sha256()) for path in sources}
            if len(expected) != generations or len(set(expected.values())) != generations:
                raise RuntimeError("retained calibration requires one distinct payload per generation")
            pool = project / "resources" / "reservations.sqlite"
            instrument_memory(pool)
            for mode, action in (("preview", "migrate"), ("apply", "migrated"),
                                 ("verify", "already_shared")):
                clear_reservation_peaks(pool)
                apply = mode != "preview"
                log = root / f"{mode}.log"
                inspect = ReservationRss(pool, "retained_views.inspect", interval=0.0005)
                execute = ReservationRss(pool, "retained_views.execute", interval=0.0005, active_cpu=True)
                render = ReservationRss(pool, execute.phase, interval=0.0005,
                                        active_cpu=False, label="retained_views.report")
                samplers = [inspect, execute, render]
                command = ["storage", "--shared-root", shared, "migrate-views"]
                if apply:
                    command.append("--apply")
                result, wall, peak = measure_project(binary, project, command, samplers, log=log)
                report = json.loads(result.stdout)
                entries = report["entries"]
                observed = {entry["path"]: entry["sha256"] for entry in entries}
                if (report["busy"] or report["applied"] != apply or len(entries) != generations
                        or observed != expected or any(entry["action"] != action for entry in entries)):
                    raise RuntimeError(f"unexpected retained calibration report for {mode}")
                for entry in entries:
                    paths = [entry["path"], entry["shared_path"]] if apply else [entry["path"]]
                    if any(digest_file(Path(path), sha256()) != entry["sha256"] for path in paths):
                        raise RuntimeError(f"retained payload changed during {mode}: {entry['path']}")
                claims = reservation_peaks(pool)
                with closing(sqlite3.connect(pool)) as catalog:
                    active, idle = catalog.execute("""
                        SELECT max(bytes) FILTER (WHERE requested_cpus>0),
                               max(bytes) FILTER (WHERE requested_cpus=0)
                        FROM calibration_memory WHERE phase=?
                    """, (execute.phase,)).fetchone()
                if not (claims.get(inspect.phase) and active and idle):
                    raise RuntimeError(f"retained calibration missed a reservation: {claims}, {active}, {idle}")
                claims[render.label] = idle
                releases = record_release_samples(log.read_text(),
                                                  {inspect.phase: claims[inspect.phase], render.phase: idle},
                                                  [inspect, render], dict.fromkeys((inspect.phase, render.phase), 1))
                claims[execute.phase] = active
                detail = {"generations": generations, "operation": mode, "seconds": round(wall, 3),
                          "phase_max_admitted_bytes": claims, "release_rss_samples": releases,
                          "payload_bytes": sum(entry["bytes"] for entry in entries),
                          "payload_set_sha256": sha256("".join(sorted(expected.values())).encode()).hexdigest()}
                observed = (f"retained {generations} {mode}", max(claims.values()), peak, detail)
                yield from sampled_memory_runs(observed, samplers)


def seed_report_runs(project, runs, notes_bytes, gate_bytes):
    with closing(sqlite3.connect(project / "state.sqlite")) as catalog, catalog:
        project_id, = catalog.execute("SELECT project_id FROM projects").fetchone()
        ids = [f"RUN{i:05}" for i in range(runs)]
        timestamp = "2026-11-25"
        catalog.executemany("""
            INSERT INTO runs (project_id, study_accession, run_accession, sample_accession,
                library_layout, remote_files_json, state, updated_at)
            VALUES (?1, 'TEST', ?2, ?3, 'SINGLE', '[]', 'VERIFIED', ?4)
        """, ((project_id, run, f"SAMPLE{i:05}" if i % 7 else None, timestamp)
              for i, run in enumerate(ids)))
        notes = "n" * notes_bytes
        catalog.executemany("INSERT INTO run_metadata VALUES (?, ?, 'notes', ?, ?)",
                            ((project_id, run, notes, timestamp) for run in ids))
        reason = ("low | quality \\\n" * gate_bytes)[:gate_bytes]
        catalog.executemany("""
            INSERT INTO preprocess_qc (project_id,run_accession,report_path,mode,threads,
                total_reads_before,passed_reads,failed_reads,pass_rate,failed_rate,
                low_quality_reads,low_complexity_reads,too_many_n_reads,too_short_reads,
                duplicated_reads,adapter_trimmed_reads,adapter_trimmed_bases,gate_passed,
                gate_reason,updated_at)
            VALUES (?1,?2,'qc.json','native',1,100,75,25,0.75,0.25,25,0,0,0,0,0,0,?3,?4,?5)
        """, ((project_id, run, i % 2, None if i % 2 else reason, timestamp)
              for i, run in enumerate(ids) if i % 3))


def report_runs(binary, quick):
    bench = binary.with_name("rnaa-bench")
    small = ((6, None, 0, 0), (12, 8000, 0, 0), (384, 0, 65536, 512))
    cases = small if quick else ((0, 0, 0, 0), *small, (48, 8000, 0, 0),
                                 (12, 48000, 0, 0), (1024, 0, 32768, 2048))
    for samples, transcripts, notes_bytes, gate_bytes in cases:
        with tempfile.TemporaryDirectory(prefix="rnaa-report-calibration-") as work:
            root = Path(work)
            data, project = root / "matrix", root / "project"
            if samples and transcripts != 0:
                reads = transcripts is None
                if reads:
                    data, _, _ = runner.dataset(bench, "micro-ci")
                else:
                    runner.run([bench, "matrix", data, "--samples", str(samples),
                                "--transcripts", str(transcripts)])
                try:
                    runner.run([bench, "setup", binary, data, project, "--cpu-threads", "4",
                                "--memory-mb", "6144", "--disk-headroom-mb", "64"])
                except subprocess.CalledProcessError as error:
                    raise RuntimeError(
                        f"report fixture setup failed for {samples} samples and {transcripts} transcripts: {error.stderr}"
                    ) from error
                if reads:
                    runner.rnaa(binary, project, ["quant"], measure=False)
                runner.rnaa(binary, project, ["deseq2", *runner.CONTRAST], measure=False)
                runner.rnaa(binary, project, runner.corr("edges:topk=8", "topvar:400"), measure=False)
            else:
                runner.run([binary, "--root", project, "init"])
                if samples:
                    seed_report_runs(project, samples, notes_bytes, gate_bytes)
            pool = root / "report-pool" / "reservations.sqlite"
            settings = {
                "pool_root": json.dumps(str(pool.parent)), "disk_headroom_mb": "64",
                "memory_mb": "128",
            }
            rewrite_settings(project / "rnaa.toml", settings)
            instrument_memory(pool)
            output = root / "project.md"
            log = root / "calibration.log"
            phases = ("report.inspect", "report.render")
            samplers = [ReservationRss(pool, phase, interval=0.0005) for phase in phases]
            _, wall, peak = measure_project(
                binary, project, ["report", "--project", "--out", output], samplers, log=log,
            )
            claims = reservation_peaks(pool)
            releases = record_release_samples(log.read_text(), claims, samplers, dict.fromkeys(phases, 1))
            markdown = output.read_text()
            # Disposable projects and their generations each get new IDs.
            stable = re.sub(r"\b[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}\b", "<id>", markdown)
            label = ("micro-ci" if transcripts is None else
                     f"{samples} runs with {notes_bytes} note bytes" if notes_bytes else
                     f"{samples}x{transcripts}")
            detail = {"samples": samples, "transcripts": transcripts,
                      "note_bytes_per_run": notes_bytes, "max_gate_reason_bytes": gate_bytes,
                      "pool_memory_mib": 128,
                      "phase_max_admitted_bytes": claims, "release_rss_samples": releases,
                      "seconds": round(wall, 3), "report_bytes": output.stat().st_size,
                      "normalized_report_sha256": sha256(stable.encode()).hexdigest()}
            yield from sampled_memory_runs((f"report {label}", max(claims.values()), peak, detail), samplers)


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


def clear_reservation_peaks(pool):
    with closing(sqlite3.connect(pool)) as catalog, catalog:
        catalog.execute("DELETE FROM calibration_memory")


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


def archive_lookup_runs(probe, quick):
    ignored_counts = [500_000] if quick else [16_000, 128_000, 500_000]
    location_counts = [86_000] if quick else [86_000, 2_000, 24_000]
    cases = [("ordinary", 0, 0)]
    cases.extend(("ignored numbers", count, 0) for count in ignored_counts)
    cases.extend(("dense locations", 0, count) for count in location_counts)
    for name, ignored, locations in cases:
        archive = {"accession": "SRR1", "type": "sra", "name": "SRR1", "size": 123,
                   "md5": "d2c228a8b87c39dbc14a4a8840a23454",
                   "locations": [{"link": "https://archive.example/SRR1"}] +
                                [{"link": ""}] * locations}
        descriptor = {"version": "2", "result": [{"bundle": "SRR1", "status": 200,
                                                 "files": [archive]}]}
        if ignored:
            descriptor["ignored"] = [0] * ignored
        payload = json.dumps(descriptor, separators=(",", ":")).encode()
        with tempfile.TemporaryDirectory(prefix="rnaa-archive-lookup-") as work:
            root = Path(work).resolve()
            origin = root / "origin"
            origin.mkdir()
            (origin / "descriptor.json").write_bytes(payload)
            pool = root / "pool" / "reservations.sqlite"
            instrument_memory(pool)
            with loopback_origin(origin) as base_url:
                endpoint = f"{base_url}/descriptor.json"
                _, wall, peak = measure([
                    "env", f"RNAA_CALIBRATION_ROOT={root}", f"RNAA_CALIBRATION_ENDPOINT={endpoint}",
                    probe, "--ignored", "--exact", "resolver::sra::tests::calibrate_archive_lookup",
                ])
            claims = reservation_peaks(pool)
            phase = "resolve.sra-source.archive-lookup"
            if claims.keys() != {phase}:
                raise RuntimeError(f"archive lookup calibration missed its admission: {claims}")
            yield f"archive lookup {name} {ignored + locations}", claims[phase], peak, {
                "response_bytes": len(payload), "response_sha256": sha256(payload).hexdigest(),
                "ignored_numbers": ignored, "extra_locations": locations,
                "phase_max_admitted_bytes": claims, "seconds": round(wall, 3),
            }


ASYMMETRIC_HEADER_BYTES = 12 * 2**20


def asymmetric_download_sources(origin, url):
    sources = []
    for mate in (1, 2):
        path = origin / f"reads_R{mate}.fastq"
        header = b" x" + b"x" * (ASYMMETRIC_HEADER_BYTES - 2) if mate == 1 else b""
        path.write_bytes(f"@first/{mate}".encode() + header + b"\n" + b"ACGT\n+\nIIII\n")
        sources.append(download_source(path, url, f"FastqR{mate}"))
    return sources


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
        # snapshots the guardian and extractor even when they own a new group.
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


def extract_history(project, exclude=None):
    with sqlite3.connect(project / "state.sqlite") as catalog:
        rows = catalog.execute("""
            SELECT generation_id, payload_path, artifacts_json FROM artifact_generations
            WHERE output_group='extract' AND state='COMMITTED'
        """).fetchall()
    history = {}
    for generation, payload, artifacts in rows:
        if generation == exclude:
            continue
        seal = Path(payload).parent / "seal.json"
        files = json.loads(artifacts)
        if any(digest_file(Path(file["path"]), sha256()) != file["checksum"] for file in files):
            raise RuntimeError(f"retained extraction payload changed in {generation}")
        history[generation] = (digest_file(seal, sha256()), sha256(artifacts.encode()).hexdigest())
    return history


def measure_extract(command, pool, expected, spots, reuse, retained):
    clear_reservation_peaks(pool)
    tree = ProcessTreePeak()
    phases = ["input-witness", "inspection"]
    if retained:
        phases.append("cache-verify")
    if not reuse:
        phases.extend(("execution", "publication"))
    samplers = [ReservationRss(pool, f"extract.{phase}") for phase in phases]
    observe = partial(observe_reservations, samplers, rss_readers={"extract.execution": tree.sample})
    result, wall, wait4_peak = measure(command, observe=observe, trace=True)
    owned = json.loads(result.stdout)
    artifacts = owned["outputs"]
    manifest = next(file for file in artifacts if file["kind"] == "MANIFEST")
    execution = json.loads(Path(manifest["path"]).read_text())["execution"]
    fastq = {file["kind"]: file["checksum"] for file in artifacts if file["kind"].startswith("FASTQ")}
    if fastq != expected or execution["spots"] != spots or not owned["download_verified"]:
        raise RuntimeError("extracted FASTQs or archive differ from the pinned qualification")
    claims = reservation_peaks(pool)
    releases = record_release_samples(result.stderr, claims, samplers, {
        "extract.input-witness": 1,
        "extract.inspection": 2 if retained and not reuse else 1,
    })
    decoded = "extract.execution" in claims
    if decoded == reuse or (decoded and tree.max_processes < 3):
        raise RuntimeError("extraction calibration observed the wrong computation or reuse path")
    native_peak = execution["process"]["peak_observed_rss"] if decoded else 0
    peak = max(wait4_peak, native_peak, tree.peak_bytes)
    return owned["generation"]["generation_id"], samplers, max(claims.values()), peak, {
        "spots": spots, "wait4_peak_bytes": wait4_peak, "xsra_peak_observed_bytes": native_peak,
        "sampled_tree_peak_bytes": tree.peak_bytes, "phase_max_admitted_bytes": claims,
        "release_rss_samples": releases,
        "fastq_sha256": fastq, "seconds": round(wall, 3),
    }


def measure_extract_source(bench, project, pool, expected):
    clear_reservation_peaks(pool)
    samplers = [ReservationRss(pool, f"extract-source.{phase}") for phase in ("inspection", "verify", "recheck")]
    result, wall, peak = measure([bench, "archive", "observe", project], samplers, trace=True)
    fastq = {item["kind"]: item["checksum"] for item in json.loads(result.stdout)}
    if fastq != expected:
        raise RuntimeError("source validation selected a different extraction")
    claims = reservation_peaks(pool)
    releases = record_release_samples(result.stderr, claims, samplers, {"extract-source.inspection": 1})
    return samplers, max(claims.values()), peak, {
        "phase_max_admitted_bytes": claims, "fastq_sha256": fastq, "seconds": round(wall, 3),
        "release_rss_samples": releases,
    }


def extract_runs(bench, xsra, data, quick, retained):
    qualification = json.loads((runner.ROOT / "validation/sra-adapter/qualification.json").read_text())
    xsra_digest = digest_file(xsra, sha256())
    layouts = ("paired",) if quick else ("paired", "single")
    depths = ((1,) if quick else (1, 32, 384)) if retained else (0,)
    for layout, count in product(layouts, depths):
        case = qualification["cases"][layout]
        qualified = qualification["platforms"]["macos_arm64"]["cases"][layout]
        source = case["archive"]
        archive = data / f"{case['accession']}.sra"
        if archive.stat().st_size != source["bytes"] or digest_file(archive, sha256()) != source["sha256"]:
            raise RuntimeError(f"archive differs from pinned qualification: {archive}")
        with tempfile.TemporaryDirectory(prefix="rnaa-extract-calibration-") as work:
            project = Path(work) / "project"
            project.mkdir()
            pool = project / "pool" / "reservations.sqlite"
            instrument_memory(pool)
            command = [bench, "archive", "extract", xsra, archive, project, layout]
            if count:
                runner.run([*command, "--seed-history", str(count)])
                history = extract_history(project)
                if len(history) != count:
                    raise RuntimeError("extraction calibration did not seed the requested history")
            expected = {file["kind"]: file["sha256"] for file in qualified["outputs"]}
            spots = qualified["execution"]["spots"]
            identity = {"archive_sha256": source["sha256"], "archive_bytes": source["bytes"],
                        "xsra_sha256": xsra_digest}
            selected, samplers, estimate, peak, evidence = measure_extract(
                command, pool, expected, spots, False, bool(count))
            label = f"extract {case['accession']} {layout}"
            if not count:
                yield from sampled_memory_runs((label, estimate, peak, {**identity, **evidence}), samplers)
                continue
            if extract_history(project, exclude=selected) != history:
                raise RuntimeError("fresh extraction changed retained generations")
            identity["retained_generations"] = count
            yield from sampled_memory_runs(
                (f"{label} history {count} fresh", estimate, peak, {**identity, **evidence}), samplers)
            reused, samplers, estimate, peak, evidence = measure_extract(command, pool, expected, spots, True, True)
            if reused != selected or extract_history(project, exclude=selected) != history:
                raise RuntimeError("reuse changed the selected extraction or retained generations")
            yield from sampled_memory_runs(
                (f"{label} history {count} reuse", estimate, peak, {**identity, **evidence}), samplers)
            samplers, estimate, peak, evidence = measure_extract_source(bench, project, pool, expected)
            if extract_history(project, exclude=selected) != history:
                raise RuntimeError("source validation changed retained generations")
            yield from sampled_memory_runs(
                (f"{label} history {count} source", estimate, peak, {**identity, **evidence}), samplers)


def build_de_runs(directory, quick):
    command = ["cargo", "build", "-q", "--locked", "-p", "rnaa", "-p", "rnaa-bench",
               "--target-dir", str(directory.parent)]
    if directory.name == "release":
        command.append("--release")
    subprocess.run(command, cwd=runner.ROOT, check=True)
    return de_runs(directory / "rnaa", quick)


def selected_runs(args):
    quick = args.quick

    def cli(probe):
        return lambda directory: probe(directory / "rnaa", quick)

    def bench_probe(probe):
        return lambda directory: probe(directory / "rnaa-bench", quick)

    def quant(directory):
        dataset = args.quant_dataset or (QUANT_DATASETS[0] if quick else None)
        return quant_runs(directory / "rnaa", (dataset,) if dataset else QUANT_DATASETS, args.quant_auto)

    # Preserve precedence for callers that supply multiple probe flags.
    modes = {
        "refs": lambda directory: reference_runs(
            directory / "rnaa", args.refs_human.resolve() if args.refs_human else None),
        "refs_shared": cli(shared_reference_runs),
        "refs_source": lambda _: reference_source_runs(args.refs_source.resolve(strict=True), quick),
        "de": lambda directory: build_de_runs(directory, quick),
        "de_reference_rebuild": cli(de_reference_rebuild_runs),
        "normalize": cli(normalization_runs),
        "de_request": cli(de_request_runs),
        "de_publication": cli(partial(de_request_runs, phases=("publication",))),
        "de_phases": cli(partial(de_request_runs, phases=DE_PHASES)),
        "quant": quant,
        "quant_phase": cli(lambda binary, quick: quant_runs(
            binary, QUANT_DATASETS[:1] if quick else QUANT_DATASETS, args.quant_auto, phase_samples=True)),
        "quant_reference_rebuild": cli(quant_reference_rebuild_runs),
        "quant_concurrent": cli(partial(quant_concurrent_runs, memory_mib=args.quant_concurrent_mb)),
        "preprocess_long": cli(preprocess_long_runs),
        "preprocess_publication": cli(preprocess_publication_runs),
        "preprocess_phase": cli(partial(preprocess_publication_runs, phase_samples=True)),
        "export": lambda _: export_runs(args.target_dir, quick),
        "export_large": cli(large_export_runs),
        "export_edges": cli(edge_export_runs),
        "annotations": bench_probe(annotation_runs),
        "selection": bench_probe(selection_runs),
        "adjustment": bench_probe(adjustment_runs),
        "corr_metadata": cli(correlation_runs),
        "corr_metadata_phase": cli(partial(correlation_runs, phase_samples="metadata")),
        "corr_cache": cli(partial(correlation_runs, phase_samples="cache")),
        "corr_reference_rebuild": cli(partial(correlation_runs, phase_samples="reference-rebuild")),
        "corr_execution_phase": cli(partial(correlation_runs, phase_samples="execution")),
        "corr_modules_phase": cli(partial(correlation_runs, phase_samples="modules")),
        "corr_publication": cli(correlation_publication_runs),
        "module_pathways": bench_probe(module_pathway_runs),
        "survey": cli(survey_runs),
        "report": cli(report_runs),
        "retained": cli(retained_view_runs),
        "shared_analysis": cli(shared_analysis_runs),
        "shared_analysis_reference_rebuild": cli(partial(shared_analysis_runs, rebuild=True)),
        "shared_quant": cli(shared_quant_runs),
        "shared_quant_reference_rebuild": cli(partial(shared_quant_runs, rebuild=True)),
        "download": cli(download_runs),
        "download_resume": cli(download_resume_runs),
        "download_verify": cli(download_verify_runs),
        "download_publication": cli(download_publication_runs),
        "download_history": cli(download_history_runs),
        "download_storage": cli(download_storage_runs),
        "archive_lookup": lambda _: archive_lookup_runs(args.archive_lookup.resolve(strict=True), quick),
        "extract": lambda directory: extract_runs(
            directory / "rnaa-bench", args.xsra.resolve(),
            args.sra_data.resolve(), quick, args.extract_retained),
    }
    for name, run in modes.items():
        selected = getattr(args, name)
        if selected:
            profile = selected if isinstance(selected, str) else None
            if name == "quant":
                profile = args.quant_profile
            target = Path(args.target_dir).resolve()
            return run(target / profile if profile else target), profile
    return scale_runs(Path(args.target_dir).resolve() / "release" / "rnaa-bench", quick), "release"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--target-dir", default=os.environ.get("CARGO_TARGET_DIR", "target"))
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--json")
    def profile_option(name, help_text):
        parser.add_argument(name, nargs="?", const="release", choices=("release", "debug"),
                            help=help_text)

    profile_option("--refs", "calibrate reference index builds")
    profile_option("--refs-shared", "calibrate local and shared reference publication")
    parser.add_argument("--refs-source", type=Path,
                        help="calibrate cached reference verification with the rnaa-ingest test executable")
    parser.add_argument("--refs-human", type=Path, help="use pinned GENCODE 48 inputs from this directory")
    profile_option("--de", "calibrate the DE stage with default and shrinkage fits")
    profile_option("--de-reference-rebuild", "measure an automatic reference rebuild followed by DE")
    profile_option("--normalize", "calibrate normalization across cohort sizes")
    profile_option("--de-request", "calibrate normalization request preparation for wide designs")
    profile_option("--de-publication", "calibrate normalization publication for wide designs")
    profile_option("--de-phases", "calibrate all seven normalization reservations on the same fixtures")
    parser.add_argument("--quant", action="store_true", help="calibrate quantification and preprocessing")
    parser.add_argument("--quant-dataset", choices=QUANT_DATASETS,
                        help="measure only this fixture in quant mode")
    parser.add_argument("--quant-profile", choices=("release", "debug"), default="release",
                        help="binary profile for quant mode")
    parser.add_argument("--quant-auto", action="store_true",
                        help="calibrate positional quantification with automatic strand inference")
    profile_option("--quant-concurrent", "calibrate overlapping preprocessing and mapping claims")
    profile_option("--quant-phase", "calibrate index loading, scanning, mapping and quantification publication")
    profile_option("--quant-reference-rebuild", "measure FASTQ capture and mapping after reference repair")
    parser.add_argument("--quant-concurrent-mb", type=int, help="memory capacity for the concurrent ingest pool")
    profile_option("--preprocess-long", "calibrate paired preprocessing with long reads")
    profile_option("--preprocess-publication", "calibrate preprocessing publication with inactive run metadata")
    profile_option("--preprocess-phase", "calibrate preprocessing capture, engine and publication phases")
    parser.add_argument("--export", action="store_true", help="calibrate analysis exports")
    profile_option("--export-large", "calibrate export of sealed native matrices above 512 MiB")
    profile_option("--export-edges", "calibrate export of sealed native sparse edge tables")
    profile_option("--annotations", "calibrate correlation annotation on native edge tables")
    profile_option("--selection", "calibrate gene selection on native matrices")
    profile_option("--adjustment", "calibrate residual adjustment against a prepared design")
    profile_option("--corr-metadata", "calibrate custom correlation with wide samplesheet metadata")
    profile_option("--corr-metadata-phase", "calibrate correlation metadata and model preparation by phase")
    profile_option("--corr-cache", "sample correlation selection, publication inspection and local cache reuse")
    profile_option("--corr-reference-rebuild", "measure reference repair with and without correlation history")
    profile_option("--corr-execution-phase", "calibrate correlation adjustment and network execution by phase")
    profile_option("--corr-modules-phase", "calibrate module enrichment through the correlation command")
    profile_option("--corr-publication", "calibrate dense correlation publication on scaled matrices")
    profile_option("--module-pathways", "calibrate module enrichment across pathway widths and permutation counts")
    profile_option("--survey", "calibrate combined exports and stratified surveys")
    profile_option("--report", "calibrate the sealed project report")
    profile_option("--retained", "calibrate retained-view migration of sealed correlation histories")
    profile_option("--shared-analysis", "calibrate cross-project DE and correlation reuse")
    profile_option("--shared-analysis-reference-rebuild", "measure cross-project analysis reuse after reference repair")
    profile_option("--shared-quant", "calibrate cross-project quantification reuse with unrelated producer history")
    profile_option("--shared-quant-reference-rebuild", "measure shared count reuse after reference repair")
    profile_option("--download", "calibrate local and shared loopback downloads")
    profile_option("--download-resume", "sample memory while authenticating a saved download prefix")
    profile_option("--download-verify", "sample download verification for fresh files and cached archives")
    profile_option("--download-publication", "sample publication for wide FASTQ groups and run annotations")
    profile_option("--download-history", "sample replacement downloads with unrelated catalog history")
    profile_option("--download-storage", "calibrate the download active-size gate on scaled inventories")
    parser.add_argument("--archive-lookup", type=Path,
                        help="calibrate admitted archive lookup with the rnaa-ingest test executable")
    profile_option("--extract", "calibrate owned xsra extraction against pinned public archives")
    parser.add_argument("--extract-retained", action="store_true",
                        help="measure fresh extraction and reuse with retained generations")
    parser.add_argument("--xsra", type=Path)
    parser.add_argument("--sra-data", type=Path)
    args = parser.parse_args()
    if args.refs_human and not args.refs:
        parser.error("--refs-human requires --refs")
    if not args.quant and (args.quant_dataset or args.quant_profile != "release"):
        parser.error("--quant-dataset and --quant-profile require --quant")
    if args.quant_auto and not (args.quant or args.quant_phase):
        parser.error("--quant-auto requires --quant or --quant-phase")
    if args.quant_dataset and args.quick:
        parser.error("choose --quant-dataset or --quick")
    if args.quant_concurrent_mb is not None and (not args.quant_concurrent or args.quant_concurrent_mb < 1):
        parser.error("--quant-concurrent-mb requires a positive capacity and --quant-concurrent")
    if args.extract and not (args.xsra and args.sra_data):
        parser.error("--extract requires --xsra and --sra-data")
    if not args.extract and (args.xsra or args.sra_data or args.extract_retained):
        parser.error("--xsra, --sra-data and --extract-retained require --extract")
    runs, profile = selected_runs(args)
    results, failed = [], False
    for label, estimate, peak, extra in runs:
        ratio = estimate / peak
        minimum_peak = extra.get("minimum_peak_bytes", peak)
        ok = peak <= estimate <= MULTIPLE * minimum_peak and not extra.get("uncovered_rss_samples", 0)
        failed |= not ok
        results.append({"probe": label, "estimate_bytes": estimate, "peak_bytes": peak,
                        "ratio": round(ratio, 2), "ok": ok, **extra})
        print(f"{label:22} reserved {estimate / 2**20:9.1f} MiB  peak {peak / 2**20:8.1f} MiB  "
              f"ratio {ratio:5.2f}  {'ok' if ok else 'OUT OF BOUNDS'}")
    if args.json:
        report = {"multiple": MULTIPLE, "machine": platform.platform(), "runs": results}
        if profile:
            report["profile"] = profile
        with open(args.json, "w") as handle:
            json.dump(report, handle, indent=2)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
