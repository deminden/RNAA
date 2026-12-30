"""Trimming and quantification."""
import sqlite3
import gzip
import tempfile
import json
import re
from contextlib import closing
from hashlib import sha256
from itertools import product
from pathlib import Path

import run as runner
from calibration.common import (
    ReservationRss,
    digest_file,
    instrument_memory,
    invalidate_reference_annotation,
    measure,
    measure_project,
    record_release_samples,
    reservation_peaks,
    reservation_release_readings,
    sampled_memory_runs,
    setup_shared_project,
)


QUANT_DATASETS = ("micro-ci", "micro", "reads-large")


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
