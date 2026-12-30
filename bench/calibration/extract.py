"""Extraction of archives."""
import sqlite3
import tempfile
import json
from functools import partial
from hashlib import sha256
from itertools import product
from pathlib import Path

import run as runner
from calibration.common import (
    ProcessTreePeak,
    ReservationRss,
    clear_reservation_peaks,
    digest_file,
    instrument_memory,
    measure,
    observe_reservations,
    record_release_samples,
    reservation_peaks,
    sampled_memory_runs,
)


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
    if decoded == reuse or tree.max_processes > 1:
        raise RuntimeError("extraction calibration observed the wrong computation or reuse path")
    peak = max(wait4_peak, tree.peak_bytes)
    return owned["generation"]["generation_id"], samplers, max(claims.values()), peak, {
        "spots": spots, "wait4_peak_bytes": wait4_peak,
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


def extract_runs(bench, data, quick, retained):
    qualification = json.loads((runner.ROOT / "validation/sra-adapter/qualification.json").read_text())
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
            command = [bench, "archive", "extract", archive, project, layout]
            if count:
                runner.run([*command, "--seed-history", str(count)])
                history = extract_history(project)
                if len(history) != count:
                    raise RuntimeError("extraction calibration did not seed the requested history")
            expected = {file["kind"]: file["sha256"] for file in qualified["outputs"]}
            spots = qualified["execution"]["spots"]
            identity = {"archive_sha256": source["sha256"], "archive_bytes": source["bytes"]}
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
