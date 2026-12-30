"""Shared stores and retained views."""
import sqlite3
import tempfile
import json
from contextlib import closing
from hashlib import sha256
from pathlib import Path

import run as runner
from calibration.common import (
    ReservationRss,
    clear_reservation_peaks,
    digest_file,
    instrument_memory,
    invalidate_reference_annotation,
    measure_project,
    record_release_samples,
    reservation_peaks,
    sampled_memory_runs,
    setup_shared_project,
)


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
