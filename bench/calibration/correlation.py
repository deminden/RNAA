"""Correlation, its model, and modules."""
import sqlite3
import random
import tempfile
import json
import shutil
from contextlib import closing
from hashlib import sha256
from pathlib import Path

import run as runner
from calibration.common import (
    ReservationRss,
    clear_reservation_peaks,
    digest_file,
    edge_export_fixture,
    instrument_memory,
    invalidate_reference_annotation,
    measure,
    measure_project,
    record_release_samples,
    reservation_peaks,
    sampled_memory_runs,
    verify_sampled_reservation,
)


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
