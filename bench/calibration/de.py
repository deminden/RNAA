"""Differential expression and normalization."""
import sqlite3
import tempfile
import json
import subprocess
from contextlib import closing
from hashlib import sha256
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
    sampled_memory_runs,
    verify_sampled_reservation,
)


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


def build_de_runs(directory, quick):
    command = ["cargo", "build", "-q", "--locked", "-p", "rnaa", "-p", "rnaa-bench",
               "--target-dir", str(directory.parent)]
    if directory.name == "release":
        command.append("--release")
    subprocess.run(command, cwd=runner.ROOT, check=True)
    return de_runs(directory / "rnaa", quick)
