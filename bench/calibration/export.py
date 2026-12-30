"""Exports, surveys and reports."""
import sqlite3
import tempfile
import json
import re
import shutil
import subprocess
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
    measure_project,
    record_release_samples,
    reservation_peaks,
    rewrite_settings,
    sampled_memory_runs,
    verify_sampled_reservation,
)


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
