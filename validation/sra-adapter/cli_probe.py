#!/usr/bin/env python3
"""Qualify normal CLI SRA download/count/recovery with pinned public local data.

Only resolved descriptors are seeded. Every archive/read/count producer uses the
normal CLI. The synthetic reference tests execution, not biological inference.
Projects and detailed logs stay under a fresh prefix; output JSON has no local paths.
"""
import argparse
import functools
import gzip
import http.server
import importlib.util
import json
from pathlib import Path
import sqlite3
import sys
import threading
from urllib.parse import urlparse

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
spec = importlib.util.spec_from_file_location("workflow", HERE.parent / "cli/workflow.py")
w = importlib.util.module_from_spec(spec)
spec.loader.exec_module(w)


def ena_path(data, file):
    return data / ("ena-" + Path(urlparse(file["url"]).path).name)


def seed(project, archive, url, paired):
    """Fixture boundary only: no producer/head/artifact is seeded or adopted."""
    remote = {"url": url, "md5": w.digest(archive, "md5"), "bytes": archive.stat().st_size,
              "kind": "Sra", "basename": archive.name}
    with sqlite3.connect(project.root / "state.sqlite") as db:
        project_id = db.execute("select project_id from projects").fetchone()[0]
        db.execute("insert into runs(project_id,study_accession,run_accession,library_layout,"
                   "urls_json,md5_json,bytes_json,remote_files_json,metadata_json,state,updated_at) "
                   "values(?,?,?,?,?,?,?,?,?,?,?)",
                   (project_id, "pinned-public-qualification", "RUN1", "PAIRED" if paired else "SINGLE",
                    json.dumps([url]), json.dumps([remote["md5"]]), json.dumps([remote["bytes"]]),
                    json.dumps([remote]), "{}", "RESOLVED", "qualification"))


def reference(project, files):
    sequences = []
    for file in files:
        with gzip.open(file, "rt") as stream:
            for _ in range(32):
                if not stream.readline():
                    break
                sequences.append(stream.readline().strip())
                stream.readline()
                stream.readline()
    w.require(bool(sequences), "Empty reference fixture")
    sequence = ("N" * 40).join(sequences)
    fasta, gtf = project.root / "synthetic.fa", project.root / "synthetic.gtf"
    fasta.write_text(">tx1\n" + sequence + "\n")
    gtf.write_text('chr1\tqualification\ttranscript\t1\t' + str(len(sequence)) +
                   '\t.\t+\t.\tgene_id "G1"; transcript_id "tx1"; gene_name "Gene1";\n')
    return fasta, gtf


def count_attempts(project, stage):
    return project.rows("select count(*) from job_attempts where stage=?", (stage,))[0][0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("tool", type=Path)
    parser.add_argument("data", type=Path)
    parser.add_argument("prefix", type=Path)
    args = parser.parse_args()
    binary, tool, data = [path.resolve(strict=True) for path in (args.binary, args.tool, args.data)]
    sources = json.loads((HERE / "qualification.json").read_text())["cases"]
    for case, source in sources.items():
        w.require(not Path(str(args.prefix) + "-" + case).exists(), "Use a fresh project prefix")
        archive = data / (source["accession"] + ".sra")
        w.require(archive.stat().st_size == source["archive"]["bytes"] and
                  w.digest(archive) == source["archive"]["sha256"], "Pinned archive mismatch: " + case)
        for file in source.get("ena_files", []):
            ena = ena_path(data, file)
            w.require(ena.stat().st_size == file["gzip_bytes"] and
                      w.digest(ena, "md5") == file["gzip_md5"], "ENA publisher mismatch: " + case)
    inputs = w.compiler_inputs(REPO)
    report = {"schema_version": 1, "runtime": w.runtime(binary), "tool_sha256": w.digest(tool),
              "dataset_manifest_sha256": w.digest(HERE / "qualification.json"),
              "compiler_inputs_sha256": inputs, "helper_sha256": w.digest(Path(__file__)),
              "support_sha256": w.digest(HERE.parent / "cli/workflow.py"), "cases": {},
              "scope": "Normal CLI SRA download, extraction, native preprocessing/counts, cache, "
                       "receipt-backed pruning/alias selection and changed-request recovery. Resolved "
                       "descriptors are seeded; local HTTP serves pinned public bytes; reference is "
                       "synthetic. No resolver/full-run/biological-scale claim."}
    class Handler(http.server.SimpleHTTPRequestHandler):
        def log_message(self, *unused):
            pass
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0),
                functools.partial(Handler, directory=str(data)))
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        for case in ("single", "paired", "negative"):
            source = sources[case]
            archive = data / (source["accession"] + ".sra")
            paired = case == "paired"
            files = [ena_path(data, f) for f in sources["paired" if case == "negative" else case]["ena_files"]]
            project = w.Project(binary, Path(str(args.prefix) + "-" + case))
            fasta, gtf = reference(project, files)
            project.configure([
                ("refs", "custom_cdna", str(fasta)), ("refs", "custom_gtf", str(gtf)),
                ("refs", "index_threads", 1), ("quant", "preprocess", paired),
                ("quant", "preprocess_threads", 1), ("quant", "worker_budget", 3),
                ("quant", "threads", 1), ("resources", "cpu_threads", 3),
                ("resources", "memory_mb", 2048), ("resources", "disk_headroom_mb", 0),
                ("resources", "pool_root", str(project.root / "pool")),
                ("download", "prefer", "sra"), ("extract", "executable", str(tool))])
            url = "http://127.0.0.1:" + str(server.server_port) + "/" + archive.name
            seed(project, archive, url, paired)
            project.step("download", "download")
            w.require(project.rows("select state from runs") == [("EXTRACT_PENDING",)],
                      "SRA was incorrectly declared ready FASTQ")
            project.step("quant", "quant", ok=case != "negative")
            if case == "negative":
                error = project.rows("select last_error from job_attempts where stage='extract' order by rowid desc limit 1")[0][0]
                w.require("Phred+33" in error, "Negative case failed for an unrelated reason")
                w.require(project.rows("select state from runs") == [("EXTRACT_FAILED",)],
                          "Unsupported quality did not fail extraction")
                w.require(project.rows("select count(*) from generation_heads where output_group in ('extract','quant')") == [(0,)],
                          "Unsupported quality published a read/count head")
                project.lineage("negative-archive", "download")
                report["cases"][case] = {"unsupported_quality_refused": True,
                    "verified_archive_preserved": True, "read_or_count_head_published": False,
                    "log_sha256": project.logs}
                continue
            w.require(project.rows("select state from runs") == [("QUANT_DONE",)], "Counts incomplete")
            outputs = sorted([file for file in project.outputs("extract") if file["kind"] in ("FastqSingle", "FastqR1", "FastqR2")],
                             key=lambda file: file["kind"])
            w.require(len(outputs) == (2 if paired else 1), "Incomplete extraction roles")
            comparison = []
            for index, (output, ena, publisher) in enumerate(zip(outputs, files, source["ena_files"]), 1):
                spec = importlib.util.spec_from_file_location("compare", HERE / "compare.py")
                compare = importlib.util.module_from_spec(spec)
                spec.loader.exec_module(compare)
                matched = compare.compare(Path(output["path"]), ena, publisher["gzip_md5"],
                                          430 if paired else 672164, index, paired)
                w.require(matched["normalized_sha256"] == output["checksum"], "Registered read digest mismatch")
                comparison.append(matched)
            info = next(file for file in project.outputs("quant") if file["kind"] == "QuantRunInfo")
            run_info = json.loads(Path(info["path"]).read_text())
            w.require(run_info["n_processed"] > 0, "Native count engine processed no reads")
            heads = project.heads()
            extract_attempts = count_attempts(project, "extract")
            project.step("cache", "quant")
            w.require(project.heads() == heads, "Unchanged command replaced a head")
            project.lineage("initial-lineage", "quant")
            project.configure([("quant", "fastq_retention", "none")])
            project.step("prune", "quant")
            w.require(all(not Path(file["path"]).exists() for file in outputs), "Raw reads were not pruned")
            with sqlite3.connect(project.root / "state.sqlite") as db:
                remote = json.loads(db.execute("select remote_files_json from runs").fetchone()[0])
                remote[0]["basename"] = "byte-identical-alias.sra"
                db.execute("update runs set state='RESOLVED',remote_files_json=?", (json.dumps(remote),))
            project.step("alias-download", "download")
            project.configure([("quant", "worker_budget", 1), ("extract", "max_output_bytes", 1),
                               ("extract", "max_line_bytes", 1), ("extract", "child_memory_bytes", 1),
                               ("extract", "timeout_seconds", 1)])
            before = {group: project.head(group) for group in ("extract", "quant")}
            project.step("alias-select", "quant")
            w.require({group: project.head(group) for group in before} == before,
                      "An archive alias replaced valid extraction/count heads")
            w.require(count_attempts(project, "extract") == extract_attempts, "Alias triggered native extraction")
            w.require(project.rows("select count(*) from job_attempts where stage='extract_source' and state='SUCCEEDED'") == [(1,)],
                      "Missing owned evidence selection")
            w.require(all(not Path(file["path"]).exists() for file in outputs), "Alias reconstructed physical reads")
            project.lineage("alias-lineage", "quant")
            result = {"accession": source["accession"], "preprocessing": paired,
                      "all_record_ena_comparison": comparison, "native_reads_processed": run_info["n_processed"],
                      "cache_preserved_heads": True, "pruned_alias_kept_count_and_extract_heads": True,
                      "one_cpu_one_byte_execution_caps": True, "alias_native_extractions": 0,
                      "current_quant_lineage_verified": True}
            if not paired:
                project.configure([("quant", "single_fragment_length", 180.0)])
                project.step("changed-request-refusal", "quant", ok=False)
                error = project.rows("select last_error from job_attempts where stage='extract' order by rowid desc limit 1")[0][0]
                w.require("worker budget of at least 3" in error,
                          "Changed request failed for an unrelated reason")
                w.require({group: project.head(group) for group in before} == before, "Failure replaced prior heads")
                project.configure([("quant", "worker_budget", 3), ("extract", "max_output_bytes", 68719476736),
                    ("extract", "max_line_bytes", 1048576), ("extract", "child_memory_bytes", 536870912),
                    ("extract", "timeout_seconds", 86400)])
                project.step("changed-request-recovery", "quant")
                w.require(all(project.head(group) != before[group] for group in before),
                          "Changed request did not reconstruct physical reads/counts")
                project.lineage("recovered-lineage", "quant")
                result["changed_request_refused_then_physically_reconstructed"] = True
            result["log_sha256"] = project.logs
            report["cases"][case] = result
    finally:
        server.shutdown()
        server.server_close()
        thread.join()
    w.require(w.compiler_inputs(REPO) == inputs, "Compiler inputs changed during qualification")
    w.require(w.digest(binary) == report["runtime"]["binary_sha256"], "Binary changed during qualification")
    w.require(w.digest(Path(__file__)) == report["helper_sha256"] and
              w.digest(HERE.parent / "cli/workflow.py") == report["support_sha256"],
              "Qualification helpers changed during execution")
    w.require(w.digest(HERE / "qualification.json") == report["dataset_manifest_sha256"],
              "Pinned dataset manifest changed during execution")
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
