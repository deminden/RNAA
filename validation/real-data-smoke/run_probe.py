#!/usr/bin/env python3
"""Exercise a fresh public yeast run, explicit contrast, strict exports and reuse.

ENA resolution and read downloads are live. Reference files are local copies
verified against the pinned publisher-reference hashes. Projects/logs remain local.
"""
import argparse
import importlib.util
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
spec = importlib.util.spec_from_file_location("workflow", HERE.parent / "cli/workflow.py")
w = importlib.util.module_from_spec(spec)
spec.loader.exec_module(w)


def native_manifest(project, group, subject):
    stage = {"quant": "quant", "de": "deseq2", "corr": "corr", "preprocess": "preprocess"}[group]
    manifests = []
    for record in project.outputs(group, subject):
        if record["kind"] != "Manifest":
            continue
        path = Path(record["path"])
        w.require(w.digest(path) == record["checksum"], "Producer manifest checksum mismatch")
        manifest = json.loads(path.read_text())
        if manifest.get("stage") == stage and manifest.get("id") == subject:
            manifests.append((manifest, record["checksum"]))
    w.require(len(manifests) == 1, "Missing unique native producer manifest: " + stage)
    manifest, checksum = manifests[0]
    parameters = manifest["parameters"]
    w.require("shared_result" not in parameters and
              parameters.get("execution") != "shared_result_reuse",
              "Fresh qualification adopted a numerical result instead of computing it")
    if group == "quant":
        w.require(parameters.get("engine") == "kallistors" and "index_execution" in parameters,
                  "Count producer lacks native index/mapping execution evidence")
    return manifest, checksum


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("reference", type=Path, help="Contains pinned yeast.fa.gz and yeast.gtf.gz")
    parser.add_argument("project", type=Path, help="Fresh directory, retained for inspection")
    parser.add_argument("--source", choices=("fastq", "sra"), default="fastq")
    parser.add_argument("--preprocess", action="store_true", help="Exercise owned native fasterp before quantification")
    parser.add_argument("--extractor", type=Path, help="Explicit xsra 0.2.29 executable for SRA")
    args = parser.parse_args()
    binary = args.binary.resolve(strict=True)
    if args.source == "sra" and args.extractor is None:
        parser.error("--source sra requires --extractor")
    tool = args.extractor.resolve(strict=True) if args.source == "sra" else None
    tool_hash = w.digest(tool) if tool else None
    dataset = json.loads((HERE / "manifest.json").read_text())
    references = [args.reference / "yeast.fa.gz", args.reference / "yeast.gtf.gz"]
    for path, expected in zip(references, dataset["reference"]["files"]):
        w.require(path.stat().st_size == expected["bytes"] and w.digest(path) == expected["sha256"],
                  "Pinned reference mismatch: " + path.name)
    inputs = w.compiler_inputs(REPO)
    report = {"schema_version": 1, "runtime": w.runtime(binary),
              "dataset_manifest_sha256": w.digest(HERE / "manifest.json"),
              "reference_sha256": {path.name: w.digest(path) for path in references},
              "helper_sha256": w.digest(Path(__file__)),
              "support_sha256": w.digest(HERE.parent / "cli/workflow.py"),
              "compiler_inputs_sha256": inputs,
              "input_mode": args.source,
              "preprocessing": args.preprocess,
              "extractor_sha256": tool_hash,
              "scope": "Fresh normal run with live ENA resolution, " +
                       ("NCBI public full-quality archive discovery/download and xsra extraction, "
                        if tool else "FASTQ read downloads, ") +
                       "pinned local yeast reference, " +
                       ("owned native preprocessing, " if args.preprocess else "") +
                       "native counts/model fit/correlation, explicit DE "
                       "contrast, strict export/survey and unchanged-head rerun. No seeded descriptors "
                       "or scientific outputs; no biological conclusion, DESeq2 parity, scale or "
                       "power-loss qualification."}
    project = w.Project(binary, args.project)
    metadata = project.root / "metadata.tsv"
    metadata.write_text("run_accession\tcondition\n" + "".join(
        item["run"] + "\t" + item["condition"] + "\n" for item in dataset["samples"]))
    arguments = ["add"]
    for sample in dataset["samples"]:
        arguments.extend(["--id", sample["run"]])
    project.step("add", *arguments, "--metadata", metadata)
    project.configure([
        ("refs", "custom_cdna", str(references[0].resolve())),
        ("refs", "custom_gtf", str(references[1].resolve())),
        ("refs", "organism", "saccharomyces_cerevisiae"), ("refs", "ensembl", "63"),
        ("refs", "index_threads", 1), ("quant", "preprocess", args.preprocess),
        ("quant", "preprocess_threads", 1),
        ("quant", "worker_budget", 3), ("quant", "threads", 2), ("quant", "workers", 1),
        ("download", "concurrency", 2), ("resources", "cpu_threads", 3),
        ("resources", "memory_mb", 8192), ("resources", "disk_headroom_mb", 0),
        ("resources", "pool_root", str(project.root / "pool")),
        ("storage", "shared_root", str(project.root / "private-shared")),
        ("deseq2", "design", "~ condition"), ("corr", "model", "~ condition"),
        ("corr", "method", "spearman"), ("corr", "geneset", "topvar:1000"),
        ("corr", "output", "edges:topk=10"), ("corr", "threads", 1)])
    project.configure([("download", "prefer", args.source)])
    if tool:
        project.configure([("extract", "executable", str(tool))])
    project.step("fresh-run", "run", timeout=900)
    samples = []
    native_producers = {}
    project_id = project.rows("select project_id from projects")[0][0]
    initial_de, checksum = native_manifest(project, "de", project_id)
    w.require(initial_de["parameters"]["contrasts"] == [], "Initial fit unexpectedly had contrasts")
    native_producers["de"] = checksum
    native_producers["corr"] = native_manifest(project, "corr", project_id)[1]
    project.lineage("initial-de", "de", project_id)
    project.lineage("initial-corr", "corr", project_id)
    for expected in dataset["samples"]:
        run = expected["run"]
        if tool:
            archives = [file for file in project.outputs("download", run) if file["kind"] == "Sra"]
            w.require(len(archives) == 1, "SRA qualification did not select exactly one archive")
            descriptors = json.loads(project.rows("select remote_files_json from runs where run_accession=?",
                                                  (run,))[0][0])
            descriptors = [file for file in descriptors if file["kind"] == "Sra"]
            w.require(len(descriptors) == 1, "Missing unique publisher SRA descriptor")
            archive, descriptor = archives[0], descriptors[0]
            w.require(archive["bytes"] == descriptor["bytes"] and
                      w.digest(Path(archive["path"]), "md5") == descriptor["md5"] and
                      w.digest(Path(archive["path"])) == archive["checksum"],
                      "Publisher archive size/checksum mismatch: " + run)
            extracted = [file for file in project.outputs("extract", run) if file["kind"] == "FastqSingle"]
            w.require(len(extracted) == 1, "SRA workflow lacks its complete extracted read producer")
            project.lineage("archive-" + run, "download", run)
            project.lineage("extract-" + run, "extract", run)
            source = {"source": "sra", "archive_sha256": archive["checksum"],
                      "publisher_md5": descriptor["md5"], "publisher_bytes": descriptor["bytes"],
                      "publisher_url": descriptor["url"], "extracted_sha256": extracted[0]["checksum"]}
        else:
            raw = [file for file in project.outputs("download", run) if file["kind"] == "FastqSingle"]
            w.require(len(raw) == 1, "Expected one native single-end source")
            w.require(w.digest(Path(raw[0]["path"])) == expected["downloaded_sha256"] and
                      w.digest(Path(raw[0]["path"]), "md5") == expected["ena_md5"] and
                      raw[0]["bytes"] == expected["fastq_bytes"], "Pinned read mismatch: " + run)
            source = {"source": "fastq", "fastq_sha256": raw[0]["checksum"],
                      "publisher_md5": expected["ena_md5"]}
        expected_processed = expected["reads"]
        if args.preprocess:
            manifest, checksum = native_manifest(project, "preprocess", run)
            native_producers["preprocess:" + run] = checksum
            reports = [file for file in project.outputs("preprocess", run)
                       if file["kind"] == "PreprocessReport"]
            w.require(len(reports) == 1, "Missing unique preprocessing report")
            preprocessing = json.loads(Path(reports[0]["path"]).read_text())
            w.require(preprocessing["summary"]["before_filtering"]["total_reads"] == expected["reads"] and
                      preprocessing["passed_reads"] + preprocessing["failed_reads"] == expected["reads"] and
                      0 < preprocessing["passed_reads"] <= expected["reads"],
                      "Preprocessing did not account for every publisher read")
            w.require(preprocessing["execution"]["input_policy"] == "serial" and
                      preprocessing["execution"]["batch_window"]["active"] == 0,
                      "Preprocessing did not retain its bounded decoding/window policy")
            expected_processed = preprocessing["passed_reads"]
            source["preprocessing"] = {"engine_version": manifest["tool_versions"]["fasterp"],
                                       "passed_reads": expected_processed,
                                       "failed_reads": preprocessing["failed_reads"],
                                       "report_sha256": reports[0]["checksum"]}
            project.lineage("preprocess-" + run, "preprocess", run)
        native_producers["quant:" + run] = native_manifest(project, "quant", run)[1]
        info = next(file for file in project.outputs("quant", run) if file["kind"] == "QuantRunInfo")
        statistics = json.loads(Path(info["path"]).read_text())
        processed = statistics["n_processed"]
        mapped = statistics["n_pseudoaligned"]
        w.require(0 < mapped <= processed, "Native mapping did not produce usable alignments: " + run)
        w.require(processed == expected_processed, "Native processed-read count mismatch: " + run)
        project.lineage("lineage-" + run, "quant", run)
        samples.append({"run": run, "reads": processed, "pseudoaligned": mapped, **source})
    initial_heads = project.heads()
    project.step("explicit-contrast", "deseq2", "--contrast", "condition", "DMSO", "Cordycepin")
    project.step("run-with-stored-contrast", "run", timeout=900)
    project.step("strict-export", "export", "--what", "all", "--format", "tsv", "--require-current")
    survey = project.step("strict-survey", "survey", "--stratify", "condition", "--require-current")
    directory = Path(next(line.split("\t", 1)[1] for line in survey.stdout.splitlines()
                          if line.startswith("survey\t")))
    summary = json.loads((directory / "metadata_summary.json").read_text())
    w.require(summary["sample_count"] == 4 and summary["gene_count"] == 6612 and
              summary["correlation_gene_count"] == 1000, "Unexpected survey dimensions")
    w.require(summary["stratification"]["levels"] == {"Cordycepin": 2, "DMSO": 2},
              "Unexpected biological sample stratification")
    tables = ["de/gene_counts.tsv", "de/gene_norm_counts.tsv", "de/vst.tsv",
              "de/de_condition_DMSO_vs_Cordycepin.tsv", "corr/edges_topk.tsv"]
    outputs = {name: w.digest(directory / name) for name in tables}
    heads = project.heads()
    project.step("unchanged-run", "run", timeout=900)
    w.require(project.heads() == heads, "Unchanged run replaced a selected generation")
    w.require(len(heads) == (15 if tool else 11) + (4 if args.preprocess else 0), "Unexpected complete pipeline generation count")
    w.require([(g, s, i) for g, s, i in initial_heads if g in ("download", "extract", "preprocess", "quant", "refs")] ==
              [(g, s, i) for g, s, i in heads if g in ("download", "extract", "preprocess", "quant", "refs")],
              "Contrast change replaced unrelated ingest/reference heads")
    doctor = project.step("doctor", "doctor", "--json")
    w.require(json.loads(doctor.stdout)["ok"], "Doctor reported a failure")
    shared_gc = json.loads(project.step("shared-gc", "storage", "gc", "--apply").stdout)
    w.require(not shared_gc["errors"] and shared_gc["entries"] and
              all(entry["action"] == "held_owned" and entry["owners"] > 0
                  for entry in shared_gc["entries"]),
              "Committed numerical blobs were not retained by shared collection")
    w.require(project.heads() == heads, "Shared collection changed a selected generation")
    report.update({"samples": samples, "first_run_native_fit_without_contrasts": True,
                   "native_producer_manifest_sha256": native_producers,
                   "fresh_private_shared_store": True,
                   "explicit_contrast_then_run_completed": True, "strict_export_survey_completed": True,
                   "survey_dimensions": {key: summary[key] for key in
                       ("sample_count", "gene_count", "correlation_gene_count")},
                   "condition_sample_counts": summary["stratification"]["levels"],
                   "selected_generations": len(heads), "unchanged_run_preserved_all_heads": True,
                   "shared_gc": shared_gc,
                   "scientific_table_sha256": outputs, "log_sha256": project.logs})
    w.require(w.compiler_inputs(REPO) == inputs and w.digest(binary) == report["runtime"]["binary_sha256"],
              "Compiler inputs or binary changed during qualification")
    w.require(tool is None or w.digest(tool) == tool_hash, "Extractor changed during qualification")
    w.require(w.digest(Path(__file__)) == report["helper_sha256"] and
              w.digest(HERE.parent / "cli/workflow.py") == report["support_sha256"],
              "Qualification helpers changed during execution")
    w.require(w.digest(HERE / "manifest.json") == report["dataset_manifest_sha256"] and
              {path.name: w.digest(path) for path in references} == report["reference_sha256"],
              "Pinned inputs changed during execution")
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
