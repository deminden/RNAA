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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("reference", type=Path, help="Contains pinned yeast.fa.gz and yeast.gtf.gz")
    parser.add_argument("project", type=Path, help="Fresh directory, retained for inspection")
    args = parser.parse_args()
    binary = args.binary.resolve(strict=True)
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
              "scope": "Fresh normal run with live ENA resolution/download, pinned local yeast reference, "
                       "native counts/model fit/correlation, explicit DE contrast, strict export/survey and "
                       "unchanged-head rerun. FASTQ inputs; no biological conclusion, DESeq2 parity, "
                       "SRA full-run or scale/power-loss qualification."}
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
        ("refs", "index_threads", 1), ("quant", "preprocess", False),
        ("quant", "worker_budget", 3), ("quant", "threads", 2), ("quant", "workers", 1),
        ("download", "concurrency", 2), ("resources", "cpu_threads", 3),
        ("resources", "memory_mb", 8192), ("resources", "disk_headroom_mb", 0),
        ("resources", "pool_root", str(project.root / "pool")),
        ("deseq2", "design", "~ condition"), ("corr", "model", "~ condition"),
        ("corr", "method", "spearman"), ("corr", "geneset", "topvar:1000"),
        ("corr", "output", "edges:topk=10"), ("corr", "threads", 1)])
    project.step("fresh-run", "run", timeout=900)
    samples = []
    for expected in dataset["samples"]:
        run = expected["run"]
        raw = [file for file in project.outputs("download", run) if file["kind"] == "FastqSingle"]
        w.require(len(raw) == 1, "Expected one native single-end source")
        w.require(w.digest(Path(raw[0]["path"])) == expected["downloaded_sha256"] and
                  w.digest(Path(raw[0]["path"]), "md5") == expected["ena_md5"] and
                  raw[0]["bytes"] == expected["fastq_bytes"], "Pinned read mismatch: " + run)
        info = next(file for file in project.outputs("quant", run) if file["kind"] == "QuantRunInfo")
        processed = json.loads(Path(info["path"]).read_text())["n_processed"]
        w.require(processed == expected["reads"], "Native processed-read count mismatch: " + run)
        project.lineage("lineage-" + run, "quant", run)
        samples.append({"run": run, "reads": processed, "fastq_sha256": raw[0]["checksum"],
                        "publisher_md5": expected["ena_md5"]})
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
    w.require(len(heads) == 11, "Unexpected complete pipeline generation count")
    w.require([(g, s, i) for g, s, i in initial_heads if g in ("download", "quant", "refs")] ==
              [(g, s, i) for g, s, i in heads if g in ("download", "quant", "refs")],
              "Contrast change replaced unrelated ingest/reference heads")
    doctor = project.step("doctor", "doctor", "--json")
    w.require(json.loads(doctor.stdout)["ok"], "Doctor reported a failure")
    report.update({"samples": samples, "first_run_native_fit_without_contrasts": True,
                   "explicit_contrast_then_run_completed": True, "strict_export_survey_completed": True,
                   "survey_dimensions": {key: summary[key] for key in
                       ("sample_count", "gene_count", "correlation_gene_count")},
                   "condition_sample_counts": summary["stratification"]["levels"],
                   "selected_generations": len(heads), "unchanged_run_preserved_all_heads": True,
                   "scientific_table_sha256": outputs, "log_sha256": project.logs})
    w.require(w.compiler_inputs(REPO) == inputs and w.digest(binary) == report["runtime"]["binary_sha256"],
              "Compiler inputs or binary changed during qualification")
    w.require(w.digest(Path(__file__)) == report["helper_sha256"] and
              w.digest(HERE.parent / "cli/workflow.py") == report["support_sha256"],
              "Qualification helpers changed during execution")
    w.require(w.digest(HERE / "manifest.json") == report["dataset_manifest_sha256"] and
              {path.name: w.digest(path) for path in references} == report["reference_sha256"],
              "Pinned inputs changed during execution")
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
