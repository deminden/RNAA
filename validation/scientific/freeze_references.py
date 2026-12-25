#!/usr/bin/env python3
"""Seal independently generated R output. Regeneration is an explicit review step."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PINS = {"R": "4.6.2", "tximport": "1.40.0", "DESeq2": "1.52.0", "airway": "1.32.0", "ashr": "2.2.63", "kallisto": "0.52.0",
        "WGCNA": "1.74", "HellCor": "1.3", "fgsea": "1.38.0"}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("family", choices=["tximport", "correlation", "de_workflows", "modules", "module_enrichment", "airway", "gtex", "yeast_reads"])
    args = parser.parse_args()
    directory = ROOT / args.family
    with (directory / "versions.tsv").open() as stream:
        versions = {row["package"]: row["version"] for row in csv.DictReader(stream, delimiter="\t")}
    required = {"tximport": {"R", "tximport", "DESeq2"}, "correlation": {"R", "WGCNA", "HellCor"},
                "de_workflows": {"R", "DESeq2"}, "modules": {"R", "WGCNA", "fgsea"},
                "module_enrichment": {"R", "fgsea"},
                "airway": {"R", "DESeq2", "airway", "ashr"}, "gtex": {"R", "DESeq2"},
                "yeast_reads": {"R", "DESeq2", "tximport", "kallisto"}}[args.family]
    if set(versions) != required:
        raise ValueError(f"Expected exactly these pinned oracle packages: {sorted(required)}")
    new_deseq2 = args.family in {"airway", "de_workflows"}
    pins = {**PINS, "DESeq2": "1.54.0"} if new_deseq2 else PINS
    for name, version in versions.items():
        if pins.get(name) != version:
            raise ValueError(f"Unexpected oracle version {name}={version}")
    sources = json.loads((ROOT / "oracle_sources.json").read_text())
    generator = ROOT / {"tximport": "generate_import.R", "correlation": "generate_correlation.R",
                        "de_workflows": "generate_de.R", "modules": "generate_modules.R",
                        "module_enrichment": "generate_module_enrichment.R",
                        "airway": "generate_airway.R", "gtex": "generate_gtex.R",
                        "yeast_reads": "generate_yeast_reads.R"}[args.family]
    files = {}
    for path in sorted(directory.rglob("*")):
        if path.is_file() and path.name != "provenance.json":
            files[path.relative_to(directory).as_posix()] = {
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
    report = {"schema_version": 1, "oracle": "independent R package execution",
              "versions": versions,
              "generator": {"path": generator.name,
                            "sha256": hashlib.sha256(generator.read_bytes()).hexdigest()},
              "sources": {name: sources["DESeq2 1.54.0" if name == "DESeq2" and new_deseq2 else name]
                          for name in versions}, "files": files,
              "tolerances": {"continuous": {"absolute": 1e-9, "relative": 1e-9},
                             "wald_iterative": {"absolute": 1e-7, "relative": 1e-7},
                             "rounded_counts": "exact", "undefined": "matching missingness"}}
    if args.family == "de_workflows":
        source = ROOT.parents[1] / "fixtures/native_workflow_counts.tsv"
        report["generator"]["inputs"] = {"fixtures/native_workflow_counts.tsv": {
            "sha256": hashlib.sha256(source.read_bytes()).hexdigest()}}
    if args.family == "module_enrichment":
        report["generator"]["inputs"] = {
            f"validation/scientific/modules/workflow/{name}": {
                "sha256": hashlib.sha256((ROOT / "modules/workflow" / name).read_bytes()).hexdigest()}
            for name in ("rankings.tsv", "pathways.gmt")}
    if args.family == "gtex":
        report["sources"]["GTEx v8"] = sources["GTEx v8"]
    if args.family == "yeast_reads":
        inputs = ("validation/scientific/stage_yeast_reads.py", "validation/real-data-smoke/manifest.json")
        report["generator"]["inputs"] = {
            name: {"sha256": hashlib.sha256((ROOT.parents[1] / name).read_bytes()).hexdigest()}
            for name in inputs
        }
        report["tolerances"] = {
            "counts": "exact", "normalized": {"absolute": 1e-9, "relative": 1e-9},
            "spearman": {"absolute": 1e-12, "relative": 1e-12},
            "wald": "baseMean at normalized tolerance, exact missingness and significance calls at 0.05 and 0.10",
            "kallisto_import_counts": "exact in all three gene count modes",
            "kallisto_import_length_factors": {"absolute": 1e-10, "relative": 1e-10},
        }
    if args.family in {"airway", "gtex", "yeast_reads"}:
        if not {"missingness.tsv", "missingness_models.tsv"} <= files.keys():
            raise ValueError("Run generate_missingness.R before freezing this reference")
        classifier = ROOT / "generate_missingness.R"
        relative = classifier.relative_to(ROOT.parents[1]).as_posix()
        report["generator"].setdefault("inputs", {})[relative] = {
            "sha256": hashlib.sha256(classifier.read_bytes()).hexdigest()}
    (directory / "provenance.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"Sealed {len(files)} files for {args.family}; versions {versions}")

if __name__ == "__main__":
    main()
