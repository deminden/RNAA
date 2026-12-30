#!/usr/bin/env python3
"""Replay the 200-library Cox–Reid regression through RNAA and strict export."""

import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import tempfile

from calibration.export import export_directory, verified_export
from run import CONTRAST, manifest_entries, run, run_measured, verify_dataset_files


SAMPLES = 200
GENES = 98
DESIGN = "~ batch + condition"
TABLES = {
    **{f"de/{name}{suffix}.tsv": (GENES, SAMPLES + columns)
       for name in ("gene_counts", "gene_norm_counts", "vst")
       for suffix, columns in (("", 1), ("_annotated", 3))},
    "de/sample_metadata.tsv": (SAMPLES, 6),
    "de/size_factors.tsv": (SAMPLES, 2),
}
WALD_TABLES = ("de/de_condition_B_vs_A.tsv", "de/de_condition_B_vs_A_annotated.tsv")
WALD_COLUMNS = ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]


def set_batches(project, levels):
    path = project / "metadata" / "samplesheet.tsv"
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    seen = Counter()
    for row in rows:
        condition = row["condition"]
        row["batch"] = f"B{seen[condition] % levels:03}"
        seen[condition] += 1
    if seen != {"A": SAMPLES // 2, "B": SAMPLES // 2}:
        raise ValueError(f"unexpected fixture conditions {seen}")
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def check_tables(directory, samples):
    for name, (height, width) in TABLES.items():
        with (directory / name).open(newline="") as stream:
            header, *rows = csv.reader(stream, delimiter="\t")
        if len(header) != width or len(rows) != height or any(len(row) != width for row in rows):
            raise ValueError(f"unexpected dimensions in {name}")
        if name.endswith("sample_metadata.tsv") or name.endswith("size_factors.tsv"):
            if [row[0] for row in rows] != samples:
                raise ValueError(f"incorrect sample order in {name}")
        else:
            if header[-SAMPLES:] != samples:
                raise ValueError(f"incorrect sample columns in {name}")
            if not all(math.isfinite(float(value)) for row in rows for value in row[-SAMPLES:]):
                raise ValueError(f"nonfinite value in {name}")
        if name.endswith("size_factors.tsv"):
            factors = [float(row[1]) for row in rows]
            if not all(math.isfinite(value) and value > 0 for value in factors):
                raise ValueError("nonpositive or nonfinite size factor")


def check_wald(directory):
    genes = [f"SYNG{gene:06}" for gene in range(GENES)]
    values = []
    for name in WALD_TABLES:
        with (directory / name).open(newline="") as stream:
            header, *rows = csv.reader(stream, delimiter="\t")
        if (header[0] != "gene_id" or header[-len(WALD_COLUMNS):] != WALD_COLUMNS
                or any(len(row) != len(header) for row in rows) or [row[0] for row in rows] != genes):
            raise ValueError(f"incorrect Wald columns or gene order in {name}")
        numeric = [row[-len(WALD_COLUMNS):] for row in rows]
        if not all(math.isfinite(float(value)) for row in numeric for value in row if value):
            raise ValueError(f"nonfinite Wald result in {name}")
        if not any(row[-2] for row in numeric):
            raise ValueError(f"no tested genes in {name}")
        values.append(numeric)
    if values[0] != values[1]:
        raise ValueError("annotated Wald results differ from the unannotated table")


def qualify(bench, binary, dataset, project, levels):
    run([bench, "setup", binary, dataset, project, "--cpu-threads", "2",
         "--memory-mb", "2048", "--disk-headroom-mb", "64"])
    set_batches(project, levels)
    command = [binary, "--root", project]
    fit, wall, rss = run_measured([*command, "deseq2", *CONTRAST])
    result = {"batch_levels": levels, "wall_seconds": wall, "peak_rss_bytes": rss}
    if fit.returncode != 0:
        return {**result, "status": "fit_failed", "diagnostic": fit.stderr.strip()}

    export = run([*command, "export", "--what", "all", "--require-current"])
    directory = export_directory(export.stdout, "export")
    if directory.resolve().parent != (project / "exports").resolve():
        raise ValueError("strict export returned a path outside the project")
    manifest, digests = verified_export(export.stdout, "export")
    proofs = manifest["current_request_validation"]["requests"]
    if len(proofs) != 1 or proofs[0]["output_group"] != "de":
        raise ValueError("strict export did not verify the current DE request")

    design = json.loads((directory / "provenance/de/model_design.json").read_text())
    samples = design["samples"]
    columns = len(design["coefficient_names"])
    if (design["formula"] != DESIGN or len(samples) != SAMPLES or len(set(samples)) != SAMPLES
            or columns != levels + 1 or design["rank"] != columns
            or design["residual_degrees_of_freedom"] != SAMPLES - columns):
        raise ValueError("published design differs from the full-rank fixture")
    check_tables(directory, samples)
    check_wald(directory)
    produced = json.loads((directory / "provenance/de/deseq2_manifest.json").read_text())
    if (produced["parameters"]["test"] != "wald"
            or produced["parameters"]["contrasts"] != ["condition:B-A"]):
        raise ValueError("published Wald contrast differs from the fixture")
    return {**result, "status": "passed", "samples": len(samples), "genes": GENES,
            "coefficients": columns, "residual_df": design["residual_degrees_of_freedom"],
            "rsdeseq2": produced["tool_versions"]["rsdeseq2"],
            "request_sha256": proofs[0]["request_sha256"],
            "table_sha256": {name: digests[name] for name in (*TABLES, *WALD_TABLES)}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bench", type=Path, help="built rnaa-bench binary")
    parser.add_argument("rnaa", type=Path, help="RNAA binary to qualify")
    parser.add_argument("--control-rnaa", type=Path, help="compare the 16-level control exactly")
    args = parser.parse_args()
    bench, binary = args.bench.resolve(strict=True), args.rnaa.resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix="rnaa-wide-de-") as temp:
        root = Path(temp).resolve()
        dataset = root / "dataset"
        fixture = run([bench, "matrix", dataset, "--samples", str(SAMPLES), "--transcripts", "384",
                       "--seed", "20261118"])
        checksums = root / "dataset.sha256"
        checksums.write_text(fixture.stdout)
        verify_dataset_files(dataset, manifest_entries(checksums))
        narrow = qualify(bench, binary, dataset, root / "narrow", 16)
        wide = qualify(bench, binary, dataset, root / "wide", 100)
        report = {"dataset_manifest_sha256": hashlib.sha256(checksums.read_bytes()).hexdigest(),
                  "narrow": narrow, "wide": wide}
        passed = narrow["status"] == wide["status"] == "passed"
        if args.control_rnaa:
            control = qualify(bench, args.control_rnaa.resolve(strict=True), dataset,
                              root / "narrow-control", 16)
            identical = (control["status"] == narrow["status"] == "passed"
                         and control["table_sha256"] == narrow["table_sha256"])
            report.update(narrow_control=control, narrow_tables_identical=identical)
            passed = passed and identical
    print(json.dumps(report, indent=2))
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
