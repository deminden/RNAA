#!/usr/bin/env python3
"""Report concordance with the frozen airway, GTEx and yeast references."""
import argparse
import csv
import json
from collections import Counter
from pathlib import Path

from airway_concordance import column, numeric, read_table

ROOT = Path(__file__).resolve().parent
DIRECTIONS = ("B_vs_A", "A_vs_B")
EXPRESSION = {
    "gene_norm_counts": "normalized_counts", "vst": "vst", "size_factors": "size_factors",
}


def comparison(actual, expected):
    if actual.keys() != expected.keys():
        raise ValueError("Observed and reference row identities differ")
    headers = tuple(next(iter(expected.values())))[1:]
    return {
        name: column([(numeric(actual[key][name]), numeric(expected[key][name]))
                      for key in expected], name)
        for name in headers
    }


def records(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def observed_missingness(row):
    if numeric(row["pvalue"]) is None:
        if numeric(row["baseMean"]) == 0:
            return "all_zero_counts"
        return "raw_pvalue_unavailable"
    if numeric(row["padj"]) is None:
        return "adjusted_pvalue_unavailable_with_raw_pvalue"
    return None


def compare_contrast(actual, expected, reasons):
    metrics = comparison(actual, expected)
    missing_actual = {key: reason for key, row in actual.items()
                      if (reason := observed_missingness(row)) is not None}
    missing_expected = {key for key, row in expected.items() if observed_missingness(row)}
    if missing_expected != reasons.keys():
        raise ValueError("Frozen missingness evidence differs from the reference table")

    def significant(row, alpha):
        value = numeric(row["padj"])
        return value is not None and value < alpha

    changed_significance = {
        str(alpha): sorted(key for key in expected
                           if significant(actual[key], alpha) != significant(expected[key], alpha))
        for alpha in (0.10, 0.05)
    }
    return {
        "columns": metrics,
        "significance_changed_genes": changed_significance,
        "missingness": {
            "rnaa_observed": missing_actual,
            "rnaa_counts": Counter(missing_actual.values()),
            "reference_reasons": reasons,
            "reference_counts": Counter(reasons.values()),
        },
    }


def fit(actual, family, case, paths, expression_dir, expression=EXPRESSION):
    reference = ROOT / family
    evidence = records(reference / "missingness.tsv")
    expected_fit = read_table(reference / "missingness_models.tsv")[case]["dispersion_fit"]
    manifest = json.loads((actual / "manifest.json").read_text())["parameters"]
    tables = {
        want: comparison(read_table(actual / f"{have}.tsv"),
                         read_table(reference / expression_dir / f"{want}.tsv"))
        for have, want in expression.items()
    }
    contrasts = {}
    for label, (have, want) in paths.items():
        reasons = {row["gene_id"]: row["reason"] for row in evidence
                   if row["fit"] == case and row["contrast"] == label}
        contrasts[label] = compare_contrast(read_table(actual / have),
                                            read_table(reference / want), reasons)
    return {
        "de_engine_version": manifest["de_engine_version"],
        "reference_versions": json.loads((reference / "provenance.json").read_text())["versions"],
        "dispersion_fit": {"rnaa": manifest["dispersion_fit"]["selected"], "reference": expected_fit},
        "result_policies": manifest.get("result_policies", {}),
        "expression": tables,
        "contrasts": contrasts,
    }


def two_direction_paths(reference_dir, suffix=""):
    return {label: (f"de_{label}.tsv", f"{reference_dir}/{label}{suffix}.tsv") for label in DIRECTIONS}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("airway", "gtex", "yeast", "tximport"):
        parser.add_argument(f"--{name}", type=Path, metavar="RNAA_ACTUAL")
    args = parser.parse_args()
    report = {}
    if args.airway:
        report["airway"] = {case: fit(args.airway / case, "airway", case,
                                      two_direction_paths(case), case)
                            for case in ("unpaired", "cell_blocked")}
    if args.gtex:
        report["gtex"] = {case: fit(args.gtex / case, "gtex", case,
                                    two_direction_paths("with_replacement", suffix),
                                    "without_replacement")
                          for case, suffix in (("wald", ""), ("lrt", "_lrt"))}
    if args.yeast:
        paths = {"Cordycepin_vs_DMSO": ("wald.tsv", "wald.tsv")}
        expression = {name: name for name in ("counts", "normalized", "vst", "spearman")}
        report["yeast_reads"] = fit(args.yeast, "yeast_reads", "wald", paths, "", expression)
        report["yeast_reads"]["cpp_kallisto_counts"] = comparison(
            read_table(args.yeast / "counts.tsv"), read_table(ROOT / "yeast_reads/cpp_counts.tsv")
        )
    if args.tximport:
        paths = ("no_counts", "scaledTPM_counts", "lengthScaledTPM_counts", "length_factors")
        report["tximport_from_cpp_kallisto"] = {
            name: comparison(read_table(args.tximport / f"{name}.tsv"),
                             read_table(ROOT / "yeast_reads/kallisto" / f"{name}.tsv"))
            for name in paths
        }
    if not report:
        parser.error("select at least one panel")
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
