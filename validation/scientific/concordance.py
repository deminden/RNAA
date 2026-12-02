#!/usr/bin/env python3
"""Report concordance with the frozen airway, GTEx and yeast references."""
import argparse
import csv
import json
import math
import statistics
from collections import Counter
from itertools import groupby
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DIRECTIONS = ("B_vs_A", "A_vs_B")
EXPRESSION = {
    "gene_norm_counts": "normalized_counts", "vst": "vst", "size_factors": "size_factors",
}


def read_table(path):
    with path.open() as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        headers = reader.fieldnames
        if not headers or len(set(headers)) != len(headers):
            raise ValueError(f"{path}: missing or duplicate headers")
        rows = {}
        for row in reader:
            key = row[headers[0]]
            if not key or key in rows or None in row or None in row.values():
                raise ValueError(f"{path}: invalid row {reader.line_num}")
            rows[key] = row
        if not rows:
            raise ValueError(f"{path}: no data rows")
        return rows


def numeric(value):
    if value in ("", "NA", "NaN"):
        return None
    count = float(value)
    if not math.isfinite(count):
        raise ValueError(f"Unexpected non-finite value: {value}")
    return count


def ranks(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    output = [0.0] * len(values)
    start = 0
    for _, tied in groupby(order, key=values.__getitem__):
        indices = list(tied)
        stop = start + len(indices)
        for index in indices:
            output[index] = (start + stop - 1) / 2
        start = stop
    return output


def spearman(pairs):
    if len(pairs) < 2:
        return None
    a, b = (ranks(values) for values in zip(*pairs))
    mean_a, mean_b = statistics.mean(a), statistics.mean(b)
    x = [value - mean_a for value in a]
    y = [value - mean_b for value in b]
    scale = math.sqrt(
        math.fsum(value ** 2 for value in x) * math.fsum(value ** 2 for value in y)
    )
    if scale == 0:
        return None
    return max(-1.0, min(1.0, math.fsum(a * b for a, b in zip(x, y)) / scale))


def column(ordered_pairs, name):
    pairs = [(a, b) for a, b in ordered_pairs if a is not None and b is not None]
    evidence = {
        "comparable": len(pairs),
        "missingness_differences": sum((a is None) != (b is None) for a, b in ordered_pairs),
        "max_absolute_error": max((abs(a - b) for a, b in pairs), default=None),
        "max_relative_error_when_expected_nonzero": max((abs((a - b) / b) for a, b in pairs if b), default=None),
    }
    if name == "stat":
        evidence["spearman"] = spearman(pairs)
    if name == "padj":
        evidence["significance_changes"] = {
            alpha: sum(
                (a is not None and a < alpha) != (b is not None and b < alpha)
                for a, b in ordered_pairs
            )
            for alpha in (0.05, 0.1)
        }
    return evidence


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
