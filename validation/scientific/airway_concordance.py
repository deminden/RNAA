#!/usr/bin/env python3
"""Compare exported RNAA airway diagnostics with the independently frozen R tables."""
import argparse
import csv
import json
import math
import statistics
from itertools import groupby
from pathlib import Path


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


def compare(actual, oracle, prefixes):
    output = {}
    for observed, expected in prefixes:
        a = read_table(actual / f"{observed}.tsv")
        b = read_table(oracle / f"{expected}.tsv")
        if a.keys() != b.keys():
            raise ValueError(f"{observed}: row labels differ")
        columns = list(next(iter(b.values())))[1:]
        output[expected] = {
            name: column([(numeric(a[key][name]), numeric(b[key][name])) for key in b], name)
            for name in columns
        }
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("actual", type=Path, help="Directory set as RNAA_AIRWAY_ACTUAL")
    args = parser.parse_args()
    oracle = Path(__file__).parent / "airway"
    prefixes = [
        ("de_B_vs_A", "B_vs_A"), ("de_A_vs_B", "A_vs_B"),
        ("gene_norm_counts", "normalized_counts"), ("vst", "vst"), ("size_factors", "size_factors"),
    ]
    comparisons = {case: compare(args.actual / case, oracle / case, prefixes)
                   for case in ("unpaired", "cell_blocked")}
    print(json.dumps(comparisons, indent=2))


if __name__ == "__main__":
    main()
