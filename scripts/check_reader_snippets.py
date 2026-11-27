#!/usr/bin/env python3
"""Check the matrix reader snippets in docs/snippets against real RNAA files.

Writes small native matrices and AnnData exports with `rnaa-bench reader-fixture`,
then reads both matrices with the Python snippet (needs h5py and
pandas) and the R snippet (needs Rscript and hdf5r). A snippet whose
interpreter or library is missing is reported as skipped, not failed. The
Python check also reads the compressed AnnData exports with h5py.
Pass --require-both to fail if either snippet is skipped.
"""
import argparse
import importlib.util
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SNIPPETS = os.path.join(ROOT, "docs", "snippets")


def write_matrices(directory, benchmark):
    prefix = [os.path.abspath(benchmark)] if benchmark else [
        "cargo", "run", "--quiet", "--locked", "-p", "rnaa-bench", "--",
    ]
    subprocess.run([*prefix, "reader-fixture", directory], cwd=ROOT, check=True)


def check_python(directory):
    if not all(importlib.util.find_spec(name) for name in ("h5py", "pandas")):
        return "skipped (h5py or pandas not installed)"
    import h5py

    sys.path.insert(0, SNIPPETS)
    from read_rnaa_matrix import read_rnaa_matrix

    counts = read_rnaa_matrix(os.path.join(directory, "counts.h5"))
    expression = read_rnaa_matrix(os.path.join(directory, "expression.h5"))
    assert list(counts.index) == ["gene0", "gene1", "gene2", "gene3"]
    assert list(counts.columns) == ["symbol", "biotype", "S0", "S1", "S2"]
    assert counts.loc["gene2", "S1"] == 21 and counts.loc["gene1", "symbol"] == "MALAT1"
    assert expression.loc["gene3", "S2"] == 3.5 and expression.loc["gene2", "biotype"] == ""
    for kind, table, dtype in (("counts", counts, "uint32"),
                               ("expression", expression, "float64")):
        exported = os.path.join(directory, f"{kind}.h5ad")
        with h5py.File(exported, "r") as file:
            values = file["X"]
            assert values.compression == "gzip" and values.compression_opts == 1
            assert values.dtype.name == dtype
            assert (values[:] == table[["S0", "S1", "S2"]].to_numpy().T).all()
            assert list(file["obs/_index"].asstr()[:]) == ["S0", "S1", "S2"]
            assert list(file["var/_index"].asstr()[:]) == list(table.index)
    return "ok"


def check_r(directory):
    if shutil.which("Rscript") is None:
        return "skipped (Rscript not installed)"
    probe = subprocess.run(["Rscript", "-e", "library(hdf5r)"], capture_output=True)
    if probe.returncode != 0:
        return "skipped (hdf5r not installed)"
    script = f"""
source("{os.path.join(SNIPPETS, 'read_rnaa_matrix.R')}")
counts <- read_rnaa_matrix("{os.path.join(directory, 'counts.h5')}")
expression <- read_rnaa_matrix("{os.path.join(directory, 'expression.h5')}")
stopifnot(identical(rownames(counts), paste0("gene", 0:3)))
stopifnot(identical(colnames(counts), c("S0", "S1", "S2")))
stopifnot(counts["gene2", "S1"] == 21, expression["gene3", "S2"] == 3.5)
stopifnot(attr(counts, "symbol")[2] == "MALAT1", attr(expression, "biotype")[3] == "")
"""
    subprocess.run(["Rscript", "-e", script], check=True)
    return "ok"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-both", action="store_true")
    parser.add_argument("--benchmark", help="Use an existing rnaa-bench executable")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        write_matrices(directory, args.benchmark)
        python_result = check_python(directory)
        r_result = check_r(directory)
        print("python snippet:", python_result)
        print("R snippet:", r_result)
        if args.require_both and (python_result != "ok" or r_result != "ok"):
            raise SystemExit("Both reader snippets must run")


if __name__ == "__main__":
    main()
