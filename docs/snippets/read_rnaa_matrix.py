import h5py
import numpy as np
import pandas as pd


def labels(f, name):
    offsets = f[f"{name}_offsets"][:]
    data = f[f"{name}_bytes"][:].tobytes()
    return [data[a:b].decode("utf-8") for a, b in zip(offsets[:-1], offsets[1:])]


def read_rnaa_matrix(path):
    """Return an RNAA native matrix as a genes x samples DataFrame."""
    with h5py.File(path, "r") as f:
        rows, columns = (int(n) for n in f["dimensions"][:])
        values = f["values"][:].reshape(rows, columns)
        frame = pd.DataFrame(values, index=labels(f, "rows"), columns=labels(f, "columns"))
        if f["annotations"][0] == 1:
            frame.insert(0, "biotype", labels(f, "biotypes"))
            frame.insert(0, "symbol", labels(f, "symbols"))
    return frame
