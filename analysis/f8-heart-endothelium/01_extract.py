"""Per-cell raw counts of F8 and endothelial markers from nine CELLxGENE h5ads.

For each dataset, writes $BB_DATA/f8-heart-endothelium/cells/<label>.parquet (an intermediate, one row per cell): the obs columns
below, total raw counts, and raw counts of F8, PECAM1, CDH5, and VWF (mouse symbols in mouse data). Raw counts come
from raw/X when present, else X; the script stops if the matrix is not CSR or holds non-integer values.

    python3 analysis/f8-heart-endothelium/01_extract.py [label ...]     # default: all datasets
"""
import sys

import h5py
import numpy as np
import pandas as pd

from common import IN, log

DATASETS = {  # label: (dataset id, species)
    "ts": ("53d208b0-2cfd-4366-9866-c3c6114081bc", "human"),          # Tabula Sapiens
    "tms": ("48b37086-25f7-4ecd-be66-f5bb378e3aea", "mouse"),         # Tabula Muris Senis, 10x droplet
    "lung_human": ("8c42cfd0-0b0a-46d5-910c-fc833d83c45e", "human"),  # Travaglini et al. 2020
    "lung_mouse": ("047d57f2-4d14-45de-aa98-336c6f583750", "mouse"),  # mouse lung development atlas
    "heart_mouse": ("7b6bab5a-f9c4-4a56-9ed4-3b9079b14867", "mouse"), # mouse heart, kidney, liver after infarction
    "muscle_human": ("f854421b-d231-4231-9b23-fc3be7fbee45", "human"),  # Kedlian et al. 2024, endothelial cells
    "muscle_mouse": ("bedee313-cbf4-44a5-a0cd-2ca5bb2068dc", "mouse"),  # Kedlian et al. 2024, hindlimb muscle
    "fat_human": ("cda48edf-331d-4ada-96ea-104ccb3147dd", "human"),   # Emont et al. 2022, vascular nuclei
    "fat_mouse": ("e2529f66-d051-4670-b34a-7dca4e474f9f", "mouse"),   # Emont et al. 2022, vascular nuclei
}
GENES = {"human": ["F8", "PECAM1", "CDH5", "VWF"], "mouse": ["F8", "Pecam1", "Cdh5", "Vwf"]}
OBS = ["tissue", "cell_type", "assay", "donor_id", "development_stage", "disease", "is_primary_data", "suspension_type"]


def read_col(grp, name):
    obj = grp[name]
    if isinstance(obj, h5py.Group):
        cats = np.array([c.decode() if isinstance(c, bytes) else str(c) for c in obj["categories"][:]], dtype=object)
        codes = obj["codes"][:]
        return np.where(codes >= 0, cats[np.clip(codes, 0, None)], None)
    arr = obj[:]
    if arr.dtype.kind in ("S", "O"):
        arr = np.array([a.decode() if isinstance(a, bytes) else a for a in arr], dtype=object)
    return arr


def extract(path, genes):
    h = h5py.File(path, "r")
    mat = "raw/X" if "raw/X" in h else "X"
    vgrp = h["raw/var"] if (mat == "raw/X" and "raw/var" in h) else h["var"]
    X = h[mat]
    enc = X.attrs.get("encoding-type", "")
    enc = enc.decode() if isinstance(enc, bytes) else enc
    if enc != "csr_matrix":
        raise SystemExit(f"{path}: matrix {mat} is {enc}, not CSR")
    n_obs = int(X.attrs["shape"][0])
    names = read_col(vgrp, "feature_name") if "feature_name" in vgrp else None
    if names is None:  # raw/var without symbols: borrow them from var by id
        v = h["var"]
        m = dict(zip(read_col(v, v.attrs["_index"]), read_col(v, "feature_name")))
        names = np.array([m.get(i, i) for i in read_col(vgrp, vgrp.attrs["_index"])], dtype=object)
    names = np.array([str(n) for n in names], dtype=object)
    col = {}
    for g in genes:
        hit = np.where(names == g)[0]
        if len(hit) != 1:
            raise SystemExit(f"{path}: gene {g} found {len(hit)} times")
        col[g] = int(hit[0])
    indptr = X["indptr"][:].astype(np.int64)
    counts = {g: np.zeros(n_obs) for g in genes}
    total = np.zeros(n_obs)
    nonint = 0
    row, CH = 0, 50_000_000
    while row < n_obs:
        end_row = int(np.searchsorted(indptr, indptr[row] + CH, side="right") - 1)
        end_row = min(max(end_row, row + 1), n_obs)
        s, e = int(indptr[row]), int(indptr[end_row])
        data = X["data"][s:e].astype(np.float64)
        ind = X["indices"][s:e]
        nonint += int(np.sum(np.abs(data - np.round(data)) > 1e-6))
        rid = np.repeat(np.arange(end_row - row), np.diff(indptr[row:end_row + 1]))
        total[row:end_row] = np.bincount(rid, weights=data, minlength=end_row - row)
        for g, c in col.items():
            m = ind == c
            if m.any():
                counts[g][row:end_row] = np.bincount(rid[m], weights=data[m], minlength=end_row - row)
        row = end_row
    if nonint:
        raise SystemExit(f"{path}: {nonint} non-integer values; not raw counts")
    df = pd.DataFrame({"total": total})
    for c in OBS:
        if c in h["obs"]:
            df[c] = read_col(h["obs"], c)
    for g in genes:
        df[g.upper()] = counts[g]
    return df


OUT = IN / "cells"
OUT.mkdir(exist_ok=True)
labels = sys.argv[1:] or list(DATASETS)
for label in labels:
    ds, sp = DATASETS[label]
    df = extract(IN / "cellxgene" / f"{ds}.h5ad", GENES[sp])
    df.insert(0, "dataset", ds)
    df.to_parquet(OUT / f"{label}.parquet", index=False)
    log(label, ds, df.shape, "F8 >= 1 in", int((df.F8 >= 1).sum()), "cells")
