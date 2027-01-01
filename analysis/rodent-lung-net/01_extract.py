"""Cells with at least one raw count of SLC6A2, SLC6A4, and endothelial markers, per cell group, in seven CELLxGENE h5ads.

For each dataset, writes results/groups_<label>.tsv: one row per (tissue, disease, study, cell type, author label,
assay, developmental stage) with the number of cells, donors, and cells with at least one count of each gene. Raw
counts come from raw/X when present, else X; the step stops if the matrix is not CSR, holds non-integer values in the
extracted genes, or lacks SLC6A2 or SLC6A4. A marker missing from a dataset is reported and left empty.

    python3 analysis/rodent-lung-net/01_extract.py [label ...]     # default: all datasets
"""
import sys

import h5py
import numpy as np
import pandas as pd

from common import DATASETS, HUMAN_GENES, IN, MOUSE_GENES, REQUIRED, RES, log

OBS = {"tissue": "tissue", "disease": "disease", "cell_type": "cell_type", "assay": "assay",
       "dev": "development_stage", "donor_id": "donor_id", "study": "study"}


def read_col(grp, name):
    obj = grp[name]
    if isinstance(obj, h5py.Group):
        cats = np.array([c.decode() if isinstance(c, bytes) else str(c) for c in obj["categories"][:]], dtype=object)
        codes = obj["codes"][:]
        return np.where(codes >= 0, cats[np.clip(codes, 0, None)], "NA")
    arr = obj[:]
    if arr.dtype.kind in ("S", "O"):
        arr = np.array([a.decode() if isinstance(a, bytes) else a for a in arr], dtype=object)
    return arr


def extract(path, genes, label_col):
    h = h5py.File(path, "r")
    mat = "raw/X" if "raw/X" in h else "X"
    vgrp = h["raw/var"] if (mat == "raw/X" and "raw/var" in h) else h["var"]
    X = h[mat]
    enc = X.attrs.get("encoding-type", "")
    enc = enc.decode() if isinstance(enc, bytes) else enc
    if enc != "csr_matrix":
        raise SystemExit(f"{path}: matrix {mat} is {enc}, not CSR")
    names = np.array([str(n) for n in read_col(vgrp, "feature_name")], dtype=object)
    col = {}
    for g in genes:
        hit = np.where(names == g)[0]
        if len(hit) == 0:
            if g.upper() in REQUIRED:
                raise SystemExit(f"{path}: required gene {g} not found")
            log(f"WARNING {path}: marker {g} not in var; left empty")
            continue
        if len(hit) > 1:
            raise SystemExit(f"{path}: gene {g} found {len(hit)} times")
        col[g] = int(hit[0])
    indptr = X["indptr"][:].astype(np.int64)
    n_obs = len(indptr) - 1
    cols = np.array(sorted(col.values()))
    order = [g for g, _ in sorted(col.items(), key=lambda kv: kv[1])]
    M = np.zeros((n_obs, len(cols)), dtype=np.float32)
    nnz, CH, s, nonint = int(indptr[-1]), 100_000_000, 0, 0
    while s < nnz:
        e = min(nnz, s + CH)
        ind = X["indices"][s:e]
        m = np.isin(ind, cols)
        if m.any():
            pos = np.nonzero(m)[0]
            dat = X["data"][s:e][pos]
            rows = np.searchsorted(indptr, pos + s, side="right") - 1
            M[rows, np.searchsorted(cols, ind[pos])] = dat
            nonint += int(np.sum(np.abs(dat - np.round(dat)) > 1e-6))
        s = e
    if nonint:
        raise SystemExit(f"{path}: {nonint} non-integer values in the extracted genes; not raw counts")
    obs = pd.DataFrame({k: read_col(h["obs"], v) if v in h["obs"] else "NA" for k, v in OBS.items()})
    obs["author_label"] = read_col(h["obs"], label_col)
    for c in obs.columns:
        obs[c] = obs[c].astype(str)
    pos = pd.DataFrame(M > 0, columns=[g.upper() for g in order])
    log(path.name, "cells", n_obs, "nnz", nnz, "genes", order)
    return obs, pos


labels = sys.argv[1:] or list(DATASETS)
for label in labels:
    ds, sp, label_col, _ = DATASETS[label]
    genes = HUMAN_GENES if sp == "human" else MOUSE_GENES
    obs, pos = extract(IN / "cellxgene" / f"{ds}.h5ad", genes, label_col)
    keys = ["tissue", "disease", "study", "cell_type", "author_label", "assay", "dev"]
    df = pd.concat([obs, pos], axis=1)
    agg = {"n": ("donor_id", "size"), "n_donors": ("donor_id", "nunique")}
    agg.update({f"pos_{g}": (g, "sum") for g in pos.columns})
    out = df.groupby(keys, sort=True).agg(**agg).reset_index()
    for g in [x.upper() for x in genes]:
        if f"pos_{g}" not in out.columns:
            out[f"pos_{g}"] = np.nan
    out = out[keys + ["n", "n_donors"] + [f"pos_{g.upper()}" for g in genes]]
    out.insert(0, "dataset", label)
    out = out.sort_values(keys).reset_index(drop=True)
    out.to_csv(RES / f"groups_{label}.tsv", sep="\t", index=False)
    log(label, ds, "groups", len(out), "SLC6A2-positive cells", int(pos["SLC6A2"].sum()), "of", len(pos))
