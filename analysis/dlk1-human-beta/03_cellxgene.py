#!/usr/bin/env python3
"""Stream raw UMI counts for DLK1/Dlk1 from three CELLxGENE islet atlases (Tritschler 2022, Hrovatin 2023, T2D48 2026).

Uses h5py in bounded chunks so peak memory stays below 2 GB. Writes:
  - results/tritschler_genes.tsv
  - results/hrovatin_genes.tsv
  - results/t2d48_genes.tsv
  - results/cellxgene_qc.tsv
"""
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

CXG = DATA / "dlk1-human-beta" / "cellxgene"
RES = HERE / "results"
RES.mkdir(parents=True, exist_ok=True)
CHUNK = 50_000_000


def read_col(grp, name):
    g = grp[name]
    if isinstance(g, h5py.Group) and "categories" in g:
        cats = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g["categories"][:]], dtype=object)
        codes = g["codes"][:]
        return np.where(codes >= 0, cats[np.clip(codes, 0, None)], "NA")
    if "__categories" in grp and name in grp["__categories"]:
        cats = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in grp["__categories"][name][:]], dtype=object)
        return cats[g[:]]
    v = g[:]
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in v], dtype=object)


def extract_h5ad(path, genes, group_cols, out_path, label):
    with h5py.File(path, "r") as f:
        obs = f["obs"]
        O = pd.DataFrame({c: read_col(obs, c) for c in group_cols})
        mg = f["raw"] if ("raw" in f and "X" in f["raw"]) else f
        X = mg["X"]
        varg = mg["var"]
        fn_key = "feature_name" if "feature_name" in varg else varg.attrs.get("_index", "_index")
        fn = np.array([str(x) for x in read_col(varg, fn_key)])
        enc = X.attrs.get("encoding-type", b"")
        enc = enc.decode() if isinstance(enc, bytes) else str(enc)
        shape = tuple(int(v) for v in (X.attrs["shape"] if "shape" in X.attrs else X.attrs["h5sparse_shape"]))
        ncell = shape[0]

        gidx = {}
        for g in genes:
            hit = np.where(fn == g)[0]
            if len(hit) == 0:
                hit = np.where(np.char.upper(fn) == g.upper())[0]
            if len(hit) == 0:
                raise RuntimeError(f"{label}: gene {g} not found")
            gidx[g] = int(hit[0])

        tot = np.zeros(ncell, dtype=np.float64)
        gx = {g: np.zeros(ncell, dtype=np.float64) for g in genes}

        if enc == "csr_matrix":
            indptr = X["indptr"][:]
            nnz = int(indptr[-1])
            for s in range(0, nnz, CHUNK):
                e = min(nnz, s + CHUNK)
                d = X["data"][s:e].astype(np.float64)
                ix = X["indices"][s:e]
                rows = np.searchsorted(indptr, np.arange(s, e), side="right") - 1
                tot += np.bincount(rows, weights=d, minlength=ncell)
                for g, j in gidx.items():
                    m = ix == j
                    if m.any():
                        gx[g][rows[m]] += d[m]
        elif enc == "csc_matrix":
            indptr = X["indptr"][:]
            for g, j in gidx.items():
                s, e = int(indptr[j]), int(indptr[j + 1])
                gx[g][X["indices"][s:e]] = X["data"][s:e].astype(np.float64)
            nnz = int(indptr[-1])
            for s in range(0, nnz, CHUNK):
                e = min(nnz, s + CHUNK)
                tot += np.bincount(X["indices"][s:e], weights=X["data"][s:e].astype(np.float64), minlength=ncell)
        else:
            for i in range(0, ncell, 20000):
                blk = X[i:i + 20000].astype(np.float64)
                tot[i:i + 20000] = blk.sum(axis=1)
                for g, j in gidx.items():
                    gx[g][i:i + 20000] = blk[:, j]

    qc_rows = []
    out_rows = []
    for g in genes:
        x = gx[g]
        nz = x[x > 0]
        non_int = float(np.mean(np.abs(nz - np.round(nz)) > 1e-6)) if len(nz) else 0.0
        qc_rows.append({
            "dataset": label, "gene": g, "n_cells": ncell, "n_nonzero": int(len(nz)),
            "non_integer_frac": non_int, "matrix": "raw/X" if mg is not f else "X",
        })
        cp = np.where(tot > 0, x / np.maximum(tot, 1.0) * 1e4, 0.0)
        D = O[group_cols].astype(str).assign(pos=(x > 0).astype(np.int64), cp=cp)
        agg = D.groupby(group_cols, as_index=False).agg(
            n=("pos", "size"), n_pos=("pos", "sum"), F=("pos", "mean"), E=("cp", "mean")
        )
        agg["gene"] = g
        out_rows.append(agg)

    R = pd.concat(out_rows, ignore_index=True)
    R = R[group_cols + ["gene", "n", "n_pos", "F", "E"]]
    R.sort_values(group_cols + ["gene"]).to_csv(out_path, sep="\t", index=False)
    print(f"{label}: {ncell} cells -> {out_path.name} ({len(R)} rows)", flush=True)
    return qc_rows


qc = []
qc += extract_h5ad(
    CXG / "tritschler_2022_human_islets.h5ad",
    ["DLK1", "INS", "GCG", "SST", "MAFB", "UCN3"],
    ["cell_type", "donor_id"],
    RES / "tritschler_genes.tsv",
    "tritschler_2022",
)
qc += extract_h5ad(
    CXG / "hrovatin_2023_mouse_islets.h5ad",
    ["Dlk1", "Ins1", "Ins2", "Gcg", "Sst", "Mafb", "Ucn3"],
    ["cell_type", "dataset", "disease", "diabetes_model", "development_stage"],
    RES / "hrovatin_genes.tsv",
    "hrovatin_2023",
)
qc += extract_h5ad(
    CXG / "t2d48_2026_human_beta.h5ad",
    ["DLK1", "INS", "GCG", "SST", "MAFB", "UCN3"],
    ["cell_type", "disease", "donor_id"],
    RES / "t2d48_genes.tsv",
    "t2d48_2026",
)
pd.DataFrame(qc).sort_values(["dataset", "gene"]).to_csv(RES / "cellxgene_qc.tsv", sep="\t", index=False)
