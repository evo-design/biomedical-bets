#!/usr/bin/env python3
"""Extract per-cell counts for the Y-null analysis from three CELLxGENE h5ad files (raw UMI counts).

For every selected cell it writes the total UMI count, the UMI counts of seven X-Y homolog pairs, XIST and the two
activator genes (CEACAM5, MSLN), together with donor, sex, age, tissue, cell type and sample annotations.

  oesophagus  CELLxGENE b07fb54c (Madissoon et al. 2019, oesophagus epithelium): all cells, both sexes
  tabula      CELLxGENE 53d208b0 (Tabula Sapiens): 10x cells of the epithelial compartment, both sexes
  colon       CELLxGENE 5ce42b38 (colon epithelium): all 10x cells, both sexes

Output: DATA/y-loss-normal-tissue/cells/cells_<name>.tsv.gz (sorted, no timestamps).
Run on SLURM (01_extract.sbatch); the Tabula Sapiens file is 10 GB and is read in row chunks.
"""
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "y-loss-normal-tissue"
DL = DATA / SLUG / "dl"
OUT = DATA / SLUG / "cells"
OUT.mkdir(parents=True, exist_ok=True)

# Ensembl IDs (GENCODE) of the genes counted per cell; symbols are checked against the file's feature_name.
GENES = {
    "RPS4Y1": "ENSG00000129824", "DDX3Y": "ENSG00000067048", "KDM5D": "ENSG00000012817", "UTY": "ENSG00000183878",
    "USP9Y": "ENSG00000114374", "EIF1AY": "ENSG00000198692", "ZFY": "ENSG00000067646",
    "RPS4X": "ENSG00000198034", "DDX3X": "ENSG00000215301", "KDM5C": "ENSG00000126012", "KDM6A": "ENSG00000147050",
    "USP9X": "ENSG00000124486", "EIF1AX": "ENSG00000173674", "ZFX": "ENSG00000005889",
    "XIST": "ENSG00000229807", "CEACAM5": "ENSG00000105388", "MSLN": "ENSG00000102854",
}
DATASETS = {
    "oesophagus": ("b07fb54c-d7ad-4995-8bb0-8f3d8611cabe.h5ad",
                   ["cell_type", "author_cell_type", "sex", "donor_id", "development_stage", "tissue", "assay",
                    "is_primary_data", "disease", "Time", "sample"]),
    "tabula": ("53d208b0-2cfd-4366-9866-c3c6114081bc.h5ad",
               ["cell_type", "free_annotation", "compartment", "sex", "donor_id", "development_stage", "tissue", "assay",
                "is_primary_data", "disease"]),
    "colon": ("5ce42b38-d867-487f-9b40-e8bb00b21d0b.h5ad",
              ["cell_type", "Celltype", "sex", "donor_id", "development_stage", "tissue", "assay", "is_primary_data",
               "disease", "biosample_id"]),
}
CHUNK = 20000


def obs_col(f, c):
    g = f["obs"][c]
    if isinstance(g, h5py.Group):
        cats = np.array([x.decode() if isinstance(x, bytes) else x for x in g["categories"][:]], dtype=object)
        return cats[g["codes"][:]]
    v = g[:]
    if v.dtype.kind in "SO":
        v = np.array([x.decode() if isinstance(x, bytes) else x for x in v], dtype=object)
    return v


def var_names(f, key):
    g = f["raw/var"][key]
    if isinstance(g, h5py.Group):
        cats = np.array([x.decode() for x in g["categories"][:]], dtype=object)
        return cats[g["codes"][:]]
    return np.array([x.decode() if isinstance(x, bytes) else x for x in g[:]], dtype=object)


def extract(name):
    fname, cols = DATASETS[name]
    path = DL / fname
    with h5py.File(path, "r") as f:
        obs = pd.DataFrame({c: obs_col(f, c) for c in cols})
        ens = var_names(f, f["raw/var"].attrs["_index"])  # index column (Ensembl gene ID)
        sym = var_names(f, "feature_name")
        pos = {e: i for i, e in enumerate(ens)}
        gidx = []
        for g, e in GENES.items():
            if e not in pos:
                raise RuntimeError(f"{name}: {g} ({e}) not in raw.var")
            s = str(sym[pos[e]]).split("_ENSG")[0]
            if s != g:
                raise RuntimeError(f"{name}: {e} is named {s}, expected {g}")
            gidx.append(pos[e])
        tenx = obs.assay.astype(str).str.startswith("10x").values
        prim = obs.is_primary_data.astype(bool).values
        sel = tenx & prim
        if name == "tabula":
            sel &= (obs.compartment.astype(str) == "epithelial").values
        rows = np.where(sel)[0]
        print(f"{name}: {len(obs)} cells, {len(rows)} selected", flush=True)
        g = f["raw/X"]
        if g.attrs.get("encoding-type") != "csr_matrix":
            raise RuntimeError(f"{name}: raw/X is not CSR")
        shape = tuple(g.attrs["shape"])
        indptr = g["indptr"][:]
        N = np.zeros(len(rows))
        C = np.zeros((len(rows), len(GENES)))
        done = 0
        for start in range(0, shape[0], CHUNK):
            stop = min(start + CHUNK, shape[0])
            want = rows[(rows >= start) & (rows < stop)]
            if len(want) == 0:
                continue
            a, b = indptr[start], indptr[stop]
            M = sp.csr_matrix((g["data"][a:b], g["indices"][a:b], indptr[start:stop + 1] - a),
                              shape=(stop - start, shape[1]))
            M = M[want - start]
            k = slice(done, done + len(want))
            N[k] = np.asarray(M.sum(axis=1)).ravel()
            C[k] = M[:, gidx].toarray()
            done += len(want)
        if done != len(rows):
            raise RuntimeError(f"{name}: extracted {done} of {len(rows)} rows")
        mx = float(np.max(C)) if C.size else 0.0
        frac = float(np.max(np.abs(C - np.round(C))))
        print(f"{name}: max gene count {mx}, max distance from integer {frac}", flush=True)
        if frac > 1e-6:
            raise RuntimeError(f"{name}: raw counts are not integers")
    out = obs.iloc[rows].reset_index(drop=True)
    out.insert(0, "row", rows)
    out.insert(0, "dataset", name)
    out["N"] = np.round(N).astype(np.int64)
    for j, gname in enumerate(GENES):
        out[gname] = np.round(C[:, j]).astype(np.int64)
    out = out.sort_values("row").reset_index(drop=True)
    dest = OUT / f"cells_{name}.tsv.gz"
    out.to_csv(dest, sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
    print(f"wrote {dest} ({len(out)} cells)", flush=True)


if __name__ == "__main__":
    names = sys.argv[1:] or list(DATASETS)  # optional subset of dataset names
    for n in names:
        extract(n)
