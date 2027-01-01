"""Donor x cell-type pseudobulk of raw UMI counts from the 48-donor single-cell islet atlas.

Reads $BB_DATA/iapp-insulin-aging/atlas/islet48_464a2c70-ebab-48c2-818d-be44c0a9c29e.h5ad (CELLxGENE; raw counts in
raw/X, CSR) in chunks of cells. For every donor x cell type it sums the cells, the total UMI over all genes, and the
UMI of a few genes. Writes
  results/atlas_pseudobulk.tsv   donor_id, cell_type, cells, umi, and one column per gene in GENES
  results/atlas_donors.tsv       one row per donor: age (years), sex, disease, procurement center ("unknown" if NA)
Run by compute.sbatch (reads about 10 GB; several minutes, under 8 GB of memory).
"""
import os
import sys
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
RES = A / "results"
RES.mkdir(exist_ok=True)
D = Path(os.environ.get("BB_DATA", "data")) / "iapp-insulin-aging"
H5 = D / "atlas" / "islet48_464a2c70-ebab-48c2-818d-be44c0a9c29e.h5ad"
GENES = ["IAPP", "INS", "PCSK1", "G6PC2", "SLC30A8", "ABCC8", "CDKN2A"]
STEP = 20000

f = h5py.File(H5, "r")


def obs(k):
    x = f["obs/" + k]
    if hasattr(x, "keys"):
        codes = x["codes"][:]
        if (codes < 0).any():
            raise RuntimeError(f"missing codes in obs/{k}")
        return x["categories"].asstr()[:][codes]
    return x.asstr()[:] if x.dtype.kind in "OS" else x[:]


cells = pd.DataFrame({k: obs(k) for k in ["donor_id", "cell_type", "development_stage", "sex", "disease", "Center"]})
fn = f["raw/var/feature_name"]
genes = fn["categories"].asstr()[:][fn["codes"][:]] if hasattr(fn, "keys") else fn.asstr()[:]
gi = {}
for g in GENES:
    hit = np.flatnonzero(genes == g)
    if len(hit) != 1:
        raise RuntimeError(f"{g}: {len(hit)} matches in raw/var/feature_name")
    gi[g] = int(hit[0])
X = f["raw/X"]
n_cells, n_genes = X.attrs["shape"]
if n_cells != len(cells) or n_genes != len(genes):
    raise RuntimeError("raw/X shape does not match obs/var")
indptr = X["indptr"][:].astype(np.int64)
umi = np.zeros(n_cells)
gcount = {g: np.zeros(n_cells) for g in GENES}
for i in range(0, n_cells, STEP):
    e = min(i + STEP, n_cells)
    s0, s1 = indptr[i], indptr[e]
    data = X["data"][s0:s1].astype(np.float64)
    idx = X["indices"][s0:s1]
    if (data < 0).any() or not np.allclose(data, np.round(data)):
        raise RuntimeError(f"non-count values in raw/X rows {i}-{e}")
    row = np.repeat(np.arange(e - i), np.diff(indptr[i:e + 1]))
    umi[i:e] = np.bincount(row, weights=data, minlength=e - i)
    for g, j in gi.items():
        m = idx == j
        gcount[g][i:e] = np.bincount(row[m], weights=data[m], minlength=e - i)
    print(f"cells {e}/{n_cells}", flush=True)

cells["umi"] = umi
for g in GENES:
    cells[g] = gcount[g]
pb = cells.groupby(["donor_id", "cell_type"], sort=True).agg(cells=("umi", "size"), umi=("umi", "sum"),
                                                              **{g: (g, "sum") for g in GENES}).reset_index()
pb.to_csv(RES / "atlas_pseudobulk.tsv", sep="\t", index=False, float_format="%.1f")

cells["age"] = cells.development_stage.str.extract(r"^(\d+)-year")[0].astype(float)
don = cells.groupby("donor_id", sort=True).agg(age=("age", "first"), n_age=("age", "nunique"), sex=("sex", "first"),
                                                disease=("disease", "first"), center=("Center", "first"),
                                                n_center=("Center", "nunique"))
if don.n_age.max() != 1 or don.n_center.max() != 1:
    raise RuntimeError("donor with more than one age or center")
don["center"] = don.center.replace({"NA": "unknown"})
don.drop(columns=["n_age", "n_center"]).to_csv(RES / "atlas_donors.tsv", sep="\t")
print("donors", len(don), "groups", len(pb), file=sys.stderr)
