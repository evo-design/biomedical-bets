"""Donor x cell-type pseudobulk of the AIDA and OneK1K PBMC datasets and of the mouse cardiac-injury atlas of Cortada
et al. 2024 (CELLxGENE h5ad files).

For every donor and author cell-type label (for the mouse atlas, cell type and tissue, for example "monocyte | blood"), sums the raw counts of every gene and counts the cells with at least one
count. Raw integer counts are read from raw.X when the file has it (AIDA keeps normalized values in X) and from X
otherwise (OneK1K); the script stops if the chosen matrix is not integer. Output per dataset, in DATA/<slug>/pb/<name>/:
counts.npz and detected.npz (groups x genes, sparse), groups.tsv (donor, celltype, n_cells), genes.tsv. A dataset whose
output already exists is skipped (delete the folder to rebuild)."""
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import IN, PB, log

SETS = {
    "aida": ("a4be8aed-8456-4be7-9cb4-06ce76bdc0b4.h5ad", "author_cell_type", "donor_id"),
    "onek1k": ("a3f5651f-cd1a-4d26-8165-74964b79b4f2.h5ad", "predicted.celltype.l2", "donor_id"),
    "cortada": ("0f1d964f-af91-4a44-b834-c816242ae74b.h5ad", ["cell_type", "tissue"], "donor_id"),
}


def obs_col(h, col):
    g = h["obs"][col]
    if isinstance(g, h5py.Group):  # categorical
        cats = g["categories"][:].astype(str)
        return cats[g["codes"][:]]
    return g[:].astype(str)


def build(name, fname, ctcol, dcol):
    out = PB / name
    if (out / "genes.tsv").exists():
        log(f"{name}: pseudobulk exists, skipped")
        return
    out.mkdir(parents=True, exist_ok=True)
    h = h5py.File(IN / "cellxgene" / fname, "r")
    M = h["raw/X"] if "raw" in h else h["X"]
    src = "raw.X" if "raw" in h else "X"
    n, g = (int(x) for x in M.attrs["shape"])
    indptr = M["indptr"][:]
    # integer check on the first 2,000 cells
    d0 = M["data"][indptr[0]:indptr[2000]]
    frac_int = float(np.mean(np.abs(d0 - np.round(d0)) < 1e-6))
    log(f"{name}: {n} cells x {g} genes from {src}; fraction integer {frac_int:.4f}")
    assert frac_int > 0.999, f"{name}: {src} is not raw counts"
    if isinstance(ctcol, list):
        ct = pd.Series(obs_col(h, ctcol[0]))
        for c in ctcol[1:]:
            ct = ct + " | " + pd.Series(obs_col(h, c))
        ct = ct.values
    else:
        ct = obs_col(h, ctcol)
    donor = obs_col(h, dcol)
    key = pd.Series(donor) + "||" + pd.Series(ct)
    codes, uniq = pd.factorize(key, sort=True)
    ng = len(uniq)
    acc_c = np.zeros((ng, g))
    acc_d = np.zeros((ng, g))
    step = 50000
    for s in range(0, n, step):
        e = min(n, s + step)
        a, b = indptr[s], indptr[e]
        X = sp.csr_matrix((M["data"][a:b].astype(np.float64), M["indices"][a:b], indptr[s:e + 1] - a), shape=(e - s, g))
        rows, local = np.unique(codes[s:e], return_inverse=True)
        G = sp.csr_matrix((np.ones(e - s), (local, np.arange(e - s))), shape=(len(rows), e - s))
        acc_c[rows] += (G @ X).toarray()
        X.data = np.ones_like(X.data)
        acc_d[rows] += (G @ X).toarray()
        log(f"  {name}: cells {s}-{e}")
    tot = acc_c.sum()
    assert np.abs(acc_c - np.round(acc_c)).max() < 1e-6, "summed counts are not integer"
    sp.save_npz(out / "counts.npz", sp.csr_matrix(acc_c))
    del acc_c
    sp.save_npz(out / "detected.npz", sp.csr_matrix(acc_d))
    del acc_d
    grp = pd.DataFrame({"key": uniq})
    grp[["donor", "celltype"]] = grp["key"].str.split(r"\|\|", n=1, expand=True)
    grp["n_cells"] = np.bincount(codes, minlength=ng)
    grp[["donor", "celltype", "n_cells"]].to_csv(out / "groups.tsv", sep="\t", index=False)
    var = h["var"]
    ids = var["_index"][:].astype(str) if "_index" in var else var[var.attrs["_index"]][:].astype(str)
    fn = var["feature_name"]
    sym = fn["categories"][:].astype(str)[fn["codes"][:]] if isinstance(fn, h5py.Group) else fn[:].astype(str)
    pd.DataFrame({"ensembl": ids, "symbol": sym}).to_csv(out / "genes.tsv", sep="\t", index=False)
    log(f"{name}: {ng} donor x cell-type groups, {len(set(donor))} donors, {tot:.0f} counts written to {out}")


for name, (fname, ctcol, dcol) in SETS.items():
    build(name, fname, ctcol, dcol)
