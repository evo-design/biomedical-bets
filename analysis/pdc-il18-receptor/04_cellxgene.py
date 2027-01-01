"""Two large human blood single-cell cohorts from CZ CELLxGENE Discover: AIDA (Asian Immune Diversity Atlas, data freeze
v1, 508 donors, 10x 5') and OneK1K (981 donors, 10x 3'). Pseudobulk of plasmacytoid DCs and type 2 conventional DCs.

For each donor and cell type with at least 10 cells, raw counts are summed and scaled to CPM; the cell type's value is
the mean over these donor groups (pooled CPM over all cells is also reported). n_cells counts every cell of the type in
the file, n_cells_kept only those in the kept donor groups, and n_donors every donor in the file. Percentile ranks are
among one-to-one orthologs in the file. Writes results/cellxgene_long.tsv."""
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import HUMAN_GENES, IN, RES, log, orthologs

U = orthologs()
MIN_CELLS = 10
FILES = [("AIDA scRNA-seq", "a4be8aed-8456-4be7-9cb4-06ce76bdc0b4.h5ad", "author_cell_type", "raw/X", {"pDC": "pDC", "cDC2": "cDC2"}),
         ("OneK1K scRNA-seq", "a3f5651f-cd1a-4d26-8165-74964b79b4f2.h5ad", "predicted.celltype.l2", "X", {"pDC": "pDC", "cDC2": "cDC2"})]


def obs_col(h, col):
    g = h["obs"][col]
    if isinstance(g, h5py.Group):
        return pd.Categorical.from_codes(g["codes"][:], g["categories"][:].astype(str)).astype(str)
    return g[:].astype(str)


def read_rows(X, rows, ncol):
    """CSR rows (sorted indices) of an h5ad sparse matrix group, read one row at a time."""
    indptr = X["indptr"][:]
    data, indices = X["data"], X["indices"]
    out_d, out_i, out_p = [], [], [0]
    for k, i in enumerate(rows):
        a, b = indptr[i], indptr[i + 1]
        out_d.append(data[a:b])
        out_i.append(indices[a:b])
        out_p.append(out_p[-1] + (b - a))
        if k % 5000 == 0:
            log("  rows read", k, "of", len(rows))
    return sp.csr_matrix((np.concatenate(out_d), np.concatenate(out_i), np.array(out_p)), shape=(len(rows), ncol))


rows_out = []
for name, fn, col, xkey, ctmap in FILES:
    h = h5py.File(IN / "cellxgene" / fn, "r")
    ct = obs_col(h, col)
    donor = obs_col(h, "donor_id")
    vg = h["raw/var" if xkey == "raw/X" else "var"]
    var = vg["_index"][:].astype(str)
    fn_ = vg["feature_name"]
    fname = (pd.Categorical.from_codes(fn_["codes"][:], fn_["categories"][:].astype(str)).astype(str)
             if isinstance(fn_, h5py.Group) else fn_[:].astype(str))
    X = h[xkey]
    log(name, "cells", len(ct), "genes", len(var), "donors", len(set(donor)))
    inU = np.isin(var, U.ensg.values)
    for label, c in ctmap.items():
        sel = np.where(ct == c)[0]
        M = read_rows(X, sel, len(var))
        frac_int = float(np.mean(M.data == np.round(M.data))) if M.nnz else np.nan
        assert frac_int == 1.0, f"{name}: counts are not integers"
        lib = np.asarray(M.sum(1)).ravel()
        d = donor[sel]
        groups = pd.Series(d).value_counts()
        keep = groups[groups >= MIN_CELLS].index
        cpms = []
        for g in sorted(keep):
            m = d == g
            cpms.append(np.asarray(M[m].sum(0)).ravel() / lib[m].sum() * 1e6)
        meancpm = np.mean(cpms, axis=0)
        pooled = np.asarray(M.sum(0)).ravel() / lib.sum() * 1e6
        det = np.asarray((M > 0).mean(0)).ravel()
        rk = pd.Series(meancpm[inU], index=var[inU]).rank(pct=True, method="average")
        log(f"  {label}: {len(sel)} cells, {len(groups)} donors, {len(keep)} donor groups with >= {MIN_CELLS} cells")
        for gname in HUMAN_GENES:
            idx = np.where(fname == gname)[0]
            if len(idx) == 0:
                continue
            i = idx[0]
            rows_out.append(dict(dataset=name, species="human", celltype=label, gene=gname, value=float(meancpm[i]), unit="CPM",
                                 pct_rank=float(rk.loc[var[i]]) if var[i] in rk.index else np.nan, n_universe=int(rk.shape[0]), pooled_cpm=float(pooled[i]),
                                 frac_detected=float(det[i]), n_cells=int(len(sel)), n_donor_groups=int(len(keep)),
                                 n_cells_kept=int(groups[groups >= MIN_CELLS].sum()), n_donors=int(len(set(donor)))))
    h.close()

L = pd.DataFrame(rows_out).sort_values(["dataset", "gene", "celltype"]).reset_index(drop=True)
L.to_csv(RES / "cellxgene_long.tsv", sep="\t", index=False, float_format="%.6g")
log(L[L.gene.isin(["IL18R1", "IL18RAP"])].to_string())
