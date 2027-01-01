"""Shared settings and helpers for the s1pr5-patrolling-monocytes analysis."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "s1pr5-patrolling-monocytes"
IN = DATA / SLUG
PB = IN / "pb"
AN = REPO / "analysis" / SLUG
RES = AN / "results"
FIG = AN / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG


def log(*a):
    print(*a, flush=True)


def mgi_one_to_one():
    """Strict one-to-one human-mouse ortholog pairs from the MGI homology report (one human and one mouse gene per
    homology class). Returns a DataFrame with columns hsym, msym."""
    h = pd.read_csv(IN / "mgi" / "HOM_MouseHumanSequence.rpt", sep="\t", dtype=str)
    h = h[["DB Class Key", "Common Organism Name", "Symbol"]]
    hu = h[h["Common Organism Name"] == "human"]
    mo = h[h["Common Organism Name"].str.startswith("mouse")]
    nh = hu.groupby("DB Class Key").size()
    nm = mo.groupby("DB Class Key").size()
    keys = sorted(set(nh[nh == 1].index) & set(nm[nm == 1].index))
    out = pd.DataFrame({"hsym": hu.set_index("DB Class Key").loc[keys, "Symbol"].values,
                        "msym": mo.set_index("DB Class Key").loc[keys, "Symbol"].values})
    out = out[~out.hsym.duplicated(keep=False) & ~out.msym.duplicated(keep=False)]
    return out.sort_values("hsym").reset_index(drop=True)


def pct_rank(tab, universe):
    """Percentile rank of each gene within each column, among universe genes with a value above zero in at least one
    column of the dataset (ties averaged). tab: genes x cell types, indexed by symbol."""
    t = tab[tab.index.isin(universe)]
    t = t[~t.index.duplicated()]
    t = t[t.max(axis=1) > 0]
    return t.rank(axis=0, pct=True)


def load_pb(name):
    """Donor x cell-type pseudobulk written by 01_pseudobulk.py or 02_hao.py: (counts, detected, groups, genes)."""
    d = PB / name
    counts = sp.load_npz(d / "counts.npz").tocsr()
    det = sp.load_npz(d / "detected.npz").tocsr()
    groups = pd.read_csv(d / "groups.tsv", sep="\t", dtype={"donor": str, "celltype": str})
    genes = pd.read_csv(d / "genes.tsv", sep="\t", dtype=str)
    assert counts.shape == det.shape == (len(groups), len(genes))
    return counts, det, groups, genes


def pb_summary(name, min_cells=10):
    """Per cell type: mean over donor groups with at least min_cells cells of each group's counts per million (NaN if no
    group qualifies), and, over all cells of the type, pooled counts per million and the fraction of cells with at least
    one count. Returns dict of genes x cell-type DataFrames and a cell-type table (qualifying donor groups, cells in
    them, all donors, all cells)."""
    counts, det, groups, genes = load_pb(name)
    lib = np.asarray(counts.sum(1)).ravel()
    sym = genes["symbol"].values
    mean_cpm, pooled, frac, info = {}, {}, {}, []
    for ct in sorted(groups.celltype.unique()):
        allg = np.where(groups.celltype.values == ct)[0]
        idx = allg[groups.n_cells.values[allg] >= min_cells]
        if len(idx):
            mean_cpm[ct] = np.asarray((sp.diags(1e6 / lib[idx]) @ counts[idx]).mean(0)).ravel()
        else:
            mean_cpm[ct] = np.full(len(sym), np.nan)
        pooled[ct] = np.asarray(counts[allg].sum(0)).ravel() / lib[allg].sum() * 1e6
        frac[ct] = np.asarray(det[allg].sum(0)).ravel() / groups.n_cells.values[allg].sum()
        info.append((ct, len(idx), int(groups.n_cells.values[idx].sum()), len(allg), int(groups.n_cells.values[allg].sum())))
    mk = lambda d: pd.DataFrame(d, index=sym)
    info = pd.DataFrame(info, columns=["celltype", "donor_groups", "cells", "all_donors", "all_cells"])
    return {"mean_cpm": mk(mean_cpm), "pooled_cpm": mk(pooled), "frac": mk(frac)}, info
