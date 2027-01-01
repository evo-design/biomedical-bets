"""Shared helpers: paths, per-sample log2(CPM+1) with an expression filter, ordinary least squares t statistics,
Benjamini-Hochberg FDR, and loaders for the pseudobulk tables written by 00_pb_h5ad.py, 00_pb_allen.py and 01_xim_pb.py.

Model used everywhere (one row per donor or animal and cell class, at least 20 cells):
    log2(CPM + 1) ~ age (or old/aged) + covariates, genes kept if CPM >= 1 in at least half of the samples.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = HERE.name
D = DATA / SLUG
RES = HERE / "results"

# discovery cohorts (CELLxGENE dataset ids) and the names used on the page
DISC = {"37a17b78-4864-4a42-b67b-31c00962795a": "PsychAD-A",
        "5c97eeeb-7e52-44b3-b010-b832b1f5424c": "PsychAD-B",
        "6f7fd0f1-a2ed-4ff1-80d3-33dde731cbc3": "SEA-AD",
        "d3cb449b-c2b1-4b50-a7f1-21203535fe61": "PD atlas"}
# held-out human datasets (none shares donors with the discovery cohorts)
HELDOUT = {"c05e6940-729c-47bd-a2a6-6ce3730c4919": "white matter",
           "c893ddc3-f25b-45e2-8c9e-155918b4261c": "striatum",
           "a2c833f7-b7f1-4f4d-ad31-cae478b601b7": "hypothalamus",
           "1a38e762-2465-418f-b81c-6a4bce261c34": "cortex (20-54 y)",
           "cff99df2-4904-44f7-9173-ff837f95606e": "cortex (52-87 y)",
           "74014ef8-d2d0-4cbc-8ba2-037f30753ffd": "hippocampus"}
TMS = "98e5ea9f-16d6-47ec-a529-686e76515e39"   # Tabula Muris Senis, brain, Smart-seq2


def bh(p):
    p = np.asarray(p, float)
    n = np.sum(~np.isnan(p))
    o = np.argsort(np.where(np.isnan(p), np.inf, p))
    q = np.full(len(p), np.nan)
    r = p[o][:n] * n / np.arange(1, n + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    q[o[:n]] = np.minimum(r, 1)
    return q


def ols_t(Y, X, j):
    """OLS of every column of Y on X; returns beta, se, t, two-sided p and residual df for column j of X."""
    XtX = np.linalg.pinv(X.T @ X)
    B = XtX @ X.T @ Y
    R = Y - X @ B
    df = X.shape[0] - np.linalg.matrix_rank(X)
    se = np.sqrt((R ** 2).sum(0) / df * XtX[j, j])
    t = B[j] / se
    return B[j], se, t, 2 * stats.t.sf(np.abs(t), df), df


def logcpm(C):
    """log2(CPM+1) of genes with CPM >= 1 in at least half of the samples (rows)."""
    cpm = C / np.maximum(C.sum(1, keepdims=True), 1) * 1e6
    gk = (cpm >= 1).mean(0) >= 0.5
    return gk, np.log2(cpm[:, gk] + 1)


def load_pb(folder, ds):
    g = pd.read_csv(folder / f"{ds}.genes.tsv", header=None)[0].astype(str).str.split(".").str[0].values
    return g, np.load(folder / f"{ds}.counts.npy"), pd.read_csv(folder / f"{ds}.meta.tsv", sep="\t")


def orthologs():
    """Human genes (HGNC symbol, Ensembl id) with their one-to-one mouse ortholog (Ensembl 116 BioMart)."""
    h = pd.read_csv(D / "ref/hgnc_complete_set.txt.gz", sep="\t", dtype=str,
                    usecols=["symbol", "ensembl_gene_id"]).dropna(subset=["ensembl_gene_id"])
    mm = pd.read_csv(D / "ref/human_mouse_orthologs_ens116.tsv", sep="\t", dtype=str)
    mm.columns = ["ensg", "hsym", "mmg", "mmsym", "mtype", "mid"]
    mm11 = mm[mm.mtype == "ortholog_one2one"][["ensg", "hsym", "mmsym"]].drop_duplicates()
    T = h.rename(columns={"ensembl_gene_id": "ensg", "symbol": "hgnc_symbol"}).merge(mm11, on="ensg", how="left")
    return T


def binom_greater(k, n):
    return float(stats.binomtest(int(k), int(n), 0.5, alternative="greater").pvalue)
