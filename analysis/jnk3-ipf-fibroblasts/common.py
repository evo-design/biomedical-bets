"""Shared helpers for analysis/jnk3-ipf-fibroblasts: paths, cell labels, donor pseudobulk, and group comparisons.

Single-cell values are pseudobulk counts per million (CPM): the gene's raw UMI counts summed over the cells of a
group, divided by the summed library sizes of those cells, times one million.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402,F401

SLUG = "jnk3-ipf-fibroblasts"
AN = REPO / "analysis" / SLUG
DL = DATA / SLUG / "dl"
RES = AN / "results"
INT = DATA / SLUG / "work"          # per-cell panel counts from the lung atlas (large, not committed)
RES.mkdir(parents=True, exist_ok=True)
INT.mkdir(parents=True, exist_ok=True)

CXG = DL / "cxg"
HLCA = CXG / "9f222629-9e39-47d0-b83f-e08d610c7479.h5ad"       # Human Lung Cell Atlas, full (core + extension)
TMS_10X = CXG / "0fb7916e-7a68-4a4c-a441-3ab3989f29a7.h5ad"    # Tabula Muris Senis lung, 10x 3'
TMS_SS2 = CXG / "05e6f6e3-0473-4b85-9f94-bcc5f1b5e04b.h5ad"    # Tabula Muris Senis lung, Smart-seq2
MOP_CGE = CXG / "9bb9596d-f23f-4558-912f-d4dc7d52721b.h5ad"    # mouse motor cortex CGE interneurons, 10x 3' v2

MAIN = ["Kaminski_2020", "Banovich_Kropski_2020"]                       # the two largest IPF studies in the atlas
INDEP = ["Misharin_Budinger_2018", "Sheppard_2020", "Schiller_2020"]    # the three other IPF studies
STUDY_LABEL = {"Kaminski_2020": "Kaminski", "Banovich_Kropski_2020": "Banovich and Kropski",
               "Misharin_Budinger_2018": "Misharin and Budinger", "Sheppard_2020": "Sheppard",
               "Schiller_2020": "Schiller"}
FIB = ["Alveolar fibroblasts", "Adventitial fibroblasts", "Peribronchial fibroblasts", "Myofibroblasts",
       "Subpleural fibroblasts"]
CIL_SC = ["FOXJ1", "CAPS", "TPPP3", "RSPH1", "SNTN", "C20orf85", "PIFO"]           # ciliated-cell genes
CIL_BULK = CIL_SC + ["DNAH5"]
PANEL = ["MAPK10", "MAPK8", "MAPK9", "COL1A1", "CTHRC1"] + CIL_SC
IPF_CONDITIONS = ["IPF", "End-stage lung fibrosis, unknown etiology"]
CTRL_CONDITIONS = ["Healthy", "Healthy (tumor adjacent)"]
MIN_CELLS = 10       # a donor contributes a cell-type value only with at least this many cells of that type
MIN_UMIS = 1000      # Tsukui et al. sorted mouse cells: minimum library size


def core_label(l4, l3, l2):
    """Core-study cell label: the atlas level-4 label, or level 3 or level 2 for cells annotated only that far
    (the atlas stores "None" at the finer levels), matching the transferred labels of extension studies."""
    for x in (l4, l3, l2):
        if str(x) not in ("None", "nan", ""):
            return str(x)
    return "Unlabeled"


def strip_label(x):
    """Atlas labels of extension studies carry a level prefix such as '4_'; drop it."""
    x = str(x)
    return x.split("_", 1)[1] if len(x) > 2 and x[0].isdigit() and x[1] == "_" else x


def pb(d, g):
    """Pseudobulk CPM of gene g over the cells in d."""
    return d["g_" + g].sum() / d.lib_size.sum() * 1e6


def compare(T, col, label):
    """IPF versus control donors: means, ratio of means, and a two-sided Mann-Whitney test."""
    x = T.loc[T.cond == "IPF", col].dropna()
    y = T.loc[T.cond == "Healthy", col].dropna()
    r = dict(set=label, metric=col, n_ipf=len(x), n_ctl=len(y))
    if len(x) >= 2 and len(y) >= 2:
        r.update(mean_ipf=x.mean(), mean_ctl=y.mean(),
                 ratio=x.mean() / y.mean() if y.mean() > 0 else np.nan,
                 mw_p=stats.mannwhitneyu(x, y, alternative="two-sided").pvalue)
    return r


def ols(y, X):
    """Least squares with an intercept; returns coefficients, standard errors, and two-sided p values (t test)."""
    X = np.column_stack([np.ones(len(y))] + [np.asarray(c, float) for c in X])
    y = np.asarray(y, float)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    dof = len(y) - X.shape[1]
    s2 = resid @ resid / dof
    se = np.sqrt(np.diag(s2 * np.linalg.inv(X.T @ X)))
    p = 2 * stats.t.sf(np.abs(beta / se), dof)
    return beta, se, p, dof
