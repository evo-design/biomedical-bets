"""Shared paths, gene lists and statistics for analysis/pisd-pten-window."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

SLUG = "pisd-pten-window"
DL = DATA / SLUG / "dl"
RES = HERE / "results"
FIG = HERE / "figures"
DEPMAP = PUBLIC / "data" / "depmap_24q4"       # gene effects, model table, copy number, RNA
DEPMAP_DL = DL / "depmap_24q4"                  # damaging mutations, uncorrected effects, screen covariates

TARGET = "PISD"
GENES = ["PISD", "PIK3CB", "PIK3CA", "PCYT2", "ETNK1"]   # PIK3CB: positive control; PCYT2, ETNK1: the other PE route
CN_LOSS = 0.2          # relative copy number below which PTEN counts as deleted
MIN_LINEAGE = 8        # lineages with fewer eligible models are dropped
STRONG = -0.5          # gene effect below which a model is called dependent
GENEWIDE_AVAIL = 0.95  # genes scored in more than 95% of eligible models enter the gene-wide comparison
GENEWIDE_MAX_MISSING = 5


def fisher_ci(r, n, k):
    """95% interval of a (partial) correlation r from n samples with k covariates (Fisher z)."""
    se = 1.0 / np.sqrt(n - 3 - k)
    z = np.arctanh(r)
    return float(np.tanh(z - 1.959964 * se)), float(np.tanh(z + 1.959964 * se))


def partial_spearman(x, y, cov=None):
    """Spearman correlation of x and y after removing covariates.

    x, y: 1-D arrays (NaN allowed). cov: 2-D array of covariates (no NaN) or None.
    Ranks are taken over the complete pairs, regressed on an intercept and the covariates, and the residuals are
    correlated (Pearson). Returns a dict with n, r, two-sided P (t with n - 2 - k df), 95% CI and k.
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    ok = ~(np.isnan(x) | np.isnan(y))
    n = int(ok.sum())
    rx = stats.rankdata(x[ok])
    ry = stats.rankdata(y[ok])
    if cov is None:
        M = np.ones((n, 1))
    else:
        C = np.asarray(cov, float)[ok]
        C = C[:, C.std(axis=0) > 0]
        M = np.column_stack([np.ones(n), C])
    k = int(np.linalg.matrix_rank(M)) - 1
    ex = rx - M @ np.linalg.lstsq(M, rx, rcond=None)[0]
    ey = ry - M @ np.linalg.lstsq(M, ry, rcond=None)[0]
    r = float(np.corrcoef(ex, ey)[0, 1])
    df = n - 2 - k
    t = r * np.sqrt(df / (1 - r * r))
    p = float(2 * stats.t.sf(abs(t), df))
    lo, hi = fisher_ci(r, n, k)
    return dict(n=n, r=r, p=p, lo=lo, hi=hi, k=k)


def symbols(cols):
    """'PISD (23761)' -> 'PISD'."""
    return [str(c).split(" (")[0] for c in cols]


def read_columns(path, genes):
    """Read the model index and the named gene columns of a DepMap models x genes CSV (index in the first column)."""
    hdr = list(pd.read_csv(path, nrows=0).columns)
    sym = symbols(hdr)
    pos = [0] + [i for i, s in enumerate(sym) if s in set(genes) and i > 0]
    found = {sym[i] for i in pos[1:]}
    if len(pos) - 1 != len(set(genes)):
        raise KeyError(f"{path.name}: duplicated symbols among {sorted(genes)}")
    if found != set(genes):
        raise KeyError(f"{path.name}: missing {sorted(set(genes) - found)}")
    t = pd.read_csv(path, usecols=pos, index_col=0)
    t.columns = symbols(t.columns)
    return t
