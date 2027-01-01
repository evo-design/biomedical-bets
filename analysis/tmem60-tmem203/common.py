"""Shared helpers for analysis/tmem60-tmem203: input paths, DepMap loaders and co-essentiality statistics."""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

SLUG = "tmem60-tmem203"
DL = DATA / SLUG / "dl"
DEP = PUBLIC / "data" / "depmap_24q4"
HGNC = PUBLIC / "data" / "hgnc" / "hgnc_complete_set.tsv"
RES = HERE / "results"

FOCAL = "TMEM60"
PARTNERS = ["TMEM203", "JKAMP"]


def strip_cols(cols):
    """'PTEN (5728)' -> 'PTEN'."""
    return [re.sub(r" \(.*\)$", "", str(c)) for c in cols]


def read_depmap_matrix(path, usecols=None):
    """DepMap wide CSV (first column = ModelID) with gene columns renamed to bare symbols."""
    df = pd.read_csv(path, index_col=0, usecols=usecols)
    df.index = df.index.astype(str)
    df.index.name = "ModelID"
    df.columns = strip_cols(df.columns)
    df = df.loc[:, ~df.columns.duplicated()]
    return df.astype(float)


def complete_matrix(ge, max_missing=0.05):
    """Genes with at most 5% missing lines, missing values replaced by the gene's mean (genes x lines array)."""
    miss = ge.isna().mean(axis=0)
    keep = sorted(miss[miss <= max_missing].index)
    X = ge[keep]
    X = X.fillna(X.mean(axis=0))
    return np.array(keep, dtype=object), X.values.T.astype(np.float64)


def gls_whiten(M):
    """Generalised-least-squares whitening of a genes x lines matrix (Wainberg et al. 2021).

    Sigma is the covariance of the cell lines across genes; with C = chol(pinv(Sigma)), each gene profile x becomes
    x C, and the whitened intercept 1'C is regressed out of every profile."""
    Sigma = np.cov(M.T)
    C = np.linalg.cholesky(np.linalg.pinv(Sigma))
    W = M @ C
    wi = C.sum(axis=0)
    wi = wi / np.linalg.norm(wi)
    return W - np.outer(W @ wi, wi)


def unit_rows(M):
    A = M - M.mean(axis=1, keepdims=True)
    return A / np.linalg.norm(A, axis=1, keepdims=True)


def row_table(A, genes, focal):
    """Pearson r of the focal gene with every other gene (rows of unit-norm A), the z score of each r within the
    focal gene's row (mean and population SD over the other genes) and the rank (1 = most similar)."""
    i = int(np.where(genes == focal)[0][0])
    r = A @ A[i]
    r[i] = np.nan
    z = (r - np.nanmean(r)) / np.nanstd(r)
    t = pd.DataFrame({"gene": genes, "r": r, "z": z}).drop(index=i)
    t = t.sort_values(["z", "gene"], ascending=[False, True]).reset_index(drop=True)
    t["rank"] = np.arange(1, len(t) + 1)
    return t


def z_in_every_row(A, j):
    """For every gene s, the z score of gene j within s's row (mean and population SD over the genes other than s),
    computed from the lines x lines Gram matrix so that the full gene x gene matrix is never formed."""
    n = A.shape[0]
    colsum = A.sum(axis=0)
    G = A.T @ A
    r_j = A @ A[j]
    mean = (A @ colsum - 1.0) / (n - 1)
    ex2 = (np.einsum("ij,jk,ik->i", A, G, A) - 1.0) / (n - 1)
    sd = np.sqrt(ex2 - mean ** 2)
    return (r_j - mean) / sd


def pairwise_corr(Mx, x, minn=50):
    """Pearson r of vector x with every row of Mx over the columns where both are observed (NaN when fewer than minn)."""
    msk = ~np.isnan(Mx) & ~np.isnan(x)[None, :]
    n = msk.sum(1)
    A_ = np.where(msk, Mx, 0.0)
    B_ = np.where(msk, x[None, :], 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        ma = A_.sum(1) / n
        mb = B_.sum(1) / n
        Ac = np.where(msk, Mx - ma[:, None], 0.0)
        Bc = np.where(msk, x[None, :] - mb[:, None], 0.0)
        r = (Ac * Bc).sum(1) / np.sqrt((Ac ** 2).sum(1) * (Bc ** 2).sum(1))
    r[n < minn] = np.nan
    return r


def zrow_from_r(r, names, focal):
    """Row table (r, z, rank) from a vector of correlations of the focal gene with every gene in names."""
    t = pd.DataFrame({"gene": names, "r": r})
    t = t[(t.gene != focal) & t.r.notna()].copy()
    t["z"] = (t.r - t.r.mean()) / t.r.std(ddof=0)
    t = t.sort_values(["z", "gene"], ascending=[False, True]).reset_index(drop=True)
    t["rank"] = np.arange(1, len(t) + 1)
    return t


def spearman_row(mat, focal, min_frac=0.9):
    """Spearman correlation of the focal column with every other column of a lines x genes table (genes observed in
    at least 90% of the lines where the focal gene is observed; ranks taken over the lines where both genes are
    observed), sorted, with ranks."""
    m = mat.loc[mat[focal].notna()]
    m = m.loc[:, m.notna().mean() >= min_frac]
    rk = m.rank()
    c = rk.drop(columns=[focal]).corrwith(rk[focal])
    # for genes with missing values, rank both genes again on the lines where both are observed (exact Spearman)
    for g in [g for g in m.columns if g != focal and m[g].isna().any()]:
        d = m[[focal, g]].dropna()
        c[g] = d[focal].rank().corr(d[g].rank())
    c = c.dropna()
    t = pd.DataFrame({"gene": c.index, "rho": c.values})
    t = t.sort_values(["rho", "gene"], ascending=[False, True]).reset_index(drop=True)
    t["rank"] = np.arange(1, len(t) + 1)
    return t, len(m)
