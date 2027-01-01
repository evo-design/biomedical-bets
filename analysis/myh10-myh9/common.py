"""Shared helpers for analysis/myh10-myh9 (paths, loaders, regression utilities)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

EX = DATA / "myh10-myh9" / "extract"
DL = DATA / "myh10-myh9" / "dl"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
EXCLUDED_LINEAGES = ["Normal", "Fibroblast", "B lymphoblast"]   # non-cancer models, left out of every DepMap sample
ARM_RETAINED = 0.8                                              # median 17p relative copy number for "retained"
HEME = {"Myeloid", "Lymphoid"}


def models():
    return pd.read_csv(EX / "models.tsv", sep="\t", index_col=0, low_memory=False)


def gene_effect(columns=None):
    return pd.read_parquet(EX / "gene_effect.parquet", columns=columns)


def expression(columns=None):
    return pd.read_parquet(EX / "expression.parquet", columns=columns)


def z(s):
    return (s - s.mean()) / s.std()


def ols_hc3(y, X, names):
    """OLS with HC3 standard errors. X must already contain the intercept or a full set of dummies."""
    y = np.asarray(y, float)
    X = np.asarray(X, float)
    ok = np.isfinite(y) & np.isfinite(X).all(1)
    y, X = y[ok], X[ok]
    n = X.shape[0]
    XtX_inv = np.linalg.pinv(X.T @ X)
    b = XtX_inv @ X.T @ y
    e = y - X @ b
    h = np.einsum("ij,jk,ik->i", X, XtX_inv, X)
    w = (e / (1 - np.clip(h, None, 1 - 1e-9))) ** 2
    V = XtX_inv @ (X.T * w) @ X @ XtX_inv
    se = np.sqrt(np.diag(V))
    df = n - np.linalg.matrix_rank(X)
    tq = stats.t.ppf(0.975, df)
    p = 2 * stats.t.sf(np.abs(b / se), df)
    out = pd.DataFrame({"coef": b, "se": se, "lo": b - tq * se, "hi": b + tq * se, "p": p}, index=names)
    out.attrs["n"] = int(n)
    return out


def resid(Mx, Z):
    """Residualise the columns of Mx (n x p) on Z (n x q) by least squares; returns residuals and rank of Z.
    The basis comes from the SVD of Z, so all-zero or collinear columns (for example lineage indicators absent from a
    subset of lines) do not add spurious directions to the projection."""
    U, s, _ = np.linalg.svd(np.asarray(Z, float), full_matrices=False)
    Q = U[:, s > s.max() * 1e-10]
    return Mx - Q @ (Q.T @ Mx), Q.shape[1]


def partial_r(x, y, Z):
    """Partial correlation of x and y given Z (rows with any non-finite value dropped).
    Returns r, n, two-sided P, and a 95% interval from Fisher's z with n - rank(Z) - 1 residual degrees of freedom."""
    x, y, Z = np.asarray(x, float), np.asarray(y, float), np.asarray(Z, float)
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(Z).all(1)
    rx, _ = resid(x[ok][:, None], Z[ok])
    ry, _ = resid(y[ok][:, None], Z[ok])
    rx, ry = rx[:, 0], ry[:, 0]
    r = float(rx @ ry / np.sqrt((rx @ rx) * (ry @ ry)))
    n = int(ok.sum())
    q = np.linalg.matrix_rank(Z[ok])
    df = n - q - 1
    tt = r * np.sqrt(df / (1 - r * r))
    p = float(2 * stats.t.sf(abs(tt), df))
    se = 1 / np.sqrt(max(n - q - 2, 1))
    lo, hi = np.tanh(np.arctanh(r) - 1.959964 * se), np.tanh(np.arctanh(r) + 1.959964 * se)
    return {"r": r, "n": n, "p": p, "lo": float(lo), "hi": float(hi)}


def lineage_dummies(lin, min_n=1, drop_first=False, other="Other"):
    vc = lin.value_counts()
    l2 = lin.where(lin.map(vc) >= min_n, other)
    d = pd.get_dummies(l2, dtype=float)
    d = d[sorted(d.columns)]
    return d.iloc[:, 1:] if drop_first else d


def one_per_patient(M, ids):
    """Keep one model per patient (lowest ModelID); models without a patient ID count as their own patient."""
    m = M.loc[[i for i in ids if i in M.index]].copy()
    m["pid"] = m["PatientID"].fillna(pd.Series(m.index, index=m.index))
    return list(m.sort_index().drop_duplicates("pid").index)


def protein_fit(df, ycol, covs=("protein", "cnMYH9", "arm", "prolif"), lincol="lineage", min_lin=3):
    """HC3 OLS of z(ycol) on z-scored covariates (first one reported) and lineage indicators.
    Sample: rows complete for the covariates, outcome and lineage; one model per patient (lowest ModelID);
    lineages with at least min_lin models."""
    covs = list(covs)
    t = df.dropna(subset=covs + [ycol, lincol]).sort_index().drop_duplicates("PatientID")
    t = t[t.groupby(lincol).PatientID.transform("size") >= min_lin].copy()
    X = pd.concat([z(t[covs]), pd.get_dummies(t[lincol], dtype=float)], axis=1)
    fit = ols_hc3(z(t[ycol]).values, X.values, list(X.columns))
    row = {k: float(v) for k, v in fit.loc[covs[0]].items()}
    row["n"] = fit.attrs["n"]
    return row, t


def spearman_ci(rho, n):
    """95% interval for a Spearman correlation (Fisher z with the Bonett-Wright variance (1 + rho^2/2)/(n - 3))."""
    se = np.sqrt((1 + rho * rho / 2) / (n - 3))
    return float(np.tanh(np.arctanh(rho) - 1.959964 * se)), float(np.tanh(np.arctanh(rho) + 1.959964 * se))
