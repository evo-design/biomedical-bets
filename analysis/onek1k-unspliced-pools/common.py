"""Small shared helpers: ordinary least squares with t statistics, dummy coding, Benjamini-Hochberg, and a
vectorized per-gene regression."""
import numpy as np
import pandas as pd
from scipy import stats


def ols(y, X, names, se=False):
    """OLS of y on the columns in X (a list of 1-D arrays). Drops exactly collinear columns.
    Returns ({name: (beta, t, p[, se])}, r2, residual df)."""
    X = np.column_stack(X)
    _, R = np.linalg.qr(X)
    keep = np.abs(np.diag(R)) > 1e-8 * np.abs(np.diag(R)).max()
    X = X[:, keep]
    names = [nm for nm, kp in zip(names, keep) if kp]
    n = len(y)
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    res = y - X @ b
    df = n - X.shape[1]
    cov = (res @ res / df) * np.linalg.pinv(X.T @ X)
    s = np.sqrt(np.diag(cov))
    r2 = 1 - (res @ res) / ((y - y.mean()) @ (y - y.mean()))
    out = {}
    for i, nm in enumerate(names):
        t = b[i] / s[i]
        p = 2 * stats.t.sf(abs(t), df)
        out[nm] = (b[i], t, p, s[i]) if se else (b[i], t, p)
    return out, r2, df


def dummies(v, prefix):
    """Indicator columns for every level of v except the first (sorted)."""
    v = pd.Series(np.asarray(v)).astype(str)
    levs = sorted(v.unique())
    return [(v == lv).astype(float).values for lv in levs[1:]], [f"{prefix}_{lv}" for lv in levs[1:]]


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def gene_t(Y, X, col=1):
    """t statistic and p value of column `col` of X for every column of Y."""
    X = np.column_stack(X)
    n = X.shape[0]
    b = np.linalg.lstsq(X, Y, rcond=None)[0]
    res = Y - X @ b
    df = n - np.linalg.matrix_rank(X)
    s2 = (res ** 2).sum(0) / df
    v = np.linalg.pinv(X.T @ X)[col, col]
    t = b[col] / np.sqrt(s2 * v)
    return t, 2 * stats.t.sf(np.abs(t), df), df
