"""Shared helpers for analysis/ras-creatine-selection."""
import numpy as np
import pandas as pd
from scipy import stats

HOT_CODONS = {12, 13, 59, 61, 117, 146}


def codon(protein):
    """Codon number of a protein change written p.G12D or G12D; -1 if none."""
    import re
    m = re.match(r"(?:p\.)?[A-Z](\d+)", str(protein))
    return int(m.group(1)) if m else -1


def partial_rank(d, x, y, covs):
    """Rank-based partial correlation of x and y given covs (Pearson correlation of rank residuals; every variable,
    covariates included, is ranked). Returns n, number with x == 1, r, two-sided P (t test, df = n - 2 - k), and a
    Fisher-z 95% interval."""
    d = d[[x, y] + covs].dropna()
    R = d.rank()
    if covs:
        Z = np.column_stack([np.ones(len(R))] + [R[c].to_numpy(float) for c in covs])
        rx = R[x].to_numpy(float) - Z @ np.linalg.lstsq(Z, R[x].to_numpy(float), rcond=None)[0]
        ry = R[y].to_numpy(float) - Z @ np.linalg.lstsq(Z, R[y].to_numpy(float), rcond=None)[0]
    else:
        rx, ry = R[x].to_numpy(float) - R[x].mean(), R[y].to_numpy(float) - R[y].mean()
    r = float(np.corrcoef(rx, ry)[0, 1])
    df = len(d) - 2 - len(covs)
    p = float(2 * stats.t.sf(abs(r) * np.sqrt(df / (1 - r * r)), df))
    se = 1 / np.sqrt(len(d) - 3 - len(covs))
    lo, hi = np.tanh(np.arctanh(r) - 1.959964 * se), np.tanh(np.arctanh(r) + 1.959964 * se)
    return dict(n=int(len(d)), exposed=int(d[x].sum()), r=r, p=p, lo=float(lo), hi=float(hi))


def auc(d, x, y):
    """Mann-Whitney AUC of y for x == 1 against x == 0, two-sided P, group sizes and medians."""
    d = d[[x, y]].dropna()
    a, b = d.loc[d[x] == 1, y], d.loc[d[x] == 0, y]
    u = stats.mannwhitneyu(a, b, alternative="two-sided")
    return dict(auc=float(u.statistic / (len(a) * len(b))), p=float(u.pvalue), n1=int(len(a)), n0=int(len(b)),
                med1=float(a.median()), med0=float(b.median()))
