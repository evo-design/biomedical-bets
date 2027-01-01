"""Python implementation of Compton et al.'s pglsSEyPagel (maximum likelihood), written from their R function pglsPagel.R.

V0 = lambda * (s2e * C + S) off the diagonal, with diagonal s2e * diag(C) + se^2; sigma^2 profiled (ML). s2e in (0, 1000)
and lambda in (0, 1) by bounded Brent searches (tolerance as R's optimize), nested as in the R code. C is the
phylogenetic covariance of the tips and se the per-species standard error (the table's SE_simple). As in nlme::gls with
method = "ML", the likelihood uses RSS/n, but the coefficient standard errors use RSS/(n - p) and t tests on n - p
degrees of freedom.
"""
import numpy as np
from Bio import Phylo
from scipy import optimize, stats


def tree_vcv(newick_path, tips):
    """Shared branch length from the root for every pair of tips, in the order given."""
    tree = Phylo.read(newick_path, "newick")
    tipset = set(tips)
    paths = {t.name: [tree.root] + tree.get_path(t) for t in tree.get_terminals() if t.name in tipset}
    missing = tipset - set(paths)
    if missing:
        raise ValueError(f"tips not in tree: {sorted(missing)[:5]}")
    n = len(tips)
    C = np.zeros((n, n))

    def bl(c):
        return c.branch_length or 0.0

    for i, a in enumerate(tips):
        pa = paths[a]
        C[i, i] = sum(bl(c) for c in pa[1:])
        for j in range(i + 1, n):
            pb = paths[tips[j]]
            k = 0
            while k < min(len(pa), len(pb)) and pa[k] is pb[k]:
                k += 1
            C[i, j] = C[j, i] = sum(bl(c) for c in pa[1:k])
    return C


def _fit_fixed(X, y, C, se2, s2e, lam):
    V = s2e * C + np.diag(se2)
    d = np.diag(V).copy()
    V0 = lam * V
    np.fill_diagonal(V0, d)
    L = np.linalg.cholesky(V0)
    Xw = np.linalg.solve(L, X)
    yw = np.linalg.solve(L, y)
    beta, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
    r = yw - Xw @ beta
    n, p = X.shape
    s2 = r @ r / n
    logdet = 2 * np.log(np.diag(L)).sum()
    ll = -0.5 * n * np.log(2 * np.pi * s2) - 0.5 * logdet - 0.5 * n
    se_b = np.sqrt(np.diag(np.linalg.inv(Xw.T @ Xw)) * (r @ r) / (n - p))   # nlme gls varBeta, also for ML fits
    return ll, beta, se_b


def pgls_se_pagel(X, y, C, se, tol=1.220703e-4):
    se2 = np.asarray(se) ** 2

    def best_s2e(lam):
        res = optimize.minimize_scalar(lambda s: -_fit_fixed(X, y, C, se2, s, lam)[0], bounds=(0, 1000),
                                       method="bounded", options={"xatol": tol})
        return res.x, -res.fun

    rl = optimize.minimize_scalar(lambda lam: -best_s2e(lam)[1], bounds=(0, 1), method="bounded", options={"xatol": tol})
    lam = rl.x
    s2e, _ = best_s2e(lam)
    ll, beta, se_b = _fit_fixed(X, y, C, se2, s2e, lam)
    n, p = X.shape
    pv = 2 * stats.t.sf(np.abs(beta / se_b), n - p)
    return dict(beta=beta, se=se_b, p=pv, lam=lam, s2e=s2e, ll=ll, n=n)
