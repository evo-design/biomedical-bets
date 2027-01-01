"""Shared paths and model code for analysis/mhc-cancer-outliers.

The model follows Vincze et al. 2025 (Table S3; authors' R code, mod5): nlme gls(logit(CMR) ~ log(MHC + 1)) with a
Pagel's lambda correlation on the authors' consensus tree, variance proportional to 1/log(RDI) (varFixed), and lambda
estimated by REML (the nlme default). This is a Python re-implementation that reproduces the published table.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "mhc-cancer-outliers"
DL = DATA / SLUG
RES = HERE / "results"
VZ = DL / "vincze"
TOGA = DL / "toga"
NMR_GFF = DL / "nmr" / "GCF_053883595.1_H.glaber_assembly_v1.0_genomic.gff.gz"
NMR, MARA = "Heterocephalus_glaber", "Dolichotis_patagonum"
OUTL = [NMR, MARA]


def read_nexus_tree(path):
    txt = Path(path).read_text()
    trans = {}
    mt = re.search(r"TRANSLATE(.*?);", txt, re.S | re.I)
    if mt:
        for line in mt.group(1).split(","):
            parts = line.strip().split()
            if len(parts) >= 2:
                trans[parts[0]] = parts[1]
    m = re.search(r"TREE\s+\*?\s*[^=]+=\s*(\[[^\]]*\])?\s*(\(.*?;)", txt, re.S | re.I)
    if not m:
        raise ValueError("no tree found")
    return m.group(2), trans


def parse_newick(s):
    """Return tip -> root-to-tip path as a list of [edge_id, length] (edges shared by reference)."""
    s = s.strip().rstrip(";")
    pos = 0
    counter = [0]
    tips = {}

    def node(path):
        nonlocal pos
        if s[pos] == "(":
            pos += 1
            while True:
                subtree(path)
                if s[pos] == ",":
                    pos += 1
                elif s[pos] == ")":
                    pos += 1
                    break
                else:
                    raise ValueError(f"unexpected {s[pos]} at {pos}")
            lab = re.match(r"[^:,();\[]*", s[pos:]).group(0)
            pos += len(lab)
            return None
        lab = re.match(r"[^:,();\[]+", s[pos:]).group(0)
        pos += len(lab)
        return lab.strip().strip("'")

    def subtree(path):
        nonlocal pos
        eid = counter[0]
        counter[0] += 1
        mine = path + [[eid, 0.0]]
        lab = node(mine)
        if pos < len(s) and s[pos] == "[":
            pos = s.index("]", pos) + 1
        bl = 0.0
        if pos < len(s) and s[pos] == ":":
            pos += 1
            num = re.match(r"[-+0-9.eE]+", s[pos:]).group(0)
            pos += len(num)
            bl = float(num)
        if pos < len(s) and s[pos] == "[":
            pos = s.index("]", pos) + 1
        mine[-1][1] = bl
        if lab is not None:
            tips[lab] = mine

    node([])
    return tips


def load_tree():
    nwk, trans = read_nexus_tree(VZ / "phylogeny.tre")
    tips = parse_newick(nwk)
    return {trans.get(k, k): v for k, v in tips.items()}


def vcv(tips, names):
    paths = [{e[0]: e[1] for e in tips[n]} for n in names]
    k = len(names)
    V = np.zeros((k, k))
    for i in range(k):
        for j in range(i, k):
            shared = paths[i].keys() & paths[j].keys()
            V[i, j] = V[j, i] = sum(paths[i][e] for e in shared)
    return V


def gls_fit(y, X, C0, w, lam, method="REML"):
    C = C0 * lam
    np.fill_diagonal(C, 1.0)
    S = np.sqrt(w)
    L = np.linalg.cholesky(C * np.outer(S, S))
    Xs = np.linalg.solve(L, X)
    ys = np.linalg.solve(L, y)
    XtX = Xs.T @ Xs
    beta = np.linalg.solve(XtX, Xs.T @ ys)
    r = ys - Xs @ beta
    rss = float(r @ r)
    n, p = X.shape
    logdetV = 2 * np.sum(np.log(np.diag(L)))
    if method == "ML":
        s2 = rss / n
        ll = -0.5 * (n * np.log(2 * np.pi * s2) + logdetV + n)
    else:
        s2 = rss / (n - p)
        ll = -0.5 * ((n - p) * np.log(2 * np.pi * s2) + logdetV + np.linalg.slogdet(XtX)[1] + (n - p))
    cov = (rss / (n - p) if method == "REML" else rss / n) * np.linalg.inv(XtX)
    return ll, beta, cov


def fit(df, ycol, xcols, tips, method="REML", lam_fixed=None):
    """PGLS as in the authors' code; returns lambda, coefficients, SE, two-sided t-test P, n."""
    names = list(df["Species"])
    V = vcv(tips, names)
    dg = np.sqrt(np.diag(V))
    C0 = V / np.outer(dg, dg)
    y = df[ycol].values.astype(float)
    X = np.column_stack([np.ones(len(df))] + [df[c].values.astype(float) for c in xcols])
    w = 1.0 / np.log(df["RDI"].values.astype(float))
    if lam_fixed is None:
        res = optimize.minimize_scalar(lambda l: -gls_fit(y, X, C0, w, l, method)[0], bounds=(0.0, 1.0),
                                       method="bounded", options={"xatol": 1e-6})
        lam = float(res.x)
    else:
        lam = lam_fixed
    _, beta, cov = gls_fit(y, X, C0, w, lam, method)
    se = np.sqrt(np.diag(cov))
    n, p = X.shape
    pval = 2 * stats.t.sf(np.abs(beta / se), n - p)
    return dict(lam=lam, beta=beta, se=se, p=pval, n=n)


def load_source():
    d = pd.read_csv(VZ / "SourceData_FINAL.csv")
    d.columns = [c.strip() for c in d.columns]
    d["Species"] = d["Species"].str.replace(" ", "_")
    d["MHC"] = d["MHC I gene family size"]
    d["lmhc"] = np.log(d["MHC"] + 1)
    return d


def logit(p):
    return np.log(p / (1 - p))
