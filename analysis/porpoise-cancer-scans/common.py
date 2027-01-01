"""Shared paths and model code for analysis/porpoise-cancer-scans.

The scan follows a common design for comparative cancer genomics: for each human gene, a phylogenetic generalized
least-squares (PGLS) regression of neoplasia prevalence on the gene's TOGA status across species, with body mass,
maximum longevity, and assembly contig N50 as covariates.
"""
import io
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Phylo
from scipy import stats
from scipy.optimize import minimize_scalar

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "porpoise-cancer-scans"
DL = DATA / SLUG
WORK = DL / "work"
RES = HERE / "results"
CMP = DL / "compton"
TOGA = DL / "toga"
HGNC = DL / "ref" / "hgnc_complete_set.txt"
PORP, NMR, FERRET = "Phocoena_phocoena", "Heterocephalus_glaber", "Mustela_putorius"
# Compton names that differ from TOGA species names (same species)
SYN = {"Aonyx_cinerea": "Aonyx_cinereus", "Equus_quagga": "Equus_burchellii",
       "Macropus_eugenii": "Notamacropus_eugenii", "Macropus_rufus": "Osphranter_rufus"}
# domestic and laboratory forms in the 65-species set (used only in the count-model check)
DOMESTIC = ["Rattus_norvegicus", "Oryctolagus_cuniculus", "Capra_hircus", "Mustela_putorius", "Ovis_aries",
            "Mus_musculus", "Chinchilla_lanigera", "Lama_glama", "Atelerix_albiventris", "Octodon_degus", "Sus_scrofa"]


def read_tree():
    txt = (CMP / "min20Fixed516.nwk").read_text().strip()
    return Phylo.read(io.StringIO(re.sub(r"\[[^\]]*\]", "", txt)), "newick")


def overview():
    ov = pd.read_csv(TOGA / "overview.table.tsv", sep="\t")
    ov["asm"] = ov["Assembly name"].str.strip()
    ov["cN50"] = pd.to_numeric(ov["contig N50 (bp)"], errors="coerce")
    return ov


def compton():
    c = pd.read_csv(CMP / "species-cancer-prevalence-data.csv")
    c["sp"] = c.Species.str.strip().str.replace(" ", "_")
    return c


# ---------------------------------------------------------------- phylogenetic covariance and PGLS
class TreeCov:
    """Brownian-motion covariance (shared root-to-MRCA depth) for any subset of tips."""

    def __init__(self, tree):
        self.paths = {}
        stack = [(tree.root, 0.0, [id(tree.root)], [0.0])]
        while stack:
            cl, dep, ids, deps = stack.pop()
            for ch in cl.clades:
                nd = dep + (ch.branch_length or 0.0)
                if ch.is_terminal():
                    self.paths[ch.name] = (ids + [id(ch)], deps + [nd])
                else:
                    stack.append((ch, nd, ids + [id(ch)], deps + [nd]))
        self.tips = set(self.paths)

    def __call__(self, sps):
        m = len(sps)
        C = np.zeros((m, m))
        for i in range(m):
            pi, di = self.paths[sps[i]]
            C[i, i] = di[-1]
            for j in range(i + 1, m):
                pj = self.paths[sps[j]][0]
                k = 0
                while k < len(pi) and k < len(pj) and pi[k] == pj[k]:
                    k += 1
                C[i, j] = C[j, i] = di[k - 1]
        return C


def vmat(C, lam, w):
    """Pagel's lambda transform with per-species weights w (variance proportional to 1/w)."""
    V = C * lam
    np.fill_diagonal(V, np.diag(C))
    s = 1 / np.sqrt(w)
    return V * np.outer(s, s)


def loglik(y, X, V):
    L = np.linalg.cholesky(V)
    ys = np.linalg.solve(L, y)
    Xs = np.linalg.solve(L, X)
    b = np.linalg.lstsq(Xs, ys, rcond=None)[0]
    r = ys - Xs @ b
    n = len(y)
    return -0.5 * (n * np.log(2 * np.pi * (r @ r) / n) + 2 * np.log(np.diag(L)).sum() + n), b, r


def fit_lambda(y, X, C, w):
    """Maximum-likelihood Pagel's lambda on [0, 1]: grid of 51 values, then a bounded refinement."""
    f = lambda lam: -loglik(y, X, vmat(C, lam, w))[0]
    grid = np.linspace(0, 1, 51)
    vals = [f(g) for g in grid]
    g0 = grid[int(np.argmin(vals))]
    r = minimize_scalar(f, bounds=(max(0, g0 - 0.02), min(1, g0 + 0.02)), method="bounded")
    return float(r.x if r.fun < min(vals) else g0)


def pgls_term(y, X, C, w, j):
    """PGLS with ML lambda; returns (beta_j, p_j, lambda, n)."""
    lam = fit_lambda(y, X, C, w)
    V = vmat(C, lam, w)
    L = np.linalg.cholesky(V)
    ys = np.linalg.solve(L, y)
    Xs = np.linalg.solve(L, X)
    b, *_ = np.linalg.lstsq(Xs, ys, rcond=None)
    r = ys - Xs @ b
    df = len(y) - X.shape[1]
    s2 = (r @ r) / df
    cov = s2 * np.linalg.inv(Xs.T @ Xs)
    t = b[j] / np.sqrt(cov[j, j])
    return float(b[j]), float(2 * stats.t.sf(abs(t), df)), lam, len(y)


def bh(p):
    p = np.asarray(p, float)
    m = len(p)
    o = np.argsort(p)
    q = p[o] * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(m)
    out[o] = np.minimum(q, 1)
    return out


def elogit(k, n):
    """Empirical logit with a 0.5 continuity correction."""
    return np.log((k + 0.5) / (n - k + 0.5))
