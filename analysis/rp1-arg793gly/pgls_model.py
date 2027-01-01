"""The lifespan model shared by 05_pgls.py (55-species panel) and 05b_pgls_genomes.py (all aligned genomes).

Trait LR = residual of log10(maximum longevity) on log10(adult weight, else body mass), OLS over all AnAge (build 15)
mammals with both values above zero. Tree: the UCSC 447-way species tree pruned to the tips in use; species placed on
the same tip form a polytomy that splits the tip's terminal branch in half. Model: Brownian-motion GLS of
LR ~ 1 + I(glycine at 793), two-sided t-test on the glycine coefficient, df = n - 2.
"""
import zipfile

import numpy as np
import pandas as pd
from Bio import Phylo
from Bio.Phylo.BaseTree import Clade
from scipy import stats

from common import DL, PUBLIC


def anage_mammals():
    """AnAge mammals indexed by 'Genus_species' (columns ml, wt) and the allometric fit (slope, intercept, n)."""
    with zipfile.ZipFile(PUBLIC / "raw" / "anage_species_dataset.zip") as z:
        an = pd.read_csv(z.open("anage_data.txt"), sep="\t", dtype=str)
    an = an[an.Class == "Mammalia"].copy()
    an["sp"] = an.Genus + "_" + an.Species
    assert an.sp.is_unique
    an["ml"] = pd.to_numeric(an["Maximum longevity (yrs)"], errors="coerce")
    an["wt"] = pd.to_numeric(an["Adult weight (g)"], errors="coerce").fillna(pd.to_numeric(an["Body mass (g)"], errors="coerce"))
    fit = an.dropna(subset=["ml", "wt"])
    fit = fit[(fit.ml > 0) & (fit.wt > 0)]
    slope, icpt = np.polyfit(np.log10(fit.wt), np.log10(fit.ml), 1)
    return an.set_index("sp"), float(slope), float(icpt), int(len(fit))


def longevity_residual(an, slope, icpt, name):
    """LR of AnAge entry `name`, or None when the entry is missing or lacks longevity or weight."""
    if name in an.index and an.loc[name, "ml"] == an.loc[name, "ml"] and an.loc[name, "wt"] == an.loc[name, "wt"]:
        return float(np.log10(an.loc[name, "ml"]) - (slope * np.log10(an.loc[name, "wt"]) + icpt))
    return None


class BMTree:
    """447-way tree pruned to `placement` (species -> tree tip), one leaf per species, with BM covariances."""

    def __init__(self, placement):
        tree = Phylo.read(DL / "ucsc" / "hg38.447way.scientificNames.nh.txt", "newick")
        tips = {t.name for t in tree.get_terminals()}
        missing = sorted(set(placement.values()) - tips)
        assert not missing, missing
        used = set(placement.values())
        for t in list(tree.get_terminals()):
            if t.name not in used:
                tree.prune(t)
        by_tip = {}
        for s, tip in placement.items():
            by_tip.setdefault(tip, []).append(s)
        for tip in sorted(by_tip):
            names = by_tip[tip]
            clade = next(c for c in tree.get_terminals() if c.name == tip)
            if len(names) == 1:
                clade.name = names[0]
            else:
                L = clade.branch_length or 0.0
                clade.name, clade.branch_length = None, L / 2
                clade.clades = [Clade(branch_length=L / 2, name=s) for s in names]
        depth, stack = {}, [(tree.root, 0.0)]
        while stack:
            c, d = stack.pop()
            depth[id(c)] = d
            for ch in c.clades:
                stack.append((ch, d + (ch.branch_length or 0.0)))
        term = {t.name: t for t in tree.get_terminals()}
        assert set(term) == set(placement)
        self.tree, self.depth = tree, depth
        self.path = {s: [tree.root] + tree.get_path(term[s]) for s in placement}

    def cov(self, names):
        """Shared root-to-ancestor path length for every pair (Brownian-motion covariance up to a scale)."""
        n = len(names)
        V = np.zeros((n, n))
        for i in range(n):
            for j in range(i, n):
                a, b = self.path[names[i]], self.path[names[j]]
                k = 0
                while k < min(len(a), len(b)) and a[k] is b[k]:
                    k += 1
                V[i, j] = V[j, i] = self.depth[id(a[k - 1])]
        return V


def gls(bm, sub, label):
    """BM GLS of sub.LR on I(sub.res793 == 'G') over the species in sub.species."""
    names = list(sub.species)
    y = sub.LR.values.astype(float)
    g = (sub.res793 == "G").values.astype(float)
    X = np.column_stack([np.ones(len(y)), g])
    Ci = np.linalg.inv(bm.cov(names))
    cov = np.linalg.inv(X.T @ Ci @ X)
    beta = cov @ X.T @ Ci @ y
    r = y - X @ beta
    s2 = float(r @ Ci @ r) / (len(y) - 2)
    se = np.sqrt(np.diag(cov) * s2)
    t = beta[1] / se[1]
    p = 2 * stats.t.sf(abs(t), len(y) - 2)
    return dict(model=label, n=len(y), carriers=int(g.sum()), beta=float(beta[1]), se=float(se[1]), t=float(t), p=float(p))
