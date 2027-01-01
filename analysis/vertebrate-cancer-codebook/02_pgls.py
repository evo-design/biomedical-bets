"""Exploratory: refit Compton et al.'s malignancy-prevalence models with the numerator the codebook documents.

Models (species table, log10 regressors, SE_simple as the per-species standard error, the paper's tree, pglsSEyPagel):
  mal_mass        malignancy prevalence ~ log10 adult mass
  mal_gest_mass   malignancy prevalence ~ log10 gestation + log10 adult mass
each fitted to all species with the needed values (as in the paper's main analyses) and to mammals alone, with the
response computed two ways: Malignant / RecordsWithDenominators (the deposited MalignancyPrevalence, as published) and
MalignancyKnown / RecordsWithDenominators (the codebook's formula). The species set is the same for both responses.
The phylogenetic variance scale s2e (multiplying branch lengths in millions of years) is searched in (0, 1000) as in the
authors' function; with the deposited numerator it reaches the upper bound, so each fit is also repeated with s2e held
at 1000 (the *_s2e_bound columns). phylo_to_se2_median is the median over species of s2e * diag(C) / SE_simple^2.
Writes results/pgls_numerator.tsv.
"""
import numpy as np
import pandas as pd
from Bio import Phylo

from common import MODELS, RES, TABLE, TREE
from scipy import optimize, stats

from pgls import _fit_fixed, pgls_se_pagel, tree_vcv

S2E_BOUND = 1000.0   # upper end of the s2e search in pglsSEyPagel


def fit_s2e_fixed(X, y, C, se, s2e, tol=1.220703e-4):
    """Sensitivity: the same model with s2e held fixed and only lambda searched (bounded Brent, as in pgls.py)."""
    se2 = np.asarray(se) ** 2
    rl = optimize.minimize_scalar(lambda lam: -_fit_fixed(X, y, C, se2, s2e, lam)[0], bounds=(0, 1), method="bounded",
                                  options={"xatol": tol})
    _, beta, se_b = _fit_fixed(X, y, C, se2, s2e, rl.x)
    n, k = X.shape
    return beta[-1], se_b[-1], float(2 * stats.t.sf(abs(beta[-1] / se_b[-1]), n - k)), rl.x

s = pd.read_csv(TABLE)
s["tip"] = s.Species.str.replace(" ", "_")
s["published"] = s.Malignant / s.RecordsWithDenominators
s["codebook"] = s.MalignancyKnown / s.RecordsWithDenominators
assert np.allclose(s.published, s.MalignancyPrevalence, atol=1e-6)
tips_all = {t.name for t in Phylo.read(TREE, "newick").get_terminals()}

rows = []
for subset in ["all", "Mammalia"]:
    for model, xs in MODELS.items():
        cols = ["RecordsWithDenominators", "MalignancyPrevalence"] + xs + ["SE_simple"]
        d = s[(s[cols] >= 0).all(axis=1) & s[cols + ["common_name"]].notna().all(axis=1) & s.tip.isin(tips_all)]
        if subset != "all":
            d = d[d.Class == subset]
        C = tree_vcv(str(TREE), d.tip.tolist())
        X = np.column_stack([np.ones(len(d))] + [np.log10(d[x].values) for x in xs])
        for resp in ["published", "codebook"]:
            r = pgls_se_pagel(X, d[resp].values, C, d.SE_simple.values)
            # s2e scales branch lengths in millions of years, so it is not a ratio; compare the phylogenetic variance
            # on the diagonal, s2e * diag(C), with each species' sampling variance SE_simple^2
            se2 = d.SE_simple.values ** 2
            phy = r["s2e"] * np.diag(C)
            row = dict(subset=subset, model=model, response=resp, n=r["n"], slope_mass=r["beta"][-1],
                       se_mass=r["se"][-1], p_mass=r["p"][-1], lam=r["lam"], s2e=r["s2e"],
                       phylo_var_median=float(np.median(phy)), se2_median=float(np.median(se2)),
                       phylo_to_se2_median=float(np.median(phy / se2)))
            # with the deposited numerator s2e reaches the search bound; refit both numerators with s2e held there
            b_fx, se_fx, p_fx, lam_fx = fit_s2e_fixed(X, d[resp].values, C, d.SE_simple.values, S2E_BOUND)
            row.update(slope_mass_s2e_bound=b_fx, se_mass_s2e_bound=se_fx, p_mass_s2e_bound=p_fx, lam_s2e_bound=lam_fx)
            if len(xs) == 2:
                row.update(slope_gest=r["beta"][1], p_gest=r["p"][1])
            rows.append(row)
            print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
pd.DataFrame(rows).to_csv(RES / "pgls_numerator.tsv", sep="\t", index=False, float_format="%.10g")
