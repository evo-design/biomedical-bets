"""Refit the paper's mass models after dropping species whose public records are misfiled, plus a random-drop null.

Models (species table, log10 regressors, weights from SE_simple, the paper's tree): neoplasia ~ mass, malignancy ~ mass,
malignancy ~ gestation + mass, neoplasia ~ gestation + mass. Drop sets come from results/species_misfiled.tsv:
  published            nothing dropped (checks the reimplementation against the paper)
  seal_only            the ringed seal row only
  ge50                 species with at least 50% clearly misfiled public records
  ge10                 species with at least 10% clearly misfiled public records
  ge10_jaguar          ge10 plus the jaguar (two debatable "black leopard" records out of 20)
Null: drop k random species from the malignancy ~ gestation + mass model, k = number of ge10 species in that model.

Usage: 03_pgls.py [n_null]   (default common.N_NULL; BB_NPROC worker processes for the null, default 1).
Writes results/pgls_sets.tsv and results/pgls_null.tsv.
"""
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd
from Bio import Phylo

from common import MODELS, N_NULL, RES, SEED, TABLE, TREE
from pgls import pgls_se_pagel, tree_vcv

n_null = int(sys.argv[1]) if len(sys.argv) > 1 else N_NULL
s = pd.read_csv(TABLE)
s["tip"] = s.Species.str.replace(" ", "_")
tips_all = {t.name for t in Phylo.read(TREE, "newick").get_terminals()}


def model_frame(y, xs, drop=()):
    cols = ["RecordsWithDenominators", y] + xs + ["SE_simple"]
    d = s[["Species", "common_name", "tip"] + cols].copy()
    d = d[(d[cols] >= 0).all(axis=1) & d[cols + ["common_name"]].notna().all(axis=1)]
    return d[d.tip.isin(tips_all) & ~d.Species.isin(drop)]


def fit(y, xs, drop=()):
    d = model_frame(y, xs, drop)
    C = tree_vcv(str(TREE), d.tip.tolist())
    X = np.column_stack([np.ones(len(d))] + [np.log10(d[x].values) for x in xs])
    return pgls_se_pagel(X, d[y].values, C, d.SE_simple.values)


sp = pd.read_csv(RES / "species_misfiled.tsv", sep="\t", index_col=0)
ge50 = sorted(sp.index[sp.frac_clear >= 0.5])
ge10 = sorted(sp.index[sp.frac_clear >= 0.10])
sets = {
    "published": [],
    "seal_only": ["Pusa hispida"],
    "ge50": ge50,
    "ge10": ge10,
    "ge10_jaguar": sorted(set(ge10) | {"Panthera onca"}),
}
print({k: len(v) for k, v in sets.items()})
rows = []
for name, drop in sets.items():
    for model, (y, xs) in MODELS.items():
        r = fit(y, xs, drop)
        in_model = sorted(set(drop) & set(model_frame(y, xs).Species))
        row = dict(set=name, model=model, n=r["n"], n_dropped=len(in_model), slope_mass=r["beta"][-1], p_mass=r["p"][-1],
                   lam=r["lam"], s2e=r["s2e"], dropped=";".join(in_model))
        if len(xs) == 2:
            row.update(slope_gest=r["beta"][1], p_gest=r["p"][1])
        rows.append(row)
        print({k: row[k] for k in ("set", "model", "n", "slope_mass", "p_mass")}, flush=True)
pd.DataFrame(rows).to_csv(RES / "pgls_sets.tsv", sep="\t", index=False)

y, xs = MODELS["mal_gest_mass"]
pool = model_frame(y, xs).Species.tolist()
k = len(set(ge10) & set(pool))
rng = np.random.default_rng(SEED)
draws = [list(rng.choice(pool, k, replace=False)) for _ in range(n_null)]   # drawn up front: same draws for any nproc


def null_fit(drop):
    r = fit(y, xs, drop)
    return r["p"][-1], r["beta"][-1]


with Pool(int(os.environ.get("BB_NPROC", "1"))) as pool_:
    res = pool_.map(null_fit, draws, chunksize=1)
N = pd.DataFrame([dict(i=i, k=k, p_mass=p, slope_mass=b, dropped=";".join(sorted(d)))
                  for i, ((p, b), d) in enumerate(zip(res, draws))])
N.to_csv(RES / "pgls_null.tsv", sep="\t", index=False)
print("null k", k, "draws", len(N), "median p", N.p_mass.median(), "frac p>0.05", (N.p_mass > 0.05).mean())
