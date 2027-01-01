"""Phylogenetic tests of the paired post-mitotic minus mitotic drift and of lifespan scaling.

Covariance: Brownian motion on the Upham et al. mammal tree, rooted at the most recent common ancestor of the included
species and scaled to a maximum of 1. PGLS with Pagel's lambda fitted by maximum likelihood (ML) and with lambda = 1
(Brownian motion, BM). Intercept-only models of PM - Mit and of log(PM / Mit) per species; lifespan models of
log(species median adult AROCM) on log(maximum lifespan) (with and without log adult mass), positive strata only.
Writes results/phylo.json.
"""
import json

import numpy as np
import pandas as pd

import phylo as P
from common import RES

parent, depth, names = P.load_tree()
ti = P.tip_index(names)


# GEO species names whose Upham et al. tree tip carries an older genus or epithet
TREE_SYNONYMS = {"aethalodelphis obliquidens": "lagenorhynchus obliquidens", "aonyx cinereus": "aonyx cinerea",
                 "osphranter rufus": "macropus rufus"}


def key(x):
    k = " ".join(x.lower().split()[:2])
    return TREE_SYNONYMS.get(k, k)


def in_tree(orgs, what):
    ok = orgs.map(key).isin(ti.keys())
    if (~ok).any():
        print(f"WARNING {what}: not in the tree, left out:", sorted(set(orgs[~ok])), flush=True)
    return ok


def V_for(orgs):
    V = P.vcv([ti[key(o)] for o in orgs], parent, depth)
    V = V - V.min()
    return V / V.max()


res = {}
for lab in ["orig_lists", "strict_no_liver_fibro"]:
    st = pd.read_csv(RES / f"strata_{lab}.tsv", sep="\t")
    for which in ["k0", "arocm"]:
        for pf in [True, False]:
            s = st.dropna(subset=[which])
            if pf:
                s = s[s[which] > 0]
            sp = s.groupby(["organism", "cls"])[which].median().unstack().dropna().reset_index()
            sp = sp[in_tree(sp.organism, f"{lab} {which}")]
            d = (sp["PM"] - sp["Mit"]).values
            V = V_for(sp.organism)
            r = P.pgls(d, np.ones((len(d), 1)), V)
            r1 = P.pgls(d, np.ones((len(d), 1)), V, lam=1.0)
            lr = np.where((sp.PM > 0) & (sp.Mit > 0), np.log(sp.PM / sp.Mit), np.nan)
            m = ~np.isnan(lr)
            V2 = V_for(sp.organism[m])
            q = P.pgls(lr[m], np.ones((m.sum(), 1)), V2)
            q1 = P.pgls(lr[m], np.ones((m.sum(), 1)), V2, lam=1.0)
            res[f"{lab}|{which}|pos{pf}"] = dict(
                n=len(d), species=sp.organism.tolist(), diff_ML=float(r["beta"][0]), p_ML=float(r["p"][0]),
                lam=float(r["lam"]), diff_BM=float(r1["beta"][0]), p_BM=float(r1["p"][0]),
                logratio_ML=float(q["beta"][0]), ratio_ML=float(np.exp(q["beta"][0])), p_lr_ML=float(q["p"][0]),
                lam_lr=float(q["lam"]), ratio_BM=float(np.exp(q1["beta"][0])), p_lr_BM=float(q1["p"][0]))
            print(lab, which, pf, {k: (round(v, 4) if isinstance(v, float) else v)
                                   for k, v in res[f"{lab}|{which}|pos{pf}"].items() if k != "species"}, flush=True)
st = pd.read_csv(RES / "strata_orig_lists.tsv", sep="\t")
for c in ["PM", "Mit"]:
    s = st[(st.cls == c) & (st.arocm > 0)]
    # one row per tree tip: subspecies (Sus scrofa and Sus scrofa domesticus) share the tip of their species
    s = s.assign(organism=s.organism.map(key))
    d = s.groupby("organism").agg(arocm=("arocm", "median"), MLS=("MLS", "median"), mass=("mass", "median")).reset_index()
    d = d[in_tree(d.organism, f"exponent {c}")].dropna()
    V = V_for(d.organism)
    X = np.column_stack([np.ones(len(d)), np.log(d.MLS), np.log(d.mass)])
    r = P.pgls(np.log(d.arocm.values), X, V)
    r2 = P.pgls(np.log(d.arocm.values), X[:, :2], V)
    res[f"exp|{c}|median_pos"] = dict(n=len(d), alpha_MLS_adjmass=float(r["beta"][1]), se=float(r["se"][1]),
                                      p=float(r["p"][1]), lam=float(r["lam"]), alpha_MLS_only=float(r2["beta"][1]),
                                      se2=float(r2["se"][1]), p2=float(r2["p"][1]), lam2=float(r2["lam"]),
                                      n_strata_nonpositive_excluded=int(((st.cls == c) & (st.arocm <= 0)).sum()))
    print(c, res[f"exp|{c}|median_pos"], flush=True)
json.dump(res, open(RES / "phylo.json", "w"), indent=1)
