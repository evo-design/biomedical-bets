#!/usr/bin/env python3
"""Step 3: FinnGen SuSiE credible sets that contain R282C, and colocalization of pairs of credible sets.

Colocalization follows coloc.bf_bf (the per-signal comparison used by coloc.susie): for one SuSiE single effect from
each trait, with per-variant log Bayes factors l1 and l2 over the shared variants,
    H1 = p1 * sum(exp l1), H2 = p2 * sum(exp l2), H3 = p1 p2 (sum(exp l1) sum(exp l2) - sum(exp(l1 + l2))),
    H4 = p12 * sum(exp(l1 + l2)), H0 = 1, normalized to posterior probabilities.
Priors p1 = p2 = 1e-4 and p12 = 5e-6 (coloc defaults); p12 = 1e-6 as a sensitivity analysis.
The top shared variant is the one with the largest product of the two SuSiE alphas.

Writes results/susie_cs.tsv, results/coloc.tsv, results/numbers_coloc.json.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "tespa1-autoimmunity" / "dl"
OUT = HERE / "results"
LEAD = "12:54963054:G:A"
TRAITS = ["AUTOIMMUNE", "AUTOIMMUNE_NONTHYROID", "L12_ATOPIC", "ALLERG_RHINITIS"]
PAIRS = [("AUTOIMMUNE", "L12_ATOPIC"), ("AUTOIMMUNE", "ALLERG_RHINITIS"), ("AUTOIMMUNE", "AUTOIMMUNE_NONTHYROID"),
         ("AUTOIMMUNE_NONTHYROID", "L12_ATOPIC"), ("AUTOIMMUNE_NONTHYROID", "ALLERG_RHINITIS")]


def load_susie(ep):
    s = pd.read_csv(DL / "finngen" / f"susie_{ep}.tsv", sep="\t", low_memory=False)
    lr = s[(s.v == LEAD) & (s.cs != -1)]
    if len(lr) != 1:
        raise RuntimeError(f"{ep}: R282C in {len(lr)} credible sets (expected 1)")
    lr = lr.iloc[0]
    reg = s[s.region == lr.region].copy().set_index("v")
    if reg.index.duplicated().any():
        raise RuntimeError(f"{ep}: duplicated variants in region")
    return reg, int(lr.cs), lr


def logsum(x):
    m = np.max(x)
    return m + math.log(np.sum(np.exp(x - m)))


def logdiff(a, b):
    m = max(a, b)
    return m + math.log(math.exp(a - m) - math.exp(b - m))


def coloc_bf_bf(l1, l2, p1=1e-4, p2=1e-4, p12=5e-6):
    lH1 = math.log(p1) + logsum(l1)
    lH2 = math.log(p2) + logsum(l2)
    lH3 = math.log(p1) + math.log(p2) + logdiff(logsum(l1) + logsum(l2), logsum(l1 + l2))
    lH4 = math.log(p12) + logsum(l1 + l2)
    v = np.array([0.0, lH1, lH2, lH3, lH4])
    return np.exp(v - logsum(v))


sus = {ep: load_susie(ep) for ep in TRAITS}
cs_rows = []
for ep, (reg, cs, lr) in sus.items():
    members = reg[reg.cs == cs]
    alpha = reg[f"alpha{cs}"].astype(float)
    second = alpha.drop(LEAD).sort_values(ascending=False)
    cs_rows.append({"endpoint": ep, "region": lr.region, "cs": cs, "cs_size": len(members), "pip_r282c": float(lr.prob),
                    "alpha_r282c": float(alpha.loc[LEAD]), "next_variant": second.index[0], "alpha_next": float(second.iloc[0]),
                    "members": ";".join(sorted(members.index)), "low_purity": lr.low_purity})
cs_tab = pd.DataFrame(cs_rows)
cs_tab.to_csv(OUT / "susie_cs.tsv", sep="\t", index=False, float_format="%.6g")

co = []
for a, b in PAIRS:
    ra, csa, _ = sus[a]
    rb, csb, _ = sus[b]
    shared = ra.index.intersection(rb.index).sort_values()
    l1 = ra.loc[shared, f"lbf_variable{csa}"].astype(float).values
    l2 = rb.loc[shared, f"lbf_variable{csb}"].astype(float).values
    prod = (ra.loc[shared, f"alpha{csa}"].astype(float) * rb.loc[shared, f"alpha{csb}"].astype(float)).sort_values(ascending=False)
    for p12 in (5e-6, 1e-6):
        pp = coloc_bf_bf(l1, l2, p12=p12)
        co.append({"trait1": a, "trait2": b, "p12": p12, "n_shared": len(shared),
                   **{f"PP.H{i}": float(pp[i]) for i in range(5)},
                   "top_variant": prod.index[0], "alpha_product_top": float(prod.iloc[0]),
                   "next_variant": prod.index[1], "alpha_product_next": float(prod.iloc[1])})
co = pd.DataFrame(co)
co.to_csv(OUT / "coloc.tsv", sep="\t", index=False, float_format="%.6g")

num = {"susie": {r.endpoint: {"pip": r.pip_r282c, "cs_size": int(r.cs_size), "alpha_next": r.alpha_next,
                              "next_variant": r.next_variant} for r in cs_tab.itertuples()},
       "coloc": {f"{r['trait1']}|{r['trait2']}|{r['p12']:g}": {"h4": r["PP.H4"], "h3": r["PP.H3"], "top": r["top_variant"],
                                                               "top_alpha_product": r["alpha_product_top"],
                                                               "next_alpha_product": r["alpha_product_next"],
                                                               "n_shared": int(r["n_shared"])}
                 for r in co.to_dict("records")}}
json.dump(num, open(OUT / "numbers_coloc.json", "w"), indent=1, sort_keys=True)
pd.set_option("display.width", 220)
print(cs_tab.drop(columns=["members"]).to_string(index=False))
print(co.to_string(index=False))
