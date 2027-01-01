#!/usr/bin/env python3
"""Step 03: cell-type composition of the GSE136831 single-cell lung data (IPF and control donors).

Counts NK cells, capillary endothelial cells (VE_Capillary_A and VE_Capillary_B) and T cells (T, T_Cytotoxic,
T_Regulatory) per donor from the deposited cell annotations, keeps donors with at least 500 cells, and compares
ratios (with 0.5 added to numerator and denominator) between IPF and control donors by one-sided Mann-Whitney tests.
Writes results/n03.json and results/singlecell_donors.tsv.
"""
import pandas as pd
from scipy.stats import mannwhitneyu

from common import *

MIN_CELLS = 500
PSEUDO = 0.5
md = pd.read_csv(GEO / "GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz", sep="\t",
                 usecols=["Subject_Identity", "Manuscript_Identity", "Disease_Identity"])
cnt = md.groupby(["Subject_Identity", "Manuscript_Identity"]).size().unstack(fill_value=0)
dis = md.groupby("Subject_Identity")["Disease_Identity"].first()
tot = cnt.sum(axis=1)
keep = tot.index[tot >= MIN_CELLS]
cap = cnt[["VE_Capillary_A", "VE_Capillary_B"]].sum(axis=1)
tc = cnt[["T", "T_Cytotoxic", "T_Regulatory"]].sum(axis=1)
nk = cnt["NK"]
D = pd.DataFrame({"disease": dis, "cells": tot, "nk": nk, "capillary": cap, "t": tc}).loc[keep].sort_index()
D.to_csv(RES / "singlecell_donors.tsv", sep="\t")
ipf = D.index[D.disease == "IPF"]
ctl = D.index[D.disease == "Control"]
out = {"min_cells": MIN_CELLS, "pseudocount": PSEUDO, "n_ipf": len(ipf), "n_control": len(ctl)}
for g, ii in [("IPF", ipf), ("Control", ctl)]:
    out[g] = {"median_cells": float(D.loc[ii, "cells"].median()), "median_capillary": float(D.loc[ii, "capillary"].median()),
              "n_lt10_capillary": int((D.loc[ii, "capillary"] < 10).sum()), "median_nk": float(D.loc[ii, "nk"].median())}
out["n_lt10_capillary_all"] = out["IPF"]["n_lt10_capillary"] + out["Control"]["n_lt10_capillary"]
for tag, num, den in [("nk_per_capillary", "nk", "capillary"), ("nk_per_t", "nk", "t")]:
    r = (D[num] + PSEUDO) / (D[den] + PSEUDO)
    out[tag] = {"median_ipf": float(r[ipf].median()), "median_control": float(r[ctl].median()),
                "p_less": float(mannwhitneyu(r[ipf], r[ctl], alternative="less").pvalue)}
r = D["capillary"] / D["cells"]
out["capillary_share"] = {"median_ipf": float(r[ipf].median()), "median_control": float(r[ctl].median()),
                          "p_less": float(mannwhitneyu(r[ipf], r[ctl], alternative="less").pvalue)}
dump(out, RES / "n03.json")
print(out)
