"""Which visit labels are right? Per-visit histology recorded in GEO against immune genes in the deposited matrix.

GEO lists, for each sample title, a synovial histology inflammatory score (1 to 8). An immune-cell score of 15
genes (mean z of log2 CPM over the 14 present in the deposited table; IGHM is absent) should track it best when expression and title refer
to the same biopsy. The Spearman correlation across all biopsies with a score is computed with the deposited labels,
with every donor's two columns exchanged, and with 5,000 random per-donor exchanges (seed 1). This comparison is
exploratory.
Writes results/histology_null.tsv and results/histology.json.
"""
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import RES, deposited, series_meta

meta = series_meta()
dep = deposited(meta)
h = pd.to_numeric(meta["inflammatory score"], errors="coerce")
immune = ["PTPRC", "CD3E", "CD2", "MS4A1", "CD19", "CD79A", "CD68", "CD163", "LYZ", "CD14", "IGHM", "MZB1", "CXCL9",
          "CXCL13", "CCR7"]
present = [g for g in immune if g in dep.index]
lg = np.log2(1 + dep.loc[present] * 1e6 / dep.sum())
s = lg.sub(lg.mean(axis=1), axis=0).div(lg.std(axis=1), axis=0).mean(axis=0)
donors = sorted(meta.donor.unique())
gpre = [meta.index[(meta.donor == d) & (meta.visit == "pre")][0] for d in donors]
gpost = [meta.index[(meta.donor == d) & (meta.visit == "post")][0] for d in donors]
pre, post = s[gpre].values, s[gpost].values
hpre, hpost = h[gpre].values, h[gpost].values


def rho(flip):
    a, b = np.where(flip, post, pre), np.where(flip, pre, post)
    x, y = np.concatenate([a, b]), np.concatenate([hpre, hpost])
    ok = ~np.isnan(y)
    return stats.spearmanr(x[ok], y[ok]).statistic


obs = rho(np.zeros(len(donors), bool))
allflip = rho(np.ones(len(donors), bool))
rng = np.random.default_rng(1)
null = np.array([rho(rng.random(len(donors)) < 0.5) for _ in range(5000)])
pd.DataFrame({"rho": null}).to_csv(RES / "histology_null.tsv", sep="\t", index=False, float_format="%.6g")
out = {"genes_listed": len(immune), "genes_present": len(present), "missing": sorted(set(immune) - set(present)),
       "biopsies_scored": int(h.notna().sum()), "rho_deposited": float(obs), "rho_all_exchanged": float(allflip),
       "null_median": float(np.median(null)), "null_q975": float(np.quantile(null, 0.975)),
       "null_q025": float(np.quantile(null, 0.025)),
       "P_deposited": float((null >= obs).mean()), "P_all_exchanged": float((null <= allflip).mean()), "perms": 5000}
json.dump(out, open(RES / "histology.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1, sort_keys=True))
