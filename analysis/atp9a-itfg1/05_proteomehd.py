"""Step 5: ATP9A and ITFG1 in ProteomeHD (Kustatscher et al. 2019), 294 SILAC ratio experiments in human cells.

Spearman correlation of ATP9A with every other protein across the experiments in which both were quantified (at least
15 shared experiments), and the rank of ITFG1 and ATP9B. Proteins are named by the first gene name of each row; where
a gene name repeats, the first row in file order is used.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from common import CLIENT, DL, FLIPPASE, PARALOG, write_tsv

MIN_SHARED = 15
ph = pd.read_csv(DL / "proteomehd" / "ProteomeHD_v1_1.csv")
genes = ph.Gene_names.astype(str).str.split(";").str[0]
X = ph[[c for c in ph.columns if c.startswith("Ratio")]].astype(float)
X.index = genes
X = X[~X.index.duplicated(keep="first")]
a = X.loc[FLIPPASE].values
out = []
for gname, row in X.iterrows():
    if gname == FLIPPASE:
        continue
    m = np.isfinite(a) & np.isfinite(row.values)
    if m.sum() < MIN_SHARED:
        continue
    out.append([gname, int(m.sum()), float(spearmanr(a[m], row.values[m])[0])])
s = pd.DataFrame(out, columns=["protein", "shared_experiments", "rho"]).dropna()
s = s.sort_values(["rho", "protein"], ascending=[False, True], kind="mergesort").reset_index(drop=True)
s["rank"] = np.arange(1, len(s) + 1)
s["tested"] = len(s)
s["experiments"] = X.shape[1]
s["atp9a_quantified"] = int(np.isfinite(a).sum())
write_tsv(s[(s["rank"] <= 10) | s.protein.isin([CLIENT, PARALOG])], "proteomehd_atp9a.tsv")
print(s[s.protein.isin([CLIENT, PARALOG])].to_string(index=False), len(s))
