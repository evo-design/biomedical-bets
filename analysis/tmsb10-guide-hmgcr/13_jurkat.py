"""Jurkat essential-gene CRISPRi Perturb-seq (Nadig et al. 2025), raw single cells read by 01_remote_extract.py: the same
TMSB10 guide pair, HMGCR's own guides and AAR2 (whose guide B seeds the HMGCR +107 site), against 1,500 random
non-targeting cells. Pseudobulk log2((observed + 0.5) / (expected + 0.5)); expected = the group's total UMIs times
the gene's share of UMIs in the non-targeting cells. Null: 500 draws of the same number of non-targeting cells,
each compared with the remaining non-targeting cells (seed 69). Output: results/jurkat_focus.tsv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA  # noqa: E402

T = pd.read_csv(DATA / "tmsb10-guide-hmgcr" / "remote" / "jurkat_rows.tsv", sep="\t")
genes = [c for c in T.columns if c not in ("group", "cell", "total")]
ntc = T[T.group == "NTC"]
N = ntc[["total"] + genes].values
frac = N[:, 1:].sum(0) / N[:, 0].sum()
rng = np.random.default_rng(69)
rows = []
for k in ["TMSB10", "HMGCR", "AAR2"]:
    m = T[T.group == k][["total"] + genes].values
    exp = m[:, 0].sum() * frac
    obs = m[:, 1:].sum(0)
    lfc = np.log2((obs + 0.5) / (exp + 0.5))
    null = []
    for _ in range(500):
        s = rng.choice(len(N), len(m), replace=False)
        rest = np.setdiff1d(np.arange(len(N)), s)
        fr = N[rest, 1:].sum(0) / N[rest, 0].sum()
        null.append(np.log2((N[s, 1:].sum(0) + 0.5) / (N[s, 0].sum() * fr + 0.5)))
    null = np.array(null)
    for j, g in enumerate(genes):
        rows.append(dict(group=k, n_cells=len(m), feature=g, obs=obs[j], exp=exp[j], log2_obs_exp=lfc[j],
                         null_sd=null[:, j].std(), null_frac_le=float((null[:, j] <= lfc[j]).mean())))
R = pd.DataFrame(rows)
R.to_csv(A / "results" / "jurkat_focus.tsv", sep="\t", index=False, float_format="%.6g")
print(R.to_string())
