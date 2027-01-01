"""HCT116 X-Atlas/Orion: does the same TMSB10 guide pair lower HMGCR in this screen? Also the same-site pairs (TLK1,
AAR2, TMEM129, KIAA2013), HMGCR's own pair, and guide A's second seed target CSDE1 under the TMSB10 pair.

Statistic: log2((observed UMIs + 0.5) / (expected + 0.5)); expected = the gene's share of UMIs in all non-targeting
cells times the perturbation's total UMIs. Null: 1,000 draws of the same number of non-targeting cells (from the 10%
sample kept by 07_xaira_pseudobulk.py; seed 1). Percentile among all perturbations with at least 20 cells.
Output: results/xaira_focus.tsv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA  # noqa: E402

WORK = DATA / "tmsb10-guide-hmgcr" / "work"
pb = np.load(WORK / "xaira_pb.npy", mmap_mode="r")
pt = pd.read_csv(WORK / "xaira_pert.tsv", sep="\t")
G = pd.read_csv(WORK / "xaira_genes.tsv", sep="\t")
gidx = {g: i for i, g in enumerate(G.gene_name)}
ctrl = (pt.gene_target == "Non-Targeting").values
tot = pt.total_umis.values
ntc_tot = tot[ctrl].sum()
keep = (pt.n_cells.values >= 20) & ~ctrl
F = sp.load_npz(WORK / "xaira_focal.npz").tocsc()
fo = pd.read_csv(WORK / "xaira_focal_obs.tsv", sep="\t")
isn = (fo.gene_target == "Non-Targeting").values
nidx = np.where(isn)[0]
print("perturbations", len(pt), "; with >=20 cells", int(keep.sum()), "; NTC cells", int(pt.n_cells[ctrl].sum()),
      "; NTC cells in focal sample", len(nidx), flush=True)
GENES = ["HMGCR", "TMSB10", "CSDE1", "TLK1", "HMGCS1", "INSIG1", "LDLR", "SQLE", "TMEM129", "AAR2", "KIAA2013"]
rng = np.random.default_rng(1)
rows = []
for g in GENES:
    j = gidx[g]
    col = np.asarray(pb[:, j], dtype=np.float64)
    rate = col[ctrl].sum() / ntc_tot
    allv = np.log2((col[keep] + 0.5) / (rate * tot[keep] + 0.5))
    x = np.asarray(F[nidx][:, j].todense()).ravel()
    tc = fo.row_sum.values[nidx]
    for tg in ["TMSB10", "TLK1", "AAR2", "TMEM129", "KIAA2013", "HMGCR"]:
        for pert in sorted(pt.perturbation[pt.gene_target == tg]):
            i = int(np.where(pt.perturbation.values == pert)[0][0])
            n = int(pt.n_cells[i])
            v = float(np.log2((col[i] + 0.5) / (rate * tot[i] + 0.5)))
            null = np.array([np.log2((x[s].sum() + 0.5) / (rate * tc[s].sum() + 0.5))
                             for s in (rng.choice(len(nidx), n, replace=False) for _ in range(1000))])
            rows.append(dict(perturbation=pert, gene_target=tg, feature=g, n_cells=n, log2_obs_exp=v,
                             null_sd=float(null.std()), null_frac_le=float((null <= v).mean()),
                             percentile_all=float((allv <= v).mean()), rank_all=int((allv < v).sum() + 1),
                             n_perturbations=int(keep.sum()),
                             pct1_threshold=float(np.quantile(allv, 0.01))))
R = pd.DataFrame(rows).sort_values(["gene_target", "perturbation", "feature"])
R.to_csv(A / "results" / "xaira_focus.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 220)
print(R[R.feature.isin(["HMGCR", "TMSB10", "CSDE1", "HMGCS1"])].to_string())
