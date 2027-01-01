"""Primary human CD4 T cells, genome-scale CRISPRi Perturb-seq (Zhu, Dann et al. 2026), from the pseudobulk rows read by
01_remote_extract.py. TMSB10 is targeted there by two guides that do not seed HMGCR (TMSB10-1, TMSB10-2).

Per guide and culture condition (Rest, Stim8hr, Stim48hr), pooled over donors: log2((observed + 0.5) / (expected +
0.5)), where expected = the pseudobulk's total UMIs times the gene's share of UMIs in 60 random non-targeting
pseudobulks of the same donor and condition. Null (count-matched): for each donor, non-targeting pseudobulks are drawn
until their cell count reaches the guide's, and compared with the remaining non-targeting pseudobulks; 1,000 draws,
seed 69. Output: results/cd4_focus.tsv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA  # noqa: E402

T = pd.read_csv(DATA / "tmsb10-guide-hmgcr" / "remote" / "cd4_rows.tsv", sep="\t", index_col=0)
GENES = ["TMSB10", "HMGCR", "HMGCS1", "LDLR", "INSIG1", "SQLE", "TRABD2A"]
ntc = T[T.is_ntc]
foc = T[~T.is_ntc]
ntc_sum = ntc.groupby(["donor_id", "culture_condition"])[GENES + ["total_counts"]].sum()
rng = np.random.default_rng(69)
pools = {k: (g.n_cells.values.astype(float), g.HMGCR.values.astype(float), g.total_counts.values.astype(float))
         for k, g in ntc.groupby(["donor_id", "culture_condition"])}
rows = []
for (gid, cond), g in foc.groupby(["guide_id", "culture_condition"], sort=True):
    r = dict(guide=gid, target=g.perturbed_gene_name.iloc[0], condition=cond, n_donors=len(g), cells=int(g.n_cells.sum()))
    for gene in GENES:
        o = e = 0.0
        for _, x in g.iterrows():
            s = ntc_sum.loc[(x.donor_id, cond)]
            o += x[gene]
            e += x.total_counts * s[gene] / s.total_counts
        r[gene] = float(np.log2((o + 0.5) / (e + 0.5)))
    null = []
    donors = [(x.donor_id, float(x.n_cells)) for _, x in g.iterrows()]
    for _ in range(1000):
        o = e = 0.0
        for donor, ncell in donors:
            nc, hm, tc = pools[(donor, cond)]
            perm = rng.permutation(len(nc))
            k = min(max(int(np.searchsorted(nc[perm].cumsum(), ncell) + 1), 1), len(nc) - 5)
            s, rest = perm[:k], perm[k:]
            o += hm[s].sum()
            e += tc[s].sum() * hm[rest].sum() / tc[rest].sum()
        null.append(np.log2((o + 0.5) / (e + 0.5)))
    null = np.array(null)
    r["HMGCR_null_mean"] = float(null.mean())
    r["HMGCR_null_sd"] = float(null.std())
    r["HMGCR_z"] = float((r["HMGCR"] - null.mean()) / null.std())
    r["HMGCR_null_frac_le"] = float((null <= r["HMGCR"]).mean())
    rows.append(r)
R = pd.DataFrame(rows).sort_values(["target", "guide", "condition"])
R.to_csv(A / "results" / "cd4_focus.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 220)
print(R.to_string())
