"""Step 05. CP in bulk wound RNA of spiny mice and laboratory mice.

(a) Ear-hole margins (Gawriluk et al. 2016, Supplementary Data 1): log2 change from day 0 at days 5, 10, 15, and 20
    in Acomys and Mus as deposited (one row per Acomys contig with its best mouse match; the highest bit score is kept
    per symbol). The Acomys-minus-Mus contrast and its rank among all symbols by min(day 5, day 10) are computed.
(b) Back-skin wounds (Brant et al. 2019, GSE113081 counts): CPM over all genes, log2(CPM + 1) change of the day-7 and
    day-14 means from the uninjured mean, per species.

Writes results/gawriluk_cp.tsv, results/gawriluk_summary.tsv, results/back_skin_cp.tsv.
"""
import numpy as np
import pandas as pd

from common import DL, RES

d = pd.read_excel(DL / "ncomms11164-s2.xlsx", header=1)
d["sym"] = d["Gene Description"].astype(str).str.upper()
best = d.sort_values(["Bit Score", "sym"], ascending=[False, True]).drop_duplicates("sym").copy()
for day in (5, 10, 15, 20):
    best[f"diff_d{day}"] = best[f"Acomys D{day}"] - best[f"Mus D{day}"]
best["floor_d5_d10"] = best[["diff_d5", "diff_d10"]].min(axis=1)
best["rank_floor"] = best["floor_d5_d10"].rank(ascending=False, method="min").astype(int)
genes = ["CP", "MMP3"]
cols = ["sym", "Bit Score", "Cluster"] + [f"{s} D{day}" for day in (5, 10, 15, 20) for s in ("Acomys", "Mus")] + \
       [f"diff_d{day}" for day in (5, 10, 15, 20)] + ["floor_d5_d10", "rank_floor"]
best[best.sym.isin(genes)][cols].sort_values("sym").to_csv(RES / "gawriluk_cp.tsv", sep="\t", index=False,
                                                           float_format="%.10g")
pd.Series(dict(rows=len(d), symbols=len(best))).to_csv(RES / "gawriluk_summary.tsv", sep="\t", header=["value"])

m = pd.read_csv(DL / "GSE113081_aco_vs_mus_genes_counts_matrix.txt.gz", sep="\t", index_col=0)
m.columns = [c.strip('"') for c in m.columns]
m.index = [i.strip('"') for i in m.index]
cpm = m / m.sum() * 1e6
L = np.log2(cpm + 1)
sp = m.columns.str[:3]
day = m.columns.str.extract(r"^[a-z]+(\d+)\.")[0].astype(int).to_numpy()
rows = []
for g in ["Cp"]:
    for s in ("aco", "mus"):
        c = (sp == s) & (day == 0)
        r = dict(gene=g, species=s, n_control=int(c.sum()), n_injured=int(((sp == s) & (day > 0)).sum()),
                 control_cpm=cpm.loc[g, c].mean())
        for dd in (7, 14):
            r[f"d{dd}_log2_change"] = L.loc[g, (sp == s) & (day == dd)].mean() - L.loc[g, c].mean()
        rows.append(r)
pd.DataFrame(rows).to_csv(RES / "back_skin_cp.tsv", sep="\t", index=False, float_format="%.10g")
print(best[best.sym.isin(genes)][cols].round(3).to_string())
print(pd.DataFrame(rows).round(3).to_string())
