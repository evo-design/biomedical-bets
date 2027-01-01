#!/usr/bin/env python3
"""Tabula Muris Senis bulk RNA-seq (GSE132040): Arhgap36 in mouse limb muscle from 1 to 27 months, with the fetal and
denervation genes Myh3, Myh8, Chrng, and Musk as comparators in the same samples and the other organs as a detection
check. CPM = counts / (sum of gene counts, HTSeq special rows excluded) * 1e6.
Outputs: results/tms_organs.tsv, results/tms_limb_muscle_samples.tsv, results/tms_limb_muscle_trend.tsv."""
import pandas as pd
from scipy import stats

from common import DL, RES

B = DL / "gse132040"
meta = pd.read_csv(B / "GSE132040_MACA_Bulk_metadata.csv.gz")
meta["organ"] = meta["source name"].str.rsplit("_", n=1).str[0]
meta["age_m"] = pd.to_numeric(meta["characteristics: age"], errors="coerce")
c = pd.read_csv(B / "GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz", index_col=0)
c.columns = [x.replace(".gencode.vM19", "") for x in c.columns]
c = c[[x for x in c.columns if x in set(meta["Sample name"])]]
c = c.loc[[r for r in c.index if not r.startswith("__")]]
lib = c.sum()
meta = meta.set_index("Sample name").loc[c.columns]
meta = meta[meta.age_m.notna() & ~meta.organ.str.startswith("NA")]
GENES = ["Arhgap36", "Myh3", "Myh8", "Chrng", "Musk"]
cpm = c.loc[GENES, meta.index] / lib[meta.index] * 1e6

org = []
for organ, mm in meta.groupby("organ"):
    a = cpm.loc["Arhgap36", mm.index]
    org.append({"organ": organ, "n": len(mm), "median_cpm": a.median(), "mean_cpm": a.mean(),
                "frac_detected": float((c.loc["Arhgap36", mm.index] > 0).mean()),
                "reads": int(c.loc["Arhgap36", mm.index].sum())})
org = pd.DataFrame(org).sort_values("median_cpm", ascending=False)
org.to_csv(RES / "tms_organs.tsv", sep="\t", index=False, float_format="%.6g")

lm = meta[meta.organ == "Limb_Muscle"]
samp = cpm[lm.index].T
samp.insert(0, "age_months", lm.age_m)
samp.insert(1, "reads_Arhgap36", c.loc["Arhgap36", lm.index])
samp.sort_index().to_csv(RES / "tms_limb_muscle_samples.tsv", sep="\t", float_format="%.6g")
tr = []
for gname in GENES:
    r, p = stats.spearmanr(lm.age_m, cpm.loc[gname, lm.index])
    by_age = cpm.loc[gname, lm.index].groupby(lm.age_m).median()
    tr.append({"gene": gname, "n": len(lm), "rho_age": r, "p_age": p, "median_cpm": cpm.loc[gname, lm.index].median(),
               "max_age_median_cpm": by_age.max(), "n_ages": len(by_age),
               "ages": ",".join(str(int(x)) for x in sorted(by_age.index))})
tr = pd.DataFrame(tr)
tr.to_csv(RES / "tms_limb_muscle_trend.tsv", sep="\t", index=False, float_format="%.6g")
print(org.to_string())
print(tr.to_string())
