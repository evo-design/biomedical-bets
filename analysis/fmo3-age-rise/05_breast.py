"""FMO3 in breast fibroblast states and their shift with age and menopause (Human Breast Cell Atlas), from the
per-cell extract written by 04_breast_extract.py.

    python3 analysis/fmo3-age-rise/05_breast.py

Fibroblast states are the authors' labels (Fibro-major, Fibro-matrix, Fibro-prematrix, Fibro-SFRP4). Per donor: the
pre-matrix share of fibroblasts, the fibroblast share of all cells, and pooled FMO3 counts per million (CPM) in
pre-matrix cells (donors with at least 20) and in all cells. Groups are the atlas's age groups ("young" and "old") and
menopausal status; two-sided Mann-Whitney tests. The pre-matrix shift is also fitted with dissociation protocol as a
categorical covariate (least squares, HC3 errors). Paired: pre-matrix against major fibroblasts within donors with at
least 20 cells of each (sign test).

Writes results/hbca_states.tsv, results/hbca_donors.tsv (no donor IDs), and results/hbca_summary.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import binomtest, mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
x = pd.read_parquet(DATA / "fmo3-age-rise" / "work" / "hbca_cells.parquet")
FIBS = ["Fibro-major", "Fibro-matrix", "Fibro-prematrix", "Fibro-SFRP4"]
MIN_CELLS = 20
x["fib"] = x.author_cell_type.isin(FIBS)
x["pm"] = x.author_cell_type.eq("Fibro-prematrix")
summ = {}

st = x.groupby("author_cell_type").agg(cells=("FMO3", "size"), FMO3=("FMO3", "sum"), FMO2=("FMO2", "sum"),
                                       FMO1=("FMO1", "sum"), umi=("umi", "sum"))
st["fmo3_cpm"] = st.FMO3 / st.umi * 1e6
st["share_cells"] = st.cells / len(x)
for g in ["FMO3", "FMO2", "FMO1"]:
    st[f"share_{g}"] = st[g] / st[g].sum()
st = st.sort_values(["FMO3", "cells"], ascending=False)
st.to_csv(R / "hbca_states.tsv", sep="\t", float_format="%.6g")
summ.update(cells=len(x), donors=x.donor_id.nunique(), fmo3_counts=int(x.FMO3.sum()),
            pm_cells=int(x.pm.sum()), pm_share_cells=100 * x.pm.mean(),
            pm_fmo3_counts=int(x.loc[x.pm, "FMO3"].sum()), pm_share_fmo3=100 * x.loc[x.pm, "FMO3"].sum() / x.FMO3.sum(),
            pm_share_fmo2=100 * x.loc[x.pm, "FMO2"].sum() / x.FMO2.sum(),
            fib_share_fmo3=100 * x.loc[x.fib, "FMO3"].sum() / x.FMO3.sum())

meta = ["age_group", "disease", "procedure_group", "sample_source", "donor_menopausal_status"]
assert (x.groupby("donor_id")[meta].nunique() <= 1).all().all()
d = x.groupby("donor_id")[meta].first()
d["n_cells"] = x.groupby("donor_id").size()
d["n_fib"] = x[x.fib].groupby("donor_id").size().reindex(d.index).fillna(0)
d["n_pm"] = x[x.pm].groupby("donor_id").size().reindex(d.index).fillna(0)
d["pm_share"] = d.n_pm / d.n_fib.replace(0, np.nan)
d["fib_frac"] = d.n_fib / d.n_cells
pmx = x[x.pm].groupby("donor_id").agg(f=("FMO3", "sum"), u=("umi", "sum")).reindex(d.index)
d["pm_cpm"] = (pmx.f / pmx.u * 1e6).where(d.n_pm >= MIN_CELLS)
al = x.groupby("donor_id").agg(f=("FMO3", "sum"), u=("umi", "sum"))
d["all_cpm"] = al.f / al.u * 1e6
d["protocol"] = x.groupby("donor_id").suspension_dissociation_time.agg(lambda s: s.value_counts().index[0])
d = d[d.n_fib > 0]
d.sort_values(["age_group", "pm_share", "n_cells"]).reset_index(drop=True) \
    .to_csv(R / "hbca_donors.tsv", sep="\t", index=False, float_format="%.6g")
summ["donors_with_fibroblasts"] = len(d)
for col in ["pm_share", "fib_frac", "pm_cpm", "all_cpm"]:
    a, b = d.loc[d.age_group == "young", col].dropna(), d.loc[d.age_group == "old", col].dropna()
    summ.update({f"{col}_young_median": a.median(), f"{col}_old_median": b.median(), f"{col}_n_young": len(a),
                 f"{col}_n_old": len(b), f"{col}_p": mannwhitneyu(a, b, alternative="two-sided").pvalue})
for col in ["pm_share", "pm_cpm"]:
    a = d.loc[d.donor_menopausal_status == "premenopausal", col].dropna()
    b = d.loc[d.donor_menopausal_status == "postmenopausal", col].dropna()
    summ.update({f"{col}_pre_median": a.median(), f"{col}_post_median": b.median(), f"{col}_n_pre": len(a),
                 f"{col}_n_post": len(b), f"{col}_meno_p": mannwhitneyu(a, b, alternative="two-sided").pvalue})
ct = pd.crosstab(d.donor_menopausal_status, d.age_group)
summ["old_premenopausal"] = int(ct.loc["premenopausal", "old"]) if "premenopausal" in ct.index else 0
summ["young_postmenopausal"] = int(ct.loc["postmenopausal", "young"]) if "postmenopausal" in ct.index else 0
ok = d.assign(old=(d.age_group == "old").astype(int)).reset_index(drop=True)
ok.index = ok.index.astype(object)
for lab, f in [("raw", "pm_share ~ old"), ("protocol", "pm_share ~ old + C(protocol)")]:
    m = smf.ols(f, data=ok).fit(cov_type="HC3")
    summ[f"pm_shift_{lab}"], summ[f"pm_shift_{lab}_p"], summ[f"pm_shift_{lab}_n"] = m.params["old"], m.pvalues["old"], \
        int(m.nobs)
pooled = x[x.pm].groupby(x.loc[x.pm, "donor_id"].map(d.age_group)).agg(f=("FMO3", "sum"), u=("umi", "sum"))
summ["pm_pooled_cpm_young"] = pooled.loc["young", "f"] / pooled.loc["young", "u"] * 1e6
summ["pm_pooled_cpm_old"] = pooled.loc["old", "f"] / pooled.loc["old", "u"] * 1e6

g = x[x.author_cell_type.isin(["Fibro-prematrix", "Fibro-major"])].groupby(["donor_id", "author_cell_type"]) \
    .agg(n=("FMO3", "size"), f=("FMO3", "sum"), u=("umi", "sum"))
j = g.xs("Fibro-prematrix", level=1).join(g.xs("Fibro-major", level=1), lsuffix="_pm", rsuffix="_mj", how="inner")
j = j[(j.n_pm >= MIN_CELLS) & (j.n_mj >= MIN_CELLS)]
hi, lo = int((j.f_pm / j.u_pm > j.f_mj / j.u_mj).sum()), int((j.f_pm / j.u_pm < j.f_mj / j.u_mj).sum())
summ.update(paired_donors=len(j), paired_pm_higher=hi, paired_pm_lower=lo, paired_p=binomtest(hi, hi + lo).pvalue)
pd.Series(summ).to_csv(R / "hbca_summary.tsv", sep="\t", header=["value"], float_format="%.6g")
print(pd.Series(summ).to_string())
print(st.head(8).to_string())
