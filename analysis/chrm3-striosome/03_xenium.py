"""CHRM3 in D1 and D2 spiny-neuron cells by spatial territory in SEA-AD caudate Xenium sections.

Territory is defined by each cell's neighbours, not by its own transcriptome: for every cell (at least 20 counts) the
striosome-marker density is the summed KCNIP1 + OPRM1 + PTPRQ counts over the summed total counts of all other cells
within 100 um in the same section. Within each section with at least 100 D1 or D2 spiny-neuron cells (MapMyCells
subclass), cells at or above the 85th percentile of the spiny-neuron density are striosome territory and cells at or
below the 60th percentile are matrix territory. Coordinates are in units of 0.2125 um.

Outputs: results/xenium_summary.tsv (detection by class and territory for CHRM3 and controls),
results/xenium_donors.tsv, results/xenium_stats.tsv (logistic and tile-stratified odds ratios, with and without depth),
results/xenium_quintiles.tsv, results/xenium_supertype.tsv, results/xenium_section_example.tsv (one section, for
the figure).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.genmod import families  # statsmodels.api fails to import under pandas 3
import statsmodels.formula.api as smf
from scipy.spatial import cKDTree
from statsmodels.stats.contingency_tables import StratifiedTable
from statsmodels.discrete.conditional_models import ConditionalLogit

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
W = DATA / "chrm3-striosome" / "work"
UM_PER_UNIT = 0.2125
RADIUS_UM, TILE_UM = 100.0, 500.0

df = pd.read_csv(W / "cells_xenium.tsv.gz", sep="\t", low_memory=False)
print("cells merged", len(df), "with mapping", int(df.Subclass.notna().sum()), flush=True)
df = df[df.tot >= 20].reset_index(drop=True)
print("cells tot>=20", len(df), flush=True)
df["strio_cnt"] = df.KCNIP1 + df.OPRM1 + df.PTPRQ
df["dens"] = np.nan
df["terr"] = np.nan
df["tile"] = ""
rad, tl = RADIUS_UM / UM_PER_UNIT, TILE_UM / UM_PER_UNIT
n_sections = 0
for sec, s in df.groupby("brain_section_label"):
    xy = s[["x_experiment", "y_experiment"]].to_numpy()
    nb = cKDTree(xy).query_ball_point(xy, r=rad)
    sc, tt = s.strio_cnt.to_numpy(), s.tot.to_numpy()
    num = np.array([sc[j].sum() for j in nb]) - sc
    den = np.array([tt[j].sum() for j in nb]) - tt
    dens = np.where(den > 0, num / np.maximum(den, 1), np.nan)
    df.loc[s.index, "dens"] = dens
    df.loc[s.index, "tile"] = sec + "_" + (xy[:, 0] // tl).astype(int).astype(str) + "_" + (xy[:, 1] // tl).astype(int).astype(str)
    msn = s.Subclass.isin(["STR D1 MSN", "STR D2 MSN"]).to_numpy()
    if msn.sum() < 100:
        continue
    n_sections += 1
    hi, lo = np.nanquantile(dens[msn], 0.85), np.nanquantile(dens[msn], 0.60)
    t = np.full(len(s), np.nan)
    t[dens >= hi] = 1
    t[dens <= lo] = 0
    df.loc[s.index, "terr"] = t
GENES = ["CHRM3", "PDYN", "PDE10A", "KCNIP1", "OPRM1", "DRD1", "DRD2", "PENK"]
for g in GENES:
    df[g + "_d"] = (df[g] > 0).astype(int)
d1 = df.Subclass.eq("STR D1 MSN")
d2 = df.Subclass.eq("STR D2 MSN")

rows = []
for name, sel in [("D1", d1), ("D2", d2)]:
    m, s = sel & (df.terr == 0), sel & (df.terr == 1)
    for g in GENES:
        a, b = df.loc[m, g + "_d"].mean(), df.loc[s, g + "_d"].mean()
        rows.append(dict(cls=name, gene=g, n_matrix=int(m.sum()), n_strio=int(s.sum()), det_matrix=a, det_strio=b,
                         ratio_matrix_over_strio=a / b if b > 0 else np.nan))
summ = pd.DataFrame(rows)
summ.to_csv(R / "xenium_summary.tsv", sep="\t", index=False, float_format="%.6g")
print(summ.round(4).to_string(), flush=True)

don = []
for dn, s in df[d1 & df.terr.notna()].groupby("donor_label"):
    m, st = s[s.terr == 0], s[s.terr == 1]
    s2 = df[d2 & df.terr.notna() & (df.donor_label == dn)]
    don.append(dict(donor=dn, n_sections=s.brain_section_label.nunique(), n_m=len(m), n_s=len(st),
                    chrm3_m=m.CHRM3_d.mean(), chrm3_s=st.CHRM3_d.mean(), ratio=m.CHRM3_d.mean() / st.CHRM3_d.mean(),
                    pdyn_ratio_s_over_m=st.PDYN_d.mean() / m.PDYN_d.mean(),
                    d2_chrm3_m=s2[s2.terr == 0].CHRM3_d.mean(), d2_chrm3_s=s2[s2.terr == 1].CHRM3_d.mean()))
don = pd.DataFrame(don)
don.to_csv(R / "xenium_donors.tsv", sep="\t", index=False, float_format="%.6g")
print(don.round(3).to_string(), flush=True)
el = don[(don.n_m >= 20) & (don.n_s >= 20)]

stats = dict(n_cells_merged=None, n_sections_territory=n_sections, n_donors=int(df.donor_label.nunique()),
             donors_eligible=len(el), donors_matrix_higher=int((el.chrm3_m > el.chrm3_s).sum()),
             donor_ratio_min=float(el.ratio.min()), donor_ratio_max=float(el.ratio.max()))
t = df[d1 & df.terr.notna()].copy()
t["ltot"] = np.log10(t.tot)
t["strio"] = t.terr.astype(int)
mod = smf.glm("CHRM3_d ~ strio + ltot + C(brain_section_label)", data=t, family=families.Binomial()).fit()
stats["d1_or_strio_section"] = float(np.exp(mod.params["strio"]))
stats["d1_or_lo"], stats["d1_or_hi"] = map(float, np.exp(mod.conf_int().loc["strio"]))
t2 = df[d2 & df.terr.notna()].copy()
t2["ltot"] = np.log10(t2.tot)
t2["strio"] = t2.terr.astype(int)
mod2 = smf.glm("CHRM3_d ~ strio + ltot + C(brain_section_label)", data=t2, family=families.Binomial()).fit()
stats["d2_or_strio_section"] = float(np.exp(mod2.params["strio"]))
tabs, keep = [], []
for tl_name, s in t.groupby("tile"):
    if (s.strio == 1).sum() >= 3 and (s.strio == 0).sum() >= 3:
        keep.append(tl_name)
        a = int(((s.strio == 0) & (s.CHRM3_d == 1)).sum())
        b = int(((s.strio == 0) & (s.CHRM3_d == 0)).sum())
        c = int(((s.strio == 1) & (s.CHRM3_d == 1)).sum())
        d = int(((s.strio == 1) & (s.CHRM3_d == 0)).sum())
        tabs.append(np.array([[a, b], [c, d]]) + 0.0)
st = StratifiedTable(tabs)
stats["mh_or_matrix_over_strio"] = float(st.oddsratio_pooled)
stats["mh_lo"], stats["mh_hi"] = map(float, st.oddsratio_pooled_confint())
stats["mh_tiles"] = len(tabs)
# the same tiles, with depth: conditional logistic regression within tile on territory and log10 total counts
tt = t[t.tile.isin(keep)].reset_index(drop=True)
cl = ConditionalLogit(tt.CHRM3_d.to_numpy(), tt[["strio", "ltot"]].to_numpy(), groups=tt.tile.to_numpy()).fit(disp=0)
stats["tile_depth_or_matrix_over_strio"] = float(np.exp(-cl.params[0]))
lo, hi = np.exp(-cl.conf_int()[0])
stats["tile_depth_lo"], stats["tile_depth_hi"] = float(min(lo, hi)), float(max(lo, hi))
# the across-section comparison without depth, for comparison with the tile-stratified Mantel-Haenszel estimate
mod0 = smf.glm("CHRM3_d ~ strio + C(brain_section_label)", data=t, family=families.Binomial()).fit()
stats["d1_or_matrix_over_strio_section_nodepth"] = float(np.exp(-mod0.params["strio"]))
t["q"] = pd.qcut(t.tot, 5, labels=False)
qq = t.groupby(["q", "strio"]).CHRM3_d.mean().unstack()
qq.columns = ["matrix", "striosome"]
qq.index = qq.index + 1
qq.index.name = "quintile"
qq.to_csv(R / "xenium_quintiles.tsv", sep="\t", float_format="%.6g")
stats["quintiles_matrix_higher"] = int((qq.matrix > qq.striosome).sum())
stats["median_tot_d1_matrix"] = float(t[t.strio == 0].tot.median())
stats["median_tot_d1_strio"] = float(t[t.strio == 1].tot.median())
stats["d1_strio_terr_labelled_striosome"] = float(df.loc[d1 & (df.terr == 1), "Supertype"].str.contains("Striosome").mean())
stats["d1_matrix_terr_labelled_striosome"] = float(df.loc[d1 & (df.terr == 0), "Supertype"].str.contains("Striosome").mean())
stats.pop("n_cells_merged")
pd.Series(stats).to_csv(R / "xenium_stats.tsv", sep="\t", header=["value"], float_format="%.6g")
print(pd.Series(stats).to_string(), flush=True)

sp = df[df.Subclass.isin(["STR D1 MSN", "STR D2 MSN", "STR Hybrid MSN"])].groupby("Supertype").agg(
    n=("CHRM3_d", "size"), chrm3_det=("CHRM3_d", "mean"), pdyn_det=("PDYN_d", "mean"), median_tot=("tot", "median"))
sp.to_csv(R / "xenium_supertype.tsv", sep="\t", float_format="%.6g")

ex = df[d1 & (df.terr == 1)].groupby("brain_section_label").size().idxmax()
e = df[df.brain_section_label == ex].copy()
e["x_um"] = (e.x_experiment * UM_PER_UNIT).round(1)
e["y_um"] = (e.y_experiment * UM_PER_UNIT).round(1)
e["cls"] = np.where(e.Subclass.eq("STR D1 MSN"), "D1", np.where(e.Subclass.eq("STR D2 MSN"), "D2", "other"))
e[["x_um", "y_um", "cls", "dens", "terr", "CHRM3"]].assign(dens=e.dens.round(5)).to_csv(
    R / "xenium_section_example.tsv", sep="\t", index=False)
print("example section", ex, len(e), flush=True)
