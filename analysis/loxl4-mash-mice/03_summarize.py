"""Cross-species summary of every one-to-one ortholog and the background rate of species gaps.

For each human gene: median ratio to collagen and median slope on collagen over the nine primary human contrasts,
Stouffer z over the six cohorts of the first comparison and over the three further cohorts; for its mouse ortholog,
the same over the seven rebuilt models and the median ratio over the fibrotic Vacca models (collagen log2 fold change
of at least 1). The human-over-mouse gap in slope is ranked among all eligible orthologs.
Writes results/ortholog_summary.tsv.gz, results/focal_genes.tsv, results/lox_family_rank.tsv,
results/top_gap_slope.tsv.
"""
import numpy as np
import pandas as pd

from common import DL, GZ, INT, RES, load_contrast

H_PRIMARY = [("GSE135251", "A_NASH_vs_ctrlNAFL"), ("GSE126848", "A_NASH_vs_healthyObese"),
             ("GSE130970", "A_NAS4orF2_vs_NAS2F0"), ("GSE167523", "A_NASH_vs_NAFL"),
             ("GSE48452", "A_NASH_vs_ctrlObese"), ("GSE193066", "B_F2plus_vs_F01"),
             ("GSE162694", "A_F2plus_vs_normal"), ("GSE213621", "A_F34_vs_control"),
             ("GSE49541", "B_advanced_vs_mild")]
FIRST6, LATER3 = H_PRIMARY[:6], H_PRIMARY[6:]
H_FIB = [("GSE135251", "B_F34_vs_F01"), ("GSE130970", "B_F34_vs_F01"), ("GSE162694", "B_F34_vs_F01"),
         ("GSE213621", "B_F34_vs_F01"), ("GSE49541", "B_advanced_vs_mild"), ("GSE193066", "B_F2plus_vs_F01")]
M7 = ["GAN1_GSE301751", "GAN2_GSE310507", "CDAHFD_GSE120977", "MCD_GSE156918", "HFHS_GSE275176",
      "WDCCl4_GSE99010", "dietNASH_GSE119340"]

h = {k: load_contrast(f"human_{k[0]}_{k[1]}") for k in dict.fromkeys(H_PRIMARY + H_FIB)}
m = {k: load_contrast(f"mouse_{k}") for k in M7}
vmod = pd.read_csv(RES / "vacca_models.tsv", sep="\t")
vfib = sorted(vmod.loc[vmod.fibrotic, "model"])
vac = {k: pd.read_csv(INT / f"vacca_{k}.tsv.gz", sep="\t", index_col=0) for k in vfib}
print("fibrotic Vacca models:", len(vac), flush=True)

# one-to-one orthologs (MGI)
hom = pd.read_csv(DL / "mouse" / "HOM_MouseHumanSequence.rpt", sep="\t", dtype=str)
hs = hom[hom["NCBI Taxon ID"] == "9606"].groupby("DB Class Key")["Symbol"].apply(list)
ms = hom[hom["NCBI Taxon ID"] == "10090"].groupby("DB Class Key")["Symbol"].apply(list)
pairs = pd.concat([hs, ms], axis=1, keys=["h", "m"]).dropna()
pairs = pairs[(pairs.h.str.len() == 1) & (pairs.m.str.len() == 1)]
orth = pd.DataFrame({"human": pairs.h.str[0].values, "mouse": pairs.m.str[0].values})
# a few human symbols sit in several classes with different mouse partners; keep symbols that occur once on each side
orth = orth[~orth.human.duplicated(keep=False) & ~orth.mouse.duplicated(keep=False)]
orth = orth.sort_values("human").reset_index(drop=True)
print("one-to-one orthologs:", len(orth), flush=True)
hn, mn = orth.human.values, orth.mouse.values


def stack(d, keys, col, names):
    return pd.concat({str(k): d[k][col].reindex(names).reset_index(drop=True) for k in keys}, axis=1)


def stouffer(z):
    return z.sum(axis=1, min_count=1) / np.sqrt(z.notna().sum(axis=1))


H_ratio = stack(h, H_PRIMARY, "ratio_col", hn)
H_slope = stack(h, H_PRIMARY, "slope_col", hn)
H_lfc = stack(h, H_PRIMARY, "lfc", hn)
M_ratio = stack(m, M7, "ratio_col", mn)
M_slope = stack(m, M7, "slope_col", mn)
V_ratio = stack(vac, vfib, "ratio_col", mn)

S = pd.DataFrame({"human": hn, "mouse": mn})
S["H_ratio_med"] = H_ratio.median(axis=1)
S["H_slope_med"] = H_slope.median(axis=1)
S["H_n_up"] = (H_lfc > 0).sum(axis=1)
S["H_n_cohorts"] = H_lfc.notna().sum(axis=1)
S["H_stouffer_first6"] = stouffer(stack(h, FIRST6, "z", hn))
S["H_stouffer_later3"] = stouffer(stack(h, LATER3, "z", hn))
S["M_ratio_med"] = M_ratio.median(axis=1)
S["M_slope_med"] = M_slope.median(axis=1)
S["M_n_models"] = M_ratio.notna().sum(axis=1)
S["M7_stouffer"] = stouffer(stack(m, M7, "z", mn))
S["M_n_up"] = (stack(m, M7, "lfc", mn) > 0).sum(axis=1)
S["V_ratio_med"] = V_ratio.median(axis=1)
S["V_n_models"] = V_ratio.notna().sum(axis=1)
S["gap_slope"] = S.H_slope_med - S.M_slope_med
S["gap_ratio_vacca"] = S.H_ratio_med - S.V_ratio_med
S = S.set_index("human")
S.to_csv(RES / "ortholog_summary.tsv.gz", sep="\t", float_format="%.5g", compression=GZ)

# eligible background: measured in at least 7 human cohorts, 6 rebuilt mouse models, and the Vacca models
el = S[(S.H_n_cohorts >= 7) & (S.M_n_models >= 6) & S.V_ratio_med.notna()].copy()
el["rank_gap_slope"] = el.gap_slope.rank(ascending=False, method="min").astype(int)
el["rank_gap_ratio_vacca"] = el.gap_ratio_vacca.rank(ascending=False, method="min").astype(int)
print("eligible orthologs:", len(el), flush=True)

genes = ["LOXL4", "LOXL1", "LOXL2", "LOX", "LOXL3", "DDR1", "ROCK2", "CYSLTR1", "PDE1B", "FLT4", "COL1A1", "LUM", "TIMP1"]
rows = []
for g in genes:
    r = el.loc[g]
    out = {"gene": g, "n_eligible": len(el), **{k: r[k] for k in el.columns}}
    for gap in ["gap_slope", "gap_ratio_vacca"]:
        v = r[gap]
        # fraction of orthologs with an equal or larger gap in the same direction
        out[f"bg_{gap}"] = float((el[gap] >= v).mean()) if v >= 0 else float((el[gap] <= v).mean())
    rows.append(out)
pd.DataFrame(rows).to_csv(RES / "focal_genes.tsv", sep="\t", index=False, float_format="%.5g")

# lysyl oxidase family in each human contrast
fam = ["LOX", "LOXL1", "LOXL2", "LOXL3", "LOXL4"]
rk = []
for k in list(dict.fromkeys(H_PRIMARY + H_FIB)):
    d = h[k].reindex(fam)
    rk.append(dict(cohort=k[0], contrast=k[1], primary=k in H_PRIMARY,
                   **{f"lfc_{g}": d.loc[g, "lfc"] for g in fam}, **{f"ratio_{g}": d.loc[g, "ratio_col"] for g in fam},
                   **{f"slope_{g}": d.loc[g, "slope_col"] for g in fam},
                   top_ratio=d["ratio_col"].idxmax(), top_lfc=d["lfc"].idxmax()))
pd.DataFrame(rk).to_csv(RES / "lox_family_rank.tsv", sep="\t", index=False, float_format="%.5g")

el.sort_values("gap_slope", ascending=False).head(40).to_csv(RES / "top_gap_slope.tsv", sep="\t", float_format="%.5g")
el[["gap_slope", "gap_ratio_vacca"]].to_csv(RES / "background_gaps.tsv.gz", sep="\t", float_format="%.5g", compression=GZ)
print("LOXL4 rank by gap_slope:", int(el.loc["LOXL4", "rank_gap_slope"]), "of", len(el), flush=True)
print("done", flush=True)
