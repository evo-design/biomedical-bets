"""Collect every number shown on the page into numbers.json (rounded as displayed)."""
import json

import numpy as np
import pandas as pd

from common import AN, RES

hc = pd.read_csv(RES / "human_contrasts.tsv", sep="\t")
mc = pd.read_csv(RES / "mouse_contrasts.tsv", sep="\t")
hp = pd.read_csv(RES / "human_panel.tsv", sep="\t")
mp = pd.read_csv(RES / "mouse_panel.tsv", sep="\t")
vp = pd.read_csv(RES / "vacca_panel.tsv", sep="\t")
vm = pd.read_csv(RES / "vacca_models.tsv", sep="\t")
fg = pd.read_csv(RES / "focal_genes.tsv", sep="\t").set_index("gene")
lx = pd.read_csv(RES / "lox_family_rank.tsv", sep="\t")
sc = pd.read_csv(RES / "sc_lineage_summary.tsv", sep="\t")

PRIMARY = [("GSE135251", "A_NASH_vs_ctrlNAFL"), ("GSE126848", "A_NASH_vs_healthyObese"),
           ("GSE130970", "A_NAS4orF2_vs_NAS2F0"), ("GSE167523", "A_NASH_vs_NAFL"),
           ("GSE48452", "A_NASH_vs_ctrlObese"), ("GSE193066", "B_F2plus_vs_F01"),
           ("GSE162694", "A_F2plus_vs_normal"), ("GSE213621", "A_F34_vs_control"),
           ("GSE49541", "B_advanced_vs_mild")]
FIRST, LATER = PRIMARY[:6], PRIMARY[6:]   # the first six cohorts and the later three, as in 03_summarize.py
FIB_PRIMARY = ["GSE49541", "GSE193066"]   # cohorts whose primary contrast is already a fibrosis contrast
N = {}


def r(x, d):
    return float(round(float(x), d))


def pct(x, d=1):
    return float(round(100 * float(x), d))


# ---- human cohorts
hcp = pd.concat([hc[(hc.cohort == c) & (hc.contrast == k)] for c, k in PRIMARY])
N["h_n_cohorts"] = len(PRIMARY)
N["h_n_first"] = len(FIRST)
N["h_n_later"] = len(LATER)
N["h_n_samples_primary"] = int((hcp.n_case + hcp.n_ctrl).sum())
N["h_col_lfc_min"] = r(hcp.collagen_lfc.min(), 2)
N["h_col_lfc_max"] = r(hcp.collagen_lfc.max(), 2)
N["h_col_fold_min"] = r(2 ** hcp.collagen_lfc.min(), 1)
N["h_col_fold_max"] = r(2 ** hcp.collagen_lfc.max(), 1)
L = fg.loc["LOXL4"]
N["h_loxl4_ratio_med"] = r(L.H_ratio_med, 2)
N["h_loxl4_slope_med"] = r(L.H_slope_med, 2)
N["h_loxl4_n_up"] = int(L.H_n_up)
N["h_loxl4_z_first6"] = r(L.H_stouffer_first6, 1)
N["h_loxl4_z_later3"] = r(L.H_stouffer_later3, 1)
hl = pd.concat([hp[(hp.cohort == c) & (hp.contrast == k) & (hp.gene == "LOXL4")] for c, k in PRIMARY])
N["h_loxl4_ratio_min"] = r(hl.ratio_col.min(), 2)
N["h_loxl4_ratio_max"] = r(hl.ratio_col.max(), 2)
N["h_loxl4_lfc_min"] = r(hl.lfc.min(), 2)
N["h_loxl4_lfc_max"] = r(hl.lfc.max(), 2)
N["h_loxl4_fold_min"] = r(2 ** hl.lfc.min(), 1)
N["h_loxl4_fold_max"] = r(2 ** hl.lfc.max(), 1)
# collagen-adjusted z (y ~ group + collagen score), Stouffer over the first six and the later three cohorts
za = hl.set_index("cohort").z_coladj
N["h_loxl4_zadj_first6"] = r(za.iloc[:len(FIRST)].sum() / np.sqrt(len(FIRST)), 1)
N["h_loxl4_zadj_later3"] = r(za.iloc[len(FIRST):].sum() / np.sqrt(len(LATER)), 1)
# GSE49541 and GSE213621 come from the same Duke laboratory and may share patients: later cohorts without GSE49541
zl = hl.set_index("cohort").z.iloc[len(FIRST):].drop("GSE49541")
N["h_loxl4_z_later_wo_gse49541"] = r(zl.sum() / np.sqrt(len(zl)), 1)
N["h_loxl4_zadj_later_wo_gse49541"] = r(za.iloc[len(FIRST):].drop("GSE49541").sum() / np.sqrt(len(zl)), 1)
for g in ["LOXL1", "LOXL2", "LOX", "LOXL3"]:
    N[f"h_{g.lower()}_ratio_med"] = r(fg.loc[g, "H_ratio_med"], 2)
lxp = lx[lx.primary]
N["h_loxl4_top_ratio_n"] = int((lxp.top_ratio == "LOXL4").sum())
N["h_loxl1_top_ratio_n"] = int((lxp.top_ratio == "LOXL1").sum())
N["h_loxl2_top_ratio_n"] = int((lxp.top_ratio == "LOXL2").sum())
lxf = lx[~lx.primary]
N["h_fib_n"] = int(len(lxf)) + len(FIB_PRIMARY)
fib_rows = pd.concat([lxf, lxp[lxp.cohort.isin(FIB_PRIMARY)]])
N["h_fib_loxl1_top_n"] = int((fib_rows.top_ratio == "LOXL1").sum())

# ---- mouse models
N["m_n_models"] = len(mc)
N["m_col_lfc_min"] = r(mc.collagen_lfc.min(), 2)
N["m_col_lfc_max"] = r(mc.collagen_lfc.max(), 2)
N["m_col_fold_min"] = r(2 ** mc.collagen_lfc.min(), 1)
N["m_col_fold_max"] = r(2 ** mc.collagen_lfc.max(), 0)
N["m_loxl4_ratio_med"] = r(L.M_ratio_med, 3)
N["m_loxl4_slope_med"] = r(L.M_slope_med, 3)
N["m_loxl4_z7"] = r(L.M7_stouffer, 2)
N["m_loxl4_n_up"] = int(L.M_n_up)
ml = mp[mp.gene == "Loxl4"].set_index("model")
N["m_gan1_loxl4_lfc"] = r(ml.loc["GAN1_GSE301751", "lfc"], 2)
N["m_gan2_loxl4_lfc"] = r(ml.loc["GAN2_GSE310507", "lfc"], 2)
N["m_gan1_col_lfc"] = r(mc.set_index("model").loc["GAN1_GSE301751", "collagen_lfc"], 2)
N["m_gan1_col_fold"] = r(2 ** mc.set_index("model").loc["GAN1_GSE301751", "collagen_lfc"], 0)
mlx = mp[mp.gene == "Loxl2"].set_index("model")
N["m_gan1_loxl2_lfc"] = r(mlx.loc["GAN1_GSE301751", "lfc"], 2)
for g in ["Loxl1", "Loxl2", "Lox", "Loxl3"]:
    N[f"m_{g.lower()}_ratio_med"] = r(fg.loc[g.upper(), "M_ratio_med"], 2)
fib = vm[vm.fibrotic].model
v4 = vp[(vp.gene == "Loxl4") & vp.model.isin(fib)].set_index("model")
N["v_n_models"] = int(len(vm))
N["v_n_fibrotic"] = int(len(fib))
N["m_all_models"] = int(len(mc) + len(fib))
N["v_loxl4_ratio_med"] = r(L.V_ratio_med, 3)
N["v_loxl4_up_n"] = int(((v4.padj < 0.05) & (v4.lfc > 0)).sum())
N["v_loxl4_down_n"] = int(((v4.padj < 0.05) & (v4.lfc < 0)).sum())
amln24 = v4.loc[[m for m in v4.index if "AMLN" in m and "24W" in m]]
N["v_amln24_n"] = int(len(amln24))
N["v_amln24_lfc_min"] = r(amln24.lfc.min(), 1)
N["v_amln24_lfc_max"] = r(amln24.lfc.max(), 1)
amln = v4.loc[[m for m in v4.index if "AMLN" in m]]
N["v_amln_n"] = int(len(amln))
N["v_amln_up_n"] = int(((amln.padj < 0.05) & (amln.lfc > 0)).sum())
amln36 = v4.loc[[m for m in v4.index if "AMLN" in m and "36W" in m]]
N["v_amln36_loxl4_lfc"] = r(amln36.lfc.iloc[0], 2)
# GSE119340 (label dietNASH) fed the AMLN diet (D09100301)
N["m_amln_loxl4_lfc"] = r(ml.loc["dietNASH_GSE119340", "lfc"], 2)
N["m_amln_loxl4_ratio"] = r(ml.loc["dietNASH_GSE119340", "ratio_col"], 2)
# the two rebuilt models in which Loxl4 fell (log2 fold change, shown as a positive fall on the page)
N["m_mcd_loxl4_fall"] = r(-ml.loc["MCD_GSE156918", "lfc"], 2)
N["m_ccl4_loxl4_fall"] = r(-ml.loc["WDCCl4_GSE99010", "lfc"], 2)
gan = v4.loc[[m for m in v4.index if "GAN" in m]]
N["v_gan_n"] = int(len(gan))
N["v_gan_sig_n"] = int((gan.padj < 0.05).sum())

# ---- genome-wide background
N["bg_n_orthologs"] = int(L.n_eligible)
N["bg_loxl4_rank"] = int(L.rank_gap_slope)
N["bg_loxl4_n_larger"] = int(L.rank_gap_slope) - 1
N["bg_loxl4_frac"] = pct(L.bg_gap_slope, 2)
N["bg_loxl4_frac_1d"] = pct(L.bg_gap_slope, 1)
N["bg_loxl4_rank_vacca"] = int(L.rank_gap_ratio_vacca)
N["bg_loxl4_frac_vacca"] = pct(L.bg_gap_ratio_vacca, 1)
N["h_loxl4_gap_slope"] = r(L.gap_slope, 2)
for g in ["DDR1", "PDE1B", "FLT4", "CYSLTR1", "ROCK2", "LOXL2"]:
    N[f"bg_{g.lower()}_frac"] = pct(fg.loc[g, "bg_gap_slope"], 1)
    N[f"h_{g.lower()}_ratio_med"] = r(fg.loc[g, "H_ratio_med"], 2)
    N[f"m_{g.lower()}_ratio_med"] = r(fg.loc[g, "M_ratio_med"], 2)

# ---- single cell
def frac(species, lineage, cond, gene_):
    row = sc[(sc.species == species) & (sc.lineage == lineage) & (sc.cond == cond)].iloc[0]
    return row[f"frac_{gene_}"], int(row.n_cells), int(row.n_samples)


for lin in ["cholangiocyte", "hepatocyte", "mesenchyme", "endothelial"]:
    for cond in ["cirrhotic", "healthy"]:
        f, n, s = frac("human", lin, cond, "LOXL4")
        N[f"sc_h_{lin}_{cond}_loxl4"] = pct(f, 1)
        N[f"sc_h_{lin}_{cond}_n"] = n
for lin in ["mesenchyme", "cholangiocyte", "endothelial"]:
    for cond in ["NASH", "chow"]:
        f, n, s = frac("mouse", lin, cond, "Loxl4")
        N[f"sc_m_{lin}_{cond}_loxl4"] = pct(f, 1)
        N[f"sc_m_{lin}_{cond}_n"] = n
N["sc_h_n_healthy"] = int(sc[(sc.species == "human") & (sc.cond == "healthy")].n_samples.max())
N["sc_h_n_cirrhotic"] = int(sc[(sc.species == "human") & (sc.cond == "cirrhotic")].n_samples.max())
N["sc_m_n_chow"] = int(sc[(sc.species == "mouse") & (sc.cond == "chow")].n_samples.max())
N["sc_m_n_nash"] = int(sc[(sc.species == "mouse") & (sc.cond == "NASH")].n_samples.max())
N["sc_h_cholangio_krt19_cirr"] = pct(frac("human", "cholangiocyte", "cirrhotic", "KRT19")[0], 0)
N["sc_h_cholangio_krt19_healthy"] = pct(frac("human", "cholangiocyte", "healthy", "KRT19")[0], 0)
N["sc_h_mes_col1a1_cirr"] = pct(frac("human", "mesenchyme", "cirrhotic", "COL1A1")[0], 0)
N["sc_h_mes_col1a1_healthy"] = pct(frac("human", "mesenchyme", "healthy", "COL1A1")[0], 0)
N["sc_h_mes_loxl1_cirr"] = pct(frac("human", "mesenchyme", "cirrhotic", "LOXL1")[0], 0)
N["sc_h_mes_loxl1_healthy"] = pct(frac("human", "mesenchyme", "healthy", "LOXL1")[0], 0)
N["sc_h_mes_loxl2_cirr"] = pct(frac("human", "mesenchyme", "cirrhotic", "LOXL2")[0], 1)
N["sc_h_mes_loxl2_healthy"] = pct(frac("human", "mesenchyme", "healthy", "LOXL2")[0], 1)
N["sc_m_mes_col1a1_nash"] = pct(frac("mouse", "mesenchyme", "NASH", "Col1a1")[0], 0)
N["sc_m_mes_col1a1_chow"] = pct(frac("mouse", "mesenchyme", "chow", "Col1a1")[0], 0)
N["sc_m_mes_loxl1_nash"] = pct(frac("mouse", "mesenchyme", "NASH", "Loxl1")[0], 0)
N["sc_m_mes_loxl1_chow"] = pct(frac("mouse", "mesenchyme", "chow", "Loxl1")[0], 0)
N["sc_m_mes_loxl2_nash"] = pct(frac("mouse", "mesenchyme", "NASH", "Loxl2")[0], 0)
N["sc_m_mes_loxl2_chow"] = pct(frac("mouse", "mesenchyme", "chow", "Loxl2")[0], 0)

with open(AN / "numbers.json", "w") as fh:
    json.dump(dict(sorted(N.items())), fh, indent=1)
print(json.dumps(dict(sorted(N.items())), indent=1))
