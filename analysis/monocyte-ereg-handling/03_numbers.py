"""numbers.json and the summary tables behind the page, from results/ only.

    python3 analysis/monocyte-ereg-handling/03_numbers.py
"""
import json

import numpy as np
import pandas as pd

from common import AN, RES


def r(x, d=4):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else round(float(x), d)


N = {}

# ---------------- bulk ----------------
hs = pd.read_csv(RES / "haemopedia_samples.tsv", sep="\t")
hum = hs[hs.species == "human"].ereg
mou = hs[hs.species == "mouse"]
mm = mou.groupby("cell_type").ereg.median()
N["haemopedia"] = {"human_mono_median_rpkm": r(hum.median(), 2), "human_mono_min_rpkm": r(hum.min(), 1),
                   "human_mono_max_rpkm": r(hum.max(), 1), "human_mono_n": int(len(hum)),
                   "mouse_monopb_tpm": r(mm["MonoPB"], 2), "mouse_monobm_tpm": r(mm["MonoBM"], 2),
                   "mouse_infmono_tpm": r(mm["InfMono"], 2), "mouse_mac_tpm": r(mm["Mac"], 2),
                   "mouse_max_tpm": r(mou.ereg.max(), 2), "mouse_n_samples": int(len(mou)),
                   "mouse_n_cell_types": int(mou.cell_type.nunique())}
im = pd.read_csv(RES / "immgen_ereg.tsv", sep="\t", index_col=0)
mono = im[im.index.str.startswith("Mo.")]
mac = im[im.index.str.startswith("MF.")]
N["immgen"] = {"ly6chi_blood_cpm": r(im.loc["Mo.6C+II-.Bl", "ereg_cpm"], 2),
               "ly6clo_blood_cpm": r(im.loc["Mo.6C-II-.Bl", "ereg_cpm"], 2),
               "monocyte_max_cpm": r(mono.ereg_cpm.max(), 2), "macrophage_max_cpm": r(mac.ereg_cpm.max(), 2),
               "n_monocyte_populations": int(len(mono)), "n_macrophage_populations": int(len(mac)),
               "top_population": str(im.index[0]), "top_cpm": r(im.ereg_cpm.iloc[0], 2), "n_populations": int(len(im))}
S = pd.read_csv(RES / "sorted_monocytes.tsv", sep="\t", index_col=0)
N["sorted"] = {g: {c: r(S.loc[g, c], 2) for c in S.columns} for g in S.index}
mo = pd.read_csv(RES / "monaco_over_hpa.tsv", sep="\t", index_col=0)
N["monaco_over_hpa"] = {"n_genes": int(len(mo)), "ereg_rank": int(mo.loc["EREG", "rank"]),
                        "ereg_top_pct": r(100 * mo.loc["EREG", "rank"] / len(mo), 2),
                        "ereg_log2_ratio": r(mo.loc["EREG", "log2_ratio"], 2),
                        "ereg_fold": r(2 ** mo.loc["EREG", "log2_ratio"], 0),
                        "top10": mo.index[:10].tolist(),
                        "cd14_log2_ratio": r(mo.loc["CD14", "log2_ratio"], 2), "cd4_log2_ratio": r(mo.loc["CD4", "log2_ratio"], 2)}
W = pd.read_csv(RES / "wholeblood_expectation.tsv", sep="\t")
med = W.groupby(["source", "gene"]).observed_over_expected.median().unstack()
N["wholeblood"] = {"ereg_tpm": r(W[W.gene == "EREG"].wb_gene.iloc[0], 3),
                   "ereg_obs_exp": {s: r(med.loc[s, "EREG"], 3) for s in med.index},
                   "cd4_obs_exp": {s: r(med.loc[s, "CD4"], 3) for s in med.index},
                   "ereg_obs_exp_pct": {s: r(100 * med.loc[s, "EREG"], 1) for s in med.index},
                   "cd4_obs_exp_pct": {s: r(100 * med.loc[s, "CD4"], 1) for s in med.index},
                   "ereg_pct_min": r(100 * med["EREG"].min(), 1), "ereg_pct_max": r(100 * med["EREG"].max(), 1),
                   "cd4_pct_min": r(100 * med["CD4"].min(), 1), "cd4_pct_max": r(100 * med["CD4"].max(), 1)}
# single markers: the range over all resource-marker pairs, and EREG relative to CD4 for the same resource and marker
# (the marker term cancels, so the ratio is the same for every marker of a resource)
one = W.pivot_table(index=["source", "marker"], columns="gene", values="observed_over_expected")
rel = 100 * one["EREG"] / one["CD4"]
N["wholeblood"].update({"ereg_marker_pct_min": r(100 * one["EREG"].min(), 1),
                        "ereg_marker_pct_max": r(100 * one["EREG"].max(), 1),
                        "cd4_marker_pct_min": r(100 * one["CD4"].min(), 1),
                        "cd4_marker_pct_max": r(100 * one["CD4"].max(), 1),
                        "ereg_over_cd4_pct": {s: r(x.mean(), 1) for s, x in rel.groupby(level="source")},
                        "ereg_over_cd4_pct_min": r(rel.min(), 0), "ereg_over_cd4_pct_max": r(rel.max(), 0)})

# ---------------- single cell: detection per dataset ----------------
def summ(label):
    return pd.read_csv(RES / f"sc_{label}_summary.tsv", sep="\t", keep_default_na=False, na_values=[""])


def pooled(df, mask, gene):
    d = df[mask]
    n = int(d.n.sum())
    pos = float((d[f"F_{gene}"] * d.n).sum())
    return {"n": n, "pos": int(round(pos)), "pct": r(100 * pos / n, 1) if n else None,
            "frac": r(pos / n, 4) if n else None}


sc = {}
g = summ("guilliams")
sc["guilliams_monocyte"] = pooled(g, g.cell_type == "monocyte", "EREG")
sc["guilliams_macrophage"] = pooled(g, g.cell_type == "macrophage", "EREG")
t = summ("ts")
t10 = t.assay.str.startswith("10x")
sc["ts_lung_classical_monocyte"] = pooled(t, (t.cell_type == "classical monocyte") & (t.tissue == "lung") & t10, "EREG")
sc["ts_blood_classical_monocyte"] = pooled(t, (t.cell_type == "classical monocyte") & (t.tissue == "blood") & t10, "EREG")
sc["ts_all_classical_monocyte"] = pooled(t, (t.cell_type == "classical monocyte") & t10, "EREG")
tl = t[(t.cell_type == "classical monocyte") & (t.tissue == "lung") & t10]
if len(tl) != 1:
    raise SystemExit("expected one 10x row for Tabula Sapiens lung classical monocytes")
sc["ts_lung_classical_monocyte"]["n_donors"] = int(tl.n_donors.iloc[0])
o = summ("onek1k")
sc["onek1k_cd14"] = pooled(o, o.cell_type == "CD14 Mono", "EREG")
sc["onek1k_cd16"] = pooled(o, o.cell_type == "CD16 Mono", "EREG")
a = summ("aida")
sc["aida_cd14"] = pooled(a, a.cell_type == "CD14+_Monocyte", "EREG")
sc["aida_cd16"] = pooled(a, a.cell_type == "CD16+_Monocyte", "EREG")
for c in sorted(a.Country.unique()):
    sc[f"aida_cd14_{c}"] = pooled(a, (a.cell_type == "CD14+_Monocyte") & (a.Country == c), "EREG")
    sc[f"aida_cd14_{c}"]["median_total"] = r(a[(a.cell_type == "CD14+_Monocyte") & (a.Country == c)].median_total.iloc[0], 0)
m10 = summ("tms10x")
mss = summ("tmsss2")
sc["tms10x_lung_classical_monocyte"] = pooled(m10, (m10.cell_type == "classical monocyte") & (m10.tissue == "lung"), "EREG")
sc["tms10x_marrow_monocyte"] = pooled(m10, (m10.cell_type == "monocyte") & (m10.tissue == "bone marrow"), "EREG")
sc["tmsss2_heart_monocyte"] = pooled(mss, (mss.cell_type == "monocyte") & (mss.tissue == "heart"), "EREG")
# mouse monocyte groups with at least 100 cells: stress genes on, Ereg off
mono_m = pd.concat([m10.assign(platform="10x"), mss.assign(platform="Smart-seq2")])
mono_m = mono_m[mono_m.cell_type.str.contains("monocyte") & ~mono_m.cell_type.str.contains("progenitor|promonocyte")
                & (mono_m.n >= 100)].copy()
mono_m.sort_values(["platform", "tissue", "cell_type"]).to_csv(RES / "mouse_monocyte_groups.tsv", sep="\t", index=False)
N["mouse_monocyte_groups"] = {"n_groups": int(len(mono_m)), "n_cells": int(mono_m.n.sum()),
                              "ereg_pos": int(round(float((mono_m.F_EREG * mono_m.n).sum()))),
                              "ereg_max_pct": r(100 * mono_m.F_EREG.max(), 1),
                              "fos_min_pct": r(100 * mono_m.F_FOS.min(), 0), "fos_max_pct": r(100 * mono_m.F_FOS.max(), 0),
                              "il1b_min_pct": r(100 * mono_m.F_IL1B.min(), 0), "il1b_max_pct": r(100 * mono_m.F_IL1B.max(), 0)}
# human monocyte immediate-early detection, for comparison
hmono = pd.concat([o[o.cell_type == "CD14 Mono"], a[a.cell_type == "CD14+_Monocyte"], g[g.cell_type == "monocyte"]])
N["human_monocyte_fos_pct"] = {k: pooled(v[0], v[1], "FOS")["pct"] for k, v in {
    "onek1k": (o, o.cell_type == "CD14 Mono"), "aida": (a, a.cell_type == "CD14+_Monocyte"),
    "guilliams": (g, g.cell_type == "monocyte")}.items()}
# mouse positive controls: cell types where Ereg is detected
pcs = pd.concat([m10.assign(platform="10x"), mss.assign(platform="Smart-seq2")])
pcs = pcs[pcs.n >= 100].sort_values("F_EREG", ascending=False).head(10)
pcs.to_csv(RES / "mouse_ereg_top_groups.tsv", sep="\t", index=False)
N["mouse_positive_control"] = {
    "bladder_10x": pooled(m10, (m10.cell_type == "bladder cell") & (m10.tissue == "bladder lumen"), "EREG"),
    "bladder_ss2": pooled(mss, (mss.cell_type == "bladder cell") & (mss.tissue == "bladder lumen"), "EREG"),
    "tongue_keratinocyte_10x": pooled(m10, (m10.cell_type == "keratinocyte") & (m10.tissue == "tongue"), "EREG"),
    "mammary_basal_ss2": pooled(mss, (mss.cell_type == "basal cell") & (mss.tissue == "mammary gland"), "EREG")}
N["sc"] = sc

# ---------------- single cell: EREG and the activation program within human monocytes ----------------
# computed from the per-cell tables by 01_singlecell.py (results/activation_summary.json, activation_quartiles.tsv, and
# activation_donors.tsv)
N["activation"] = json.loads((RES / "activation_summary.json").read_text())

json.dump(N, open(AN / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
