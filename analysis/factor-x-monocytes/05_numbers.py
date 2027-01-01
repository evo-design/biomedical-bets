"""Summary tables and numbers.json (every number shown on the page) from the results/*.tsv tables of steps 01-04.

    python3 analysis/factor-x-monocytes/05_numbers.py

Writes results/fig_groups.tsv (pooled groups drawn in Fig. 1), results/fig_donors.tsv (the same groups per donor,
patient, mouse pool, or replicate), and numbers.json.
"""
import json

import pandas as pd

from common import AN, MIN_CELLS, RES, log

N = {}
groups, donors = [], []


def rd(name):
    return pd.read_csv(RES / name, sep="\t")


def r(x, k=4):
    return float(round(float(x), k))


def frac(n, k):
    return {"n_cells": int(n), "n_f10": int(k), "fraction": r(k / n), "pct": r(100 * k / n, 1),
            "pct2": r(100 * k / n, 2)}


def marker_share(sub, genes):
    return {f"pct_{g}": r(100 * sub[f"n_{g}"].sum() / sub.n_cells.sum(), 1) for g in genes}


def add(key, panel, species, study, label, sub, donor_col=None, genes=()):
    """Pool the rows of `sub` into one group; keep per-donor shares for donors with at least 20 cells."""
    n, k = int(sub.n_cells.sum()), int(sub.n_F10.sum())
    if n < MIN_CELLS:
        raise SystemExit(f"{key}: only {n} cells")
    rec = frac(n, k) | marker_share(sub, genes)
    if donor_col is not None:
        d = sub.groupby(donor_col).agg(n_cells=("n_cells", "sum"), n_pos=("n_F10", "sum")).reset_index()
        rec["n_donors"] = int(len(d))
        dd = d[d.n_cells >= 20]
        for x in dd.itertuples():
            donors.append({"key": key, "donor": str(getattr(x, donor_col)), "n_cells": int(x.n_cells),
                           "n_f10": int(x.n_pos), "fraction": x.n_pos / x.n_cells})
        if len(dd):
            rec["donor_min_pct"] = r(100 * (dd.n_pos / dd.n_cells).min(), 2)
            rec["donor_max_pct"] = r(100 * (dd.n_pos / dd.n_cells).max(), 2)
    N[key] = rec
    groups.append({"key": key, "panel": panel, "species": species, "study": study, "label": label} | rec)
    return rec


# ---------------------------------------------------------------- A: blood monocytes, single cell
ts = rd("cells_ts.tsv")
ts3 = ts[ts.assay == "10x 3' v3"]
s = ts3[(ts3.tissue == "blood") & ts3.cell_type.str.contains("monocyte")]
add("hs_ts_blood_monocyte", "A", "human", "Tabula Sapiens", "Blood monocytes", s, "donor_id", ["CD14"])
tl = rd("cells_hs_lung.tsv")
MONO = ["classical monocyte", "non-classical monocyte", "intermediate monocyte", "monocyte"]
add("hs_trav_blood_monocyte", "A", "human", "Travaglini 2020", "Blood monocytes",
    tl[(tl.tissue == "blood") & tl.cell_type.isin(MONO)], "donor_id", ["CD14"])
add("hs_trav_lung_monocyte", "A", "human", "Travaglini 2020", "Lung monocytes",
    tl[(tl.tissue == "lung") & tl.cell_type.isin(MONO)], "donor_id", ["CD14"])
zh = rd("zilionis_human_groups.tsv")
add("hs_zil_blood_monocyte", "A", "human", "Zilionis 2019", "Blood monocytes", zh[zh.major == "bMonocytes"], "donor",
    ["CD14"])
mb = rd("cells_mm_blood_organs.tsv")
mb = mb[mb.disease == "normal"]  # the sham-operated controls of the heart injury study
if set(mb.surgery) != {"sham"}:
    raise SystemExit("the normal arm is no longer the sham-operated arm")
add("mm_mi_blood_monocyte", "A", "mouse", "Cortada 2024", "Blood monocytes",
    mb[(mb.tissue == "blood") & (mb.cell_type == "monocyte")], "donor_id", ["Cd14"])
add("mm_mi_blood_tcell", "A", "mouse", "Cortada 2024", "Blood T cells (background)",
    mb[(mb.tissue == "blood") & (mb.cell_type == "T cell")], "donor_id")
s = mb[(mb.tissue == "blood") & (mb.cell_type == "B cell")]
N["mm_mi_blood_bcell"] = frac(s.n_cells.sum(), s.n_F10.sum())
# The pools contribute unequal numbers of monocytes and T cells, so compare the two within each pool as well.
bl = mb[mb.tissue == "blood"].groupby(["donor_id", "cell_type"]).agg(n_cells=("n_cells", "sum"), n=("n_F10", "sum"))
wp = {}
for pool in sorted(mb[(mb.tissue == "blood") & (mb.cell_type == "monocyte")].donor_id.unique()):
    m, t = bl.loc[(pool, "monocyte")], bl.loc[(pool, "T cell")]
    days = mb[mb.donor_id == pool].day.unique()
    if len(days) != 1:
        raise SystemExit(f"{pool}: sampled on {len(days)} days")
    wp[pool] = {"day_after_surgery": int(days[0].lstrip("d")), "monocyte_n": int(m.n_cells), "monocyte_pct": r(100 * m.n / m.n_cells, 1), "tcell_n": int(t.n_cells),
                "tcell_pct": r(100 * t.n / t.n_cells, 2), "ratio": r((m.n / m.n_cells) / (t.n / t.n_cells), 1)}
N["mm_mi_blood_within_pool"] = wp
N["mm_mi_blood_within_pool_min_ratio"] = r(min(v["ratio"] for v in wp.values()), 0)
tmax = max(wp, key=lambda k: wp[k]["tcell_n"])
if tmax != min(wp, key=lambda k: wp[k]["monocyte_pct"]):
    raise SystemExit("the pool with most T cells is no longer the pool with the fewest positive monocytes")
N["mm_mi_blood_tcell_share_largest_pool_pct"] = r(100 * wp[tmax]["tcell_n"] / sum(v["tcell_n"] for v in wp.values()), 1)
s = mb[(mb.tissue == "liver") & (mb.cell_type == "hepatocyte")]
N["mm_mi_liver_hepatocyte"] = frac(s.n_cells.sum(), s.n_F10.sum())
s = mb[(mb.tissue == "blood") & (mb.cell_type == "macrophage")]
N["mm_mi_blood_macrophage_label"] = frac(s.n_cells.sum(), s.n_F10.sum())
s = mb[(mb.tissue == "heart") & (mb.cell_type == "macrophage")]
N["mm_mi_heart_macrophage"] = frac(s.n_cells.sum(), s.n_F10.sum())
# all Tabula Sapiens monocytes and macrophages, and positive controls in the same data
for key, pat in (("hs_ts_all_monocyte", "monocyte"), ("hs_ts_all_macrophage", "^macrophage$")):
    s = ts3[ts3.cell_type.str.contains(pat)]
    N[key] = frac(s.n_cells.sum(), s.n_F10.sum())
for key, ct in (("hs_ts_hepatocyte", "hepatocyte"), ("hs_ts_fibroblast", "fibroblast"), ("hs_ts_pericyte", "pericyte")):
    s = ts3[ts3.cell_type == ct]
    N[key] = frac(s.n_cells.sum(), s.n_F10.sum())
mt = ts3[ts3.cell_type.str.contains("monocyte|^macrophage$")].groupby(["tissue", "cell_type"]).agg(
    n_cells=("n_cells", "sum"), n=("n_F10", "sum")).reset_index()
mt = mt[mt.n_cells >= MIN_CELLS]
top = mt.loc[(mt.n / mt.n_cells).idxmax()]
N["hs_ts_myeloid_groups"] = {"n_groups": int(len(mt)), "n_above_5pct": int(((mt.n / mt.n_cells) > 0.05).sum()),
                             "max_pct": r(100 * top.n / top.n_cells, 1), "max_tissue": top.tissue,
                             "max_cell_type": top.cell_type, "max_n_cells": int(top.n_cells),
                             "above_5pct": [{"tissue": t.tissue, "cell_type": t.cell_type, "n_cells": int(t.n_cells),
                                             "pct": r(100 * t.n / t.n_cells, 1)}
                                            for t in mt[(mt.n / mt.n_cells) > 0.05].itertuples()]}
mo = ts3[ts3.cell_type.str.contains("monocyte")].groupby(["tissue", "cell_type"]).agg(
    n_cells=("n_cells", "sum"), n=("n_F10", "sum"), col=("n_COL1A2", "sum")).reset_index()
mo = mo[mo.n_cells >= MIN_CELLS]
hi = mo[(mo.n / mo.n_cells) > 0.015].sort_values(["tissue", "cell_type"])
N["hs_ts_monocyte_groups"] = {"n_groups": int(len(mo)), "n_above_1p5pct": int(len(hi)),
                              "above_1p5pct": [{"tissue": t.tissue, "cell_type": t.cell_type, "n_cells": int(t.n_cells),
                                                "n_f10": int(t.n), "pct": r(100 * t.n / t.n_cells, 1),
                                                "pct_COL1A2": r(100 * t.col / t.n_cells, 1)} for t in hi.itertuples()]}

# ---------------------------------------------------------------- B: bulk sorted cells
b = rd("bulk_f10_summary.tsv")
bs = rd("bulk_f10_samples.tsv")


def bulk(src, sp, cell, gene="F10"):
    x = b[(b.source == src) & (b.species == sp) & (b.cell == cell) & (b.gene == gene)].iloc[0]
    v = bs[(bs.source == src) & (bs.species == sp) & (bs.cell == cell) & (bs.gene == gene)].value
    return {"median": r(x["median"], 2), "median1": r(x["median"], 1), "median0": r(x["median"], 0),
            "min": r(x["min"], 2), "max": r(x["max"], 2), "max1": r(x["max"], 1), "max3": r(x["max"], 3),
            "n": int(x.n), "n_zero": int((v == 0).sum())}


N["bulk"] = {"haemopedia_human_mono": bulk("Haemopedia", "human", "Mono"),
             "haemopedia_human_nonclassical": bulk("Haemopedia", "human", "MonoNonClassical"),
             "haemopedia_mouse_monopb": bulk("Haemopedia", "mouse", "MonoPB"),
             "haemopedia_mouse_monobm": bulk("Haemopedia", "mouse", "MonoBM"),
             "haemopedia_mouse_infmono": bulk("Haemopedia", "mouse", "InfMono"),
             "haemopedia_mouse_mac": bulk("Haemopedia", "mouse", "Mac"),
             "immgen_mouse_ly6chi": bulk("ImmGen", "mouse", "Mo.6C+II-.Bl"),
             "immgen_mouse_ly6clo": bulk("ImmGen", "mouse", "Mo.6C-II-.Bl"),
             "monaco_human_classical": bulk("Monaco", "human", "C_mono"),
             "monaco_human_intermediate": bulk("Monaco", "human", "I_mono"),
             "monaco_human_nonclassical": bulk("Monaco", "human", "NC_mono"),
             "monaco_human_classical_cd14": bulk("Monaco", "human", "C_mono", "CD14")}

# ---------------------------------------------------------------- C: lung tumors, one laboratory, both species
add("hs_zil_tumor_momacdc", "C", "human", "Zilionis 2019", "Tumor monocytes, macrophages, DCs",
    zh[zh.major == "tMoMacDC"], "donor", ["CD14", "C1QA"])
mac = zh[(zh.major == "tMoMacDC") & zh.minor.str.match(r"tMac\d")]
mf = mac.groupby("minor").agg(n_cells=("n_cells", "sum"), n=("n_F10", "sum"))
N["hs_zil_tumor_mac_subsets"] = {"n_subsets": int(len(mf)), "max_pct": r(100 * (mf.n / mf.n_cells).max(), 2),
                                 "n_cells": int(mf.n_cells.sum())}
add("hs_zil_tumor_fibroblast", "C", "human", "Zilionis 2019", "Tumor fibroblasts (control)",
    zh[zh.major == "Fibroblasts"], "donor")
add("hs_zil_tumor_smc", "C", "human", "Zilionis 2019", "Tumor smooth muscle (control)",
    zh[zh.major == "Smooth muscle cells"], "donor")
zm = rd("zilionis_mouse_groups.tsv")
add("mm_zil_tumor_momacdc", "C", "mouse", "Zilionis 2019", "Tumor-bearing lung monocytes, macrophages, DCs",
    zm[(zm.major == "MoMacDC") & (zm.tissue == "t")], "donor", ["Cd14"])
add("mm_zil_healthy_momacdc", "C", "mouse", "Zilionis 2019", "Healthy lung monocytes, macrophages, DCs",
    zm[(zm.major == "MoMacDC") & (zm.tissue == "h")], "donor", ["Cd14"])
s = zm[zm.major.isin(["B cells", "T cells"])]
N["mm_zil_lymphocyte_background"] = frac(s.n_cells.sum(), s.n_F10.sum())
s = zh[zh.major == "tNeutrophils"]
N["hs_zil_tumor_neutrophil"] = frac(s.n_cells.sum(), s.n_F10.sum())
s = zh[zh.major == "bNeutrophils"]
N["hs_zil_blood_neutrophil"] = frac(s.n_cells.sum(), s.n_F10.sum())
for cond in ("h", "t"):
    s = zm[(zm.major == "Neutrophils") & (zm.tissue == cond)]
    N[f"mm_zil_neutrophil_{cond}"] = frac(s.n_cells.sum(), s.n_F10.sum())

# ---------------------------------------------------------------- D: kidney cancers
rc = rd("rcc_classes.tsv")
rc["key"] = rc["class"].map({"macrophage": "mac", "monocyte": "mono", "fibroblast": "fib",
                             "epithelial/tumor": "tumor", "gate: CD68+ PTPRC+ (C1QA or CD163)+ COL1A2-": "gate"})
N["rcc"] = {}
for x in rc[rc.key.notna()].itertuples():
    N["rcc"][f"{x.sample}_{x.key}"] = frac(x.n_cells, x.n_F10)
cl = rd("rcc_clusters.tsv")
f = cl[(cl["sample"] == "pRCC") & (cl["class"] == "fibroblast") & (cl.n_cells >= MIN_CELLS)]
N["rcc"]["pRCC_fibroblast_clusters"] = {"min_pct": r(100 * f.F_F10.min(), 1), "max_pct": r(100 * f.F_F10.max(), 1),
                                        "n_clusters": int(len(f))}
t = cl[cl["sample"].str.startswith("ccRCC") & (cl["class"] == "epithelial/tumor") & (cl.n_cells >= MIN_CELLS)]
N["rcc"]["ccRCC_tumor_clusters"] = {"min_pct": r(100 * t.F_F10.min(), 1), "max_pct": r(100 * t.F_F10.max(), 1),
                                    "n_clusters": int(len(t))}
m = cl[(cl["class"] == "macrophage") & (cl.n_cells >= MIN_CELLS)]
N["rcc"]["macrophage_clusters_max_pct"] = r(100 * m.F_F10.max(), 1)
ms = m.sort_values(["F_F10", "sample", "cluster"], ascending=[False, True, True])
t = ms.iloc[0]
N["rcc"]["macrophage_cluster_top"] = {"sample": t["sample"], "cluster": int(t.cluster), "n_cells": int(t.n_cells),
                                      **{f"pct_{g}": r(100 * t[f"F_{g}"], 1) for g in ("F10", "CD68", "COL1A2", "CA9", "EPCAM")}}
N["rcc"]["macrophage_clusters_second_pct"] = r(100 * ms.iloc[1].F_F10, 1)
N["rcc"]["n_macrophage_clusters"] = int(len(m))
p = rc[(rc["sample"] == "pRCC") & (rc["class"] == "macrophage")].iloc[0]
N["rcc"]["pRCC_macrophage_col1a2_pct"] = r(100 * p.n_COL1A2 / p.n_cells, 1)

# ---------------------------------------------------------------- E: where F10 sits in lung
lung = tl[tl.tissue == "lung"]
for key, label, cts in (("hs_trav_macrophage", "Macrophages", ["alveolar macrophage", "macrophage"]),
                        ("hs_trav_fibroblast", "Fibroblasts", ["fibroblast", "myofibroblast cell",
                                                               "pulmonary interstitial fibroblast"]),
                        ("hs_trav_smc_pericyte", "Smooth muscle cells and pericytes",
                         ["pericyte", "bronchial smooth muscle cell", "vascular associated smooth muscle cell"])):
    add(key, "E", "human", "Travaglini 2020", label, lung[lung.cell_type.isin(cts)], "donor_id")
s = tl[tl.cell_type.isin(MONO)]
N["hs_trav_monocyte_all"] = frac(s.n_cells.sum(), s.n_F10.sum())
ml = rd("cells_mm_lung.tsv")
ml = ml[ml.development_stage == "early adult stage"]
add("mm_lung_fibroblast", "E", "mouse", "Zepp 2021", "Fibroblasts (mesenchymal cells)",
    ml[ml.cell_type.isin(["mesenchymal stem cell", "mesenchymal cell"])])
add("mm_lung_smc", "E", "mouse", "Zepp 2021", "Smooth muscle cells",
    ml[ml.cell_type.isin(["vascular associated smooth muscle cell", "aortic smooth muscle cell"])])
a = ml.groupby("cell_type").agg(n_cells=("n_cells", "sum"), n=("n_F10", "sum"))
a = a[a.n_cells >= MIN_CELLS]
N["mm_lung_max_cell_type_pct"] = r(100 * (a.n / a.n_cells).max(), 1)
# Hematopoietic cells: too few in adult lung for a group of their own, many in embryonic lung (same dataset and assay)
ma = rd("cells_mm_lung.tsv")
s = ma[(ma.development_stage == "early adult stage") & (ma.cell_type == "hematopoietic cell")]
N["mm_lung_adult_hematopoietic"] = frac(s.n_cells.sum(), s.n_F10.sum())
s = ma[ma.development_stage.isin(["Theiler stage 21", "Theiler stage 23", "Theiler stage 25"])
       & (ma.cell_type == "hematopoietic cell")]
N["mm_lung_embryonic_hematopoietic"] = frac(s.n_cells.sum(), s.n_F10.sum())

pd.DataFrame(groups).to_csv(RES / "fig_groups.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(donors).to_csv(RES / "fig_donors.tsv", sep="\t", index=False, float_format="%.6g")
(AN / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=False, default=str) + "\n")
G = pd.DataFrame(groups)
log(G[["key", "species", "label", "n_cells", "n_f10", "pct2"]].to_string())
log("numbers.json written:", len(json.dumps(N, default=str)), "characters")
