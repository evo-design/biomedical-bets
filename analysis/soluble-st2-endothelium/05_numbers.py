"""Collect every number shown on the page into numbers.json (rounded as displayed)."""
import json

import pandas as pd
from scipy.stats import mannwhitneyu

from common import AN, RES

r1 = lambda x: round(float(x), 1)  # noqa: E731
pct = lambda x, d=1: round(100 * float(x), d)  # noqa: E731

gm = pd.read_csv(RES / "gtex_gene_medians.tsv", sep="\t", index_col=0)
iso = pd.read_csv(RES / "gtex_isoforms.tsv", sep="\t", index_col=0)
b1 = pd.read_csv(RES / "bulk_gtex_tms.tsv", sep="\t").set_index(["species", "tissue"])
b2 = pd.read_csv(RES / "bulk_bgee.tsv", sep="\t")
key = pd.read_csv(RES / "sc_key.tsv", sep="\t").set_index(["cl", "species"])
ds = pd.read_csv(RES / "sc_datasets.tsv", sep="\t")
mast = pd.read_csv(RES / "sc_mast_mouse.tsv", sep="\t")
hardy = pd.read_csv(RES / "gtex_hardy.tsv", sep="\t").set_index(["tissue", "gene", "stratum"])

N = {}
N["gtex"] = {
    "lung_il1rl1_tpm": r1(gm.loc["Lung", "IL1RL1"]), "kidney_il1rl1_tpm": r1(gm.loc["Kidney_Cortex", "IL1RL1"]),
    "lung_il18r1_tpm": r1(gm.loc["Lung", "IL18R1"]), "kidney_il18r1_tpm": r1(gm.loc["Kidney_Cortex", "IL18R1"]),
    "n_lung": int(hardy.loc[("Lung", "IL1RL1", "all"), "n"]),
    "n_kidney": int(hardy.loc[("Kidney - Cortex", "IL1RL1", "all"), "n"]),
}
N["isoforms"] = {
    "lung_non_st2l_pct": pct(iso.loc["Lung", "non_st2l_share"]),
    "kidney_non_st2l_pct": pct(iso.loc["Kidney_Cortex", "non_st2l_share"]),
    "lung_st2l_pct": pct(iso.loc["Lung", "st2l_share"]), "kidney_st2l_pct": pct(iso.loc["Kidney_Cortex", "st2l_share"]),
    "lung_soluble_coding_pct": round(100 * iso.loc["Lung", "soluble_coding_share"]),
    "kidney_soluble_coding_pct": round(100 * iso.loc["Kidney_Cortex", "soluble_coding_share"]),
    "lung_jx_st2l_pct": pct(iso.loc["Lung", "jx_st2l_frac"], 2),
    "kidney_jx_st2l_pct": pct(iso.loc["Kidney_Cortex", "jx_st2l_frac"], 2),
    "lung_jx_shared_reads": float(iso.loc["Lung", "jx_shared"]), "lung_jx_st2l_reads": float(iso.loc["Lung", "jx_st2l"]),
    "kidney_jx_shared_reads": float(iso.loc["Kidney_Cortex", "jx_shared"]),
    "kidney_jx_st2l_reads": float(iso.loc["Kidney_Cortex", "jx_st2l"]),
    "lung_jx_st2l_down_max_pct": pct(iso.loc["Lung", "jx_st2l_down_max_frac"]),
    "whole_blood_st2l_pct": pct(iso.loc["Whole_Blood", "st2l_share"]),
    "spleen_st2l_pct": pct(iso.loc["Spleen", "st2l_share"]),
    "skin_st2l_pct": pct(iso.loc["Skin_Not_Sun_Exposed_Suprapubic", "st2l_share"]),
    "max_other_st2l_pct": pct(iso.drop(["Lung", "Kidney_Cortex"])["st2l_share"].max()),
}
fold_l = b1.loc[("human", "lung"), "IL1RL1_per_CDH5"] / b1.loc[("mouse", "lung"), "IL1RL1_per_CDH5"]
fold_k = b1.loc[("human", "kidney"), "IL1RL1_per_CDH5"] / b1.loc[("mouse", "kidney"), "IL1RL1_per_CDH5"]
N["bulk_gtex_tms"] = {
    "human_lung_per_cdh5": round(b1.loc[("human", "lung"), "IL1RL1_per_CDH5"], 2),
    "human_kidney_per_cdh5": round(b1.loc[("human", "kidney"), "IL1RL1_per_CDH5"], 2),
    "mouse_lung_per_cdh5": round(b1.loc[("mouse", "lung"), "IL1RL1_per_CDH5"], 3),
    "mouse_kidney_per_cdh5": round(b1.loc[("mouse", "kidney"), "IL1RL1_per_CDH5"], 3),
    "fold_lung": round(fold_l), "fold_kidney": round(fold_k),
    "mouse_lung_cpm": round(b1.loc[("mouse", "lung"), "IL1RL1"], 2),
    "mouse_kidney_cpm": round(b1.loc[("mouse", "kidney"), "IL1RL1"], 2),
    "mouse_lung_il18r1_cpm": r1(b1.loc[("mouse", "lung"), "IL18R1"]),
    # IL18R1 relative to CDH5, human over mouse lung (control: the neighboring gene differs little)
    "fold_lung_il18r1_per_cdh5": r1((b1.loc[("human", "lung"), "IL18R1"] / b1.loc[("human", "lung"), "CDH5"])
                                    / (b1.loc[("mouse", "lung"), "IL18R1"] / b1.loc[("mouse", "lung"), "CDH5"])),
    "n_mouse_lung": int(b1.loc[("mouse", "lung"), "n"]), "n_mouse_kidney": int(b1.loc[("mouse", "kidney"), "n"]),
}
bg, med = {}, {}
for (sp, tis), d in b2.groupby(["species", "tissue"]):
    k = {"Homo_sapiens": "human", "Mus_musculus": "mouse", "Rattus_norvegicus": "rat", "Macaca_mulatta": "macaque"}[sp]
    med[(k, tis)] = float(d.IL1RL1_per_CDH5.median())
    bg[f"{k}_{tis}_per_cdh5_median"] = round(med[(k, tis)], 4)
    bg[f"{k}_{tis}_tpm_min"] = r1(d.IL1RL1.min())
    bg[f"{k}_{tis}_tpm_max"] = r1(d.IL1RL1.max())
    bg[f"{k}_{tis}_n"] = int(len(d))
# folds from the unrounded medians
bg["fold_human_macaque_lung"] = round(med[("human", "lung")] / med[("macaque", "lung")])
bg["fold_human_rat_lung"] = round(med[("human", "lung")] / med[("rat", "lung")])
bg["fold_human_mouse_lung"] = round(med[("human", "lung")] / med[("mouse", "lung")])
# the rat lung gap measured against the neighboring gene IL18R1 instead of CDH5 (per-library ratio, medians)
il18 = b2[b2.tissue == "lung"].assign(r=lambda d: d.IL1RL1 / d.IL18R1).groupby("species").r.median()
bg["fold_human_rat_lung_per_il18r1"] = round(float(il18["Homo_sapiens"] / il18["Rattus_norvegicus"]))
N["bulk_bgee"] = bg


def sc(cl, sp):
    r = key.loc[(cl, sp)]
    return {"pct": pct(r.frac), "cells": int(r.cells)}


emb = mast.tissue_id == "UBERON:0000922"
if emb.sum() != 1:
    raise SystemExit("expected one embryonic row in sc_mast_mouse.tsv")
N["single_cell"] = {
    "human_acap": sc("CL:4028003", "human"), "mouse_acap": sc("CL:4028003", "mouse"),
    "human_gcap": sc("CL:4028002", "human"), "mouse_gcap": sc("CL:4028002", "mouse"),
    "human_gec": sc("CL:0002188", "human"), "mouse_gec": sc("CL:0002188", "mouse"),
    "human_lung_mast": sc("CL:0000097", "human"),
    "human_lung_basophil": sc("CL:0000767", "human"), "mouse_lung_basophil": sc("CL:0000767", "mouse"),
    "mouse_mast_pooled": {"pct": pct(mast.positive.sum() / mast.cells.sum()), "cells": int(mast.cells.sum()),
                          "tissues": int(len(mast))},
    # most pooled mouse mast cells come from embryonic tissue (UBERON:0000922); the rest from the other tissues
    "mouse_mast_embryo": {"pct": pct(mast.loc[emb, "positive"].sum() / mast.loc[emb, "cells"].sum()),
                          "cells": int(mast.loc[emb, "cells"].sum())},
    "mouse_mast_other": {"pct": pct(mast.loc[~emb, "positive"].sum() / mast.loc[~emb, "cells"].sum()),
                         "cells": int(mast.loc[~emb, "cells"].sum()),
                         "positive": int(mast.loc[~emb, "positive"].sum()), "tissues": int((~emb).sum())},
}


def dsv(name, cell_type):
    r = ds[(ds.dataset == name) & (ds.cell_type == cell_type)]
    if len(r) != 1:
        raise SystemExit(f"expected one row for {name} / {cell_type}, got {len(r)}")
    return {"pct": pct(r.frac.iloc[0]), "cells": int(r.cells.iloc[0])}


hm = pd.read_csv(RES / "sc_hlca_endothelial_markers.tsv", sep="\t")
# shares from the cell counts (the frac column is stored to 6 significant digits, which can flip a rounding)
N["hlca_markers"] = {f"{r.gene}_{'generic' if r.group.startswith('endothelial cell, generic') else 'capillary'}_pct":
                     pct(r.positive / r.cells) for r in hm.itertuples()}
N["datasets"] = {
    "lungmap_acap": dsv("LungMAP CellRef", "alveolar capillary type 2 endothelial cell"),
    "lungmap_gcap": dsv("LungMAP CellRef", "alveolar capillary type 1 endothelial cell"),
    "ts_lung_capillary": dsv("Tabula Sapiens", "capillary endothelial cell"),
    "hlca_capillary": dsv("Human Lung Cell Atlas (surgical, 10x)", "capillary endothelial cell"),
    "hlca_generic_endothelial": dsv("Human Lung Cell Atlas (surgical, 10x)", "endothelial cell, generic label only"),
    "mature_kidney_gec": dsv("Mature kidney (deceased donors)", "glomerular endothelial cell"),
    "kpmp_ec": dsv("Adult human kidney v1.5", "endothelial cell"),
    "living_donor_ec": dsv("Living donor kidney", "kidney capillary endothelial cell"),
    "normal_kidney_ec": dsv("Normal adult kidney", "endothelial cell"),
    "mouse_lung_dev_capillary": dsv("Murine lung development", "capillary endothelial cell"),
    "mouse_kidney_gec": dsv("Healthy mouse kidney", "glomerular endothelial cell"),
}


def hv(tis, s):
    r = hardy.loc[(tis, "IL1RL1", s)]
    out = {"median": r1(r["median"]), "n": int(r["n"])}
    if s in ("fast", "slow"):
        out["p"] = round(float(r.mw_p_vs_ventilator), 2)
    return out


N["hardy"] = {f"{t}_{s}": hv(T, s) for t, T in [("lung", "Lung"), ("kidney", "Kidney - Cortex")]
              for s in ["ventilator", "fast", "slow"]}
# lung samples whose donor has no Hardy score (left out of the strata)
_smp = pd.read_csv(RES / "gtex_lung_kidney_samples.tsv", sep="\t")
N["hardy"]["lung_unknown_n"] = int(((_smp.tissue == "Lung") & (_smp.stratum == "unknown")).sum())

# lung IL1RL1 relative to CDH5 by circumstance of death: CDH5 is lower in ventilator cases, so the ratio is higher there
smp = pd.read_csv(RES / "gtex_lung_kidney_samples.tsv", sep="\t")
lung = smp[smp.tissue == "Lung"].assign(ratio=lambda d: d.IL1RL1 / d.CDH5)
rom = lambda d: float(d.IL1RL1.median() / d.CDH5.median())  # noqa: E731
vent, fast, slow = (lung[lung.stratum == s] for s in ["ventilator", "fast", "slow"])
mouse_lung = b1.loc[("mouse", "lung"), "IL1RL1_per_CDH5"]
N["hardy_per_cdh5"] = {
    "lung_ventilator": round(rom(vent), 2), "lung_fast": round(rom(fast), 2), "lung_slow": round(rom(slow), 2),
    "lung_fast_p": float(f"{mannwhitneyu(fast.ratio, vent.ratio).pvalue:.1e}"),
    "lung_slow_p": round(float(mannwhitneyu(slow.ratio, vent.ratio).pvalue), 3),
    "fold_lung_fast_vs_mouse": round(rom(fast) / mouse_lung),
    "fold_lung_slow_vs_mouse": round(rom(slow) / mouse_lung),
}

(AN / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps(N, indent=1, sort_keys=True))
