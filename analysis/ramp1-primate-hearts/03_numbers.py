"""Collect every value quoted on the page into numbers.json (rounding happens in the text; values here are exact)."""
import json

import numpy as np
import pandas as pd

from common import AN, RES

cm = pd.read_csv(RES / "cm_adult_heart.tsv", sep="\t")
norm = pd.read_csv(RES / "cm_normalization.tsv", sep="\t").iloc[0]
traj = pd.read_csv(RES / "cm_stage_heart.tsv", sep="\t")
bulk = pd.read_csv(RES / "gtex_tms_rat_heart.tsv", sep="\t").set_index("gene")
comp = pd.read_csv(RES / "composition_heart.tsv", sep="\t").set_index("ratio")
cor = pd.read_csv(RES / "gtex_lv_correlations.tsv", sep="\t").set_index("marker")
br = pd.read_csv(RES / "brawand_heart.tsv", sep="\t")
mk = pd.read_csv(RES / "merkin_bgee_heart.tsv", sep="\t")
hs = pd.read_csv(RES / "sc_human_heart_celltypes.tsv", sep="\t").set_index("cell_type")
hsus = pd.read_csv(RES / "sc_human_heart_celltype_suspension.tsv", sep="\t")
don = pd.read_csv(RES / "sc_human_vcm_donors.tsv", sep="\t")
mm = pd.read_csv(RES / "sc_mouse_heart_celltypes.tsv", sep="\t")
rsc = pd.read_csv(RES / "ratbodymap_scale_check.tsv", sep="\t").iloc[0]

N = {}


def cmv(gene, sp, col="norm_median"):
    return float(cm[(cm.gene == gene) & (cm.species == sp)][col].iloc[0])


# ---------------------------------------------------------------- Cardoso-Moreira
N["cm"] = {
    "n_norm_genes": int(norm.n_norm_genes),
    "n_adult": {sp: int(norm[f"n_adult_{sp}"]) for sp in ["human", "macaque", "rabbit", "mouse", "rat", "opossum"]},
    "RAMP1_norm": {sp: cmv("RAMP1", sp) for sp in ["human", "macaque", "rabbit", "mouse", "rat"]},
    "RAMP1_raw": {sp: cmv("RAMP1", sp, "raw_median") for sp in ["human", "macaque", "rabbit", "mouse", "rat"]},
    "CALCRL_norm": {sp: cmv("CALCRL", sp) for sp in ["human", "macaque", "mouse", "rat"]},
}
N["cm"]["fold_human_mouse"] = N["cm"]["RAMP1_norm"]["human"] / N["cm"]["RAMP1_norm"]["mouse"]
N["cm"]["fold_human_rat"] = N["cm"]["RAMP1_norm"]["human"] / N["cm"]["RAMP1_norm"]["rat"]
N["cm"]["fold_macaque_mouse"] = N["cm"]["RAMP1_norm"]["macaque"] / N["cm"]["RAMP1_norm"]["mouse"]
N["cm"]["fold_macaque_rat"] = N["cm"]["RAMP1_norm"]["macaque"] / N["cm"]["RAMP1_norm"]["rat"]
st = {}
for sp, d in traj.groupby("species"):
    pre = d[~d.adult]
    i = pre.median_rpkm.idxmax()
    st[sp] = {"peak_prenatal_or_juvenile": float(pre.median_rpkm.max()), "peak_stage": str(pre.loc[i, "stage"]),
              "adult_min": float(d[d.adult].median_rpkm.min()), "adult_max": float(d[d.adult].median_rpkm.max())}
N["cm"]["stages"] = st
# lowest stage median at any sampled stage (macaque, rabbit), and the human series from 8 wpc onward
lo = {sp: float(d.median_rpkm.min()) for sp, d in traj.groupby("species")}
N["cm"]["stage_min"] = {sp: lo[sp] for sp in ["macaque", "rabbit"]}
hu = traj[traj.species == "human"].reset_index(drop=True)
wpc = hu.stage.str.extract(r"^(\d+)wpc$")[0].astype(float)
late = hu[(wpc.isna() | (wpc >= 8)) & (hu.stage != "16wpc")]
N["cm"]["human_8wpc_on_excl16"] = [float(late.median_rpkm.min()), float(late.median_rpkm.max())]
N["cm"]["human_16wpc"] = {"median": float(hu.loc[hu.stage == "16wpc", "median_rpkm"].iloc[0]),
                          "n": int(hu.loc[hu.stage == "16wpc", "n"].iloc[0])}
early = hu[wpc.between(4, 6)]
N["cm"]["human_4_6wpc"] = [float(early.median_rpkm.min()), float(early.median_rpkm.max())]
# cardiomyocyte marker TNNT2 in the same adult samples, and RAMP1/TNNT2 ratio folds
N["cm"]["TNNT2_norm"] = {sp: cmv("TNNT2", sp) for sp in ["human", "macaque", "rabbit", "mouse", "rat"]}
N["cm"]["TNNT2_human_over_mouse"] = N["cm"]["TNNT2_norm"]["human"] / N["cm"]["TNNT2_norm"]["mouse"]
N["cm"]["TNNT2_rat_over_human"] = N["cm"]["TNNT2_norm"]["rat"] / N["cm"]["TNNT2_norm"]["human"]
rt = {sp: N["cm"]["RAMP1_norm"][sp] / N["cm"]["TNNT2_norm"][sp] for sp in ["human", "macaque", "mouse", "rat"]}
N["cm"]["RAMP1_TNNT2_fold"] = {"human_mouse": rt["human"] / rt["mouse"], "human_rat": rt["human"] / rt["rat"],
                               "macaque_mouse": rt["macaque"] / rt["mouse"], "macaque_rat": rt["macaque"] / rt["rat"]}

# ---------------------------------------------------------------- GTEx / TMS / rat BodyMap
r = bulk.loc["RAMP1"]
N["gtex_tms"] = {
    "n_gtex": int(r.n_gtex), "n_tms": int(r.n_tms), "n_rat": int(r.n_rat),
    "RAMP1_gtex_raw": float(r.gtex_raw), "RAMP1_tms_raw": float(r.tms_raw),
    "RAMP1_gtex_renorm": float(r.gtex_renorm), "RAMP1_tms_renorm": float(r.tms_renorm), "RAMP1_rat_renorm": float(r.rat_renorm),
    "fold_raw_tms": float(r.gtex_raw / r.tms_raw),
    "fold_renorm_tms": float(r.gtex_renorm / r.tms_renorm), "fold_renorm_rat": float(r.gtex_renorm / r.rat_renorm),
    "CALCRL_gtex_raw": float(bulk.loc["CALCRL", "gtex_raw"]), "CALCRL_tms_raw": float(bulk.loc["CALCRL", "tms_raw"]),
    "CALCR_gtex_raw": float(bulk.loc["CALCR", "gtex_raw"]),
    "RAMP1_TNNT2_gtex": float(comp.loc["RAMP1/TNNT2", "gtex"]), "RAMP1_TNNT2_tms": float(comp.loc["RAMP1/TNNT2", "tms"]),
    "RAMP1_TNNT2_rat": float(comp.loc["RAMP1/TNNT2", "rat"]),
}
N["gtex_tms"]["fold_tnnt2_tms"] = N["gtex_tms"]["RAMP1_TNNT2_gtex"] / N["gtex_tms"]["RAMP1_TNNT2_tms"]
N["gtex_tms"]["fold_tnnt2_rat"] = N["gtex_tms"]["RAMP1_TNNT2_gtex"] / N["gtex_tms"]["RAMP1_TNNT2_rat"]
# rat BodyMap values rise with gene length like read counts; the rat comparisons repeated after a length adjustment
N["ratbodymap_scale"] = {
    "n_genes": int(rsc.n_genes), "rho_logratio_length": float(rsc.rho_logratio_length),
    "slope_log2ratio_log2length": float(rsc.slope_log2ratio_log2length),
    "RAMP1_rat_renorm_length_adjusted": float(rsc.RAMP1_rat_renorm_length_adjusted),
    "fold_renorm_rat_length_adjusted": N["gtex_tms"]["RAMP1_gtex_renorm"] / float(rsc.RAMP1_rat_renorm_length_adjusted),
    "fold_tnnt2_rat_length_adjusted": N["gtex_tms"]["RAMP1_TNNT2_gtex"] / float(rsc.RAMP1_TNNT2_rat_length_adjusted),
}
N["gtex_corr"] = {m: {"rho": float(cor.loc[m, "rho"]), "p": float(cor.loc[m, "p"])} for m in cor.index}
N["gtex_corr"]["n"] = int(cor.n.iloc[0])

# ---------------------------------------------------------------- Brawand and Merkin
b = br[br.gene == "RAMP1"].set_index("species")["median_fpkm"]
N["brawand"] = {"human": float(b["Homo sapiens"]), "mouse": float(b["Mus musculus"]),
                "fold": float(b["Homo sapiens"] / b["Mus musculus"])}
mr = mk[mk.gene == "RAMP1"].groupby("species").tpm
N["merkin"] = {"median": {k: float(v) for k, v in mr.median().items()}, "n": {k: int(v) for k, v in mr.count().items()}}
N["merkin"]["fold_rhesus_mouse"] = N["merkin"]["median"]["Macaca_mulatta"] / N["merkin"]["median"]["Mus_musculus"]
N["merkin"]["fold_rhesus_rat"] = N["merkin"]["median"]["Macaca_mulatta"] / N["merkin"]["median"]["Rattus_norvegicus"]

folds = {"cm_human_mouse": N["cm"]["fold_human_mouse"], "cm_human_rat": N["cm"]["fold_human_rat"],
         "cm_macaque_mouse": N["cm"]["fold_macaque_mouse"], "cm_macaque_rat": N["cm"]["fold_macaque_rat"],
         "gtex_tms_renorm": N["gtex_tms"]["fold_renorm_tms"], "gtex_tms_raw": N["gtex_tms"]["fold_raw_tms"],
         "gtex_rat_renorm": N["gtex_tms"]["fold_renorm_rat"], "brawand_human_mouse": N["brawand"]["fold"],
         "merkin_rhesus_mouse": N["merkin"]["fold_rhesus_mouse"], "merkin_rhesus_rat": N["merkin"]["fold_rhesus_rat"]}
N["folds"] = folds
N["fold_range"] = [min(folds.values()), max(folds.values())]
N["n_fold_comparisons"] = len(folds)

# ---------------------------------------------------------------- single cell
def h(ct, col):
    return float(hs.loc[ct, col])


vcm, acm = "regular ventricular cardiac myocyte", "regular atrial cardiac myocyte"
ec_types = ["capillary endothelial cell", "endothelial cell", "endothelial cell of artery", "vein endothelial cell",
            "endothelial cell of lymphatic vessel"]
nuc = hsus[hsus.suspension_type == "nucleus"].set_index("cell_type")
nuc_big = nuc[nuc.n_cells >= 500]
nuc_other = nuc_big.drop(index=[vcm, acm, "native cell"])   # "native cell" = cells the authors left unassigned
N["human_sc"] = {
    "n_cells": int(hs.n_cells.sum()), "n_donors": int(len(don)), "n_cell_types": int(len(hs)),
    "vcm": {"n": int(h(vcm, "n_cells")), "cp10k": h(vcm, "RAMP1_cp10k"), "frac": h(vcm, "RAMP1_frac"),
            "CALCRL_cp10k": h(vcm, "CALCRL_cp10k"), "CALCR_cp10k": h(vcm, "CALCR_cp10k"), "TNNT2_cp10k": h(vcm, "TNNT2_cp10k")},
    "acm": {"n": int(h(acm, "n_cells")), "cp10k": h(acm, "RAMP1_cp10k"), "frac": h(acm, "RAMP1_frac")},
    "cm_share_of_RAMP1_counts": h(vcm, "RAMP1_share") + h(acm, "RAMP1_share"),
    "vcm_share": h(vcm, "RAMP1_share"),
    "vcm_donor_frac_range": [float(don.RAMP1_frac.min()), float(don.RAMP1_frac.max())],
    "nucleus_other_max_cp10k": float(nuc_other.RAMP1_cp10k.max()),
    "nucleus_other_max_type": str(nuc_other.RAMP1_cp10k.idxmax()),
    "nucleus_endothelial_range": [float(nuc.loc[ec_types, "RAMP1_cp10k"].min()), float(nuc.loc[ec_types, "RAMP1_cp10k"].max())],
    "endothelial_CALCRL_range": [float(hs.loc[ec_types, "CALCRL_cp10k"].min()), float(hs.loc[ec_types, "CALCRL_cp10k"].max())],
    "nucleus_endothelial_CALCRL_range": [float(nuc.loc[ec_types, "CALCRL_cp10k"].min()),
                                         float(nuc.loc[ec_types, "CALCRL_cp10k"].max())],
    "nucleus_unassigned_cp10k": float(nuc.loc["native cell", "RAMP1_cp10k"]),
    "nucleus_unassigned_n": int(nuc.loc["native cell", "n_cells"]),
    "nk_cell_cp10k": h("natural killer cell", "RAMP1_cp10k"), "nk_cell_n": int(h("natural killer cell", "n_cells")),
}
N["human_sc"]["vcm_over_nucleus_other"] = N["human_sc"]["vcm"]["cp10k"] / N["human_sc"]["nucleus_other_max_cp10k"]
N["human_sc"]["vcm_CALCRL_vs_vein_ec"] = float(hs.loc["vein endothelial cell", "CALCRL_cp10k"])


def m(ds, ct, col):
    return float(mm[(mm.dataset == ds) & (mm.cell_type == ct)][col].iloc[0])


N["mouse_sc"] = {
    "ss2_vcm": {"n": int(m("smartseq2", vcm, "n_cells")), "cp10k": m("smartseq2", vcm, "Ramp1_cp10k"),
                "frac": m("smartseq2", vcm, "Ramp1_frac")},
    "tenx_cm": {"n": int(m("10x", "cardiac muscle cell", "n_cells")), "cp10k": m("10x", "cardiac muscle cell", "Ramp1_cp10k"),
                "frac": m("10x", "cardiac muscle cell", "Ramp1_frac")},
}
N["mouse_sc"]["human_over_ss2"] = N["human_sc"]["vcm"]["cp10k"] / N["mouse_sc"]["ss2_vcm"]["cp10k"]
N["mouse_sc"]["human_over_10x"] = N["human_sc"]["vcm"]["cp10k"] / N["mouse_sc"]["tenx_cm"]["cp10k"]


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in sorted(x.items())}
    if isinstance(x, list):
        return [clean(v) for v in x]
    if isinstance(x, float):
        return float(np.round(x, 6))
    return x


(AN / "numbers.json").write_text(json.dumps(clean(N), indent=1) + "\n")
print(json.dumps(clean(N), indent=1))
