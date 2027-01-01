"""Collect every value quoted on the page into numbers.json (rounding happens in the text; values here are exact)."""
import json

import numpy as np
import pandas as pd

from common import AN, RES

N = {}
cmL = pd.read_csv(RES / "cm_adult_liver.tsv", sep="\t")
cmH = pd.read_csv(RES / "cm_adult_heart.tsv", sep="\t")
norm = pd.read_csv(RES / "cm_normalization.tsv", sep="\t").set_index("organ")
traj = pd.read_csv(RES / "cm_stage_liver.tsv", sep="\t")
bulk = pd.read_csv(RES / "gtex_tms_rat.tsv", sep="\t").set_index(["organ", "gene"])
comp = pd.read_csv(RES / "composition.tsv", sep="\t").set_index(["organ", "ratio"])
cor = pd.read_csv(RES / "gtex_correlations.tsv", sep="\t").set_index(["organ", "marker"])
br = pd.read_csv(RES / "brawand.tsv", sep="\t")
mk = pd.read_csv(RES / "merkin_bgee.tsv", sep="\t")
hs = pd.read_csv(RES / "sc_human_liver_celltypes.tsv", sep="\t")
hsd = pd.read_csv(RES / "sc_human_liver_celltype_donor.tsv", sep="\t")
mm = pd.read_csv(RES / "sc_mouse_liver_celltypes.tsv", sep="\t")
SPC = ["human", "macaque", "opossum", "mouse", "rat"]


def cmv(t, gene, sp, col="norm_median"):
    return float(t[(t.gene == gene) & (t.species == sp)][col].iloc[0])


# ---------------------------------------------------------------- Cardoso-Moreira
N["cm"] = {"n_norm_genes": {o: int(norm.loc[o, "n_norm_genes"]) for o in norm.index},
           "n_adult_liver": {sp: int(norm.loc["Liver", f"n_adult_{sp}"]) for sp in SPC},
           "RAMP3_liver_norm": {sp: cmv(cmL, "RAMP3", sp) for sp in SPC},
           "RAMP3_liver_raw": {sp: cmv(cmL, "RAMP3", sp, "raw_median") for sp in SPC},
           "RAMP3_heart_norm": {sp: cmv(cmH, "RAMP3", sp) for sp in ["human", "macaque", "mouse", "rat"]},
           "CDH5_liver_norm": {sp: cmv(cmL, "CDH5", sp) for sp in ["human", "macaque", "mouse", "rat"]},
           "CALCRL_liver_norm": {sp: cmv(cmL, "CALCRL", sp) for sp in ["human", "macaque", "mouse", "rat"]},
           "CALCR_liver_raw": {sp: cmv(cmL, "CALCR", sp, "raw_median") for sp in ["human", "macaque", "mouse", "rat"]}}
L = N["cm"]["RAMP3_liver_norm"]
Hh = N["cm"]["RAMP3_heart_norm"]
N["cm"]["fold_liver"] = {f"{p}_{r}": L[p] / L[r] for p in ["human", "macaque"] for r in ["mouse", "rat"]}
N["cm"]["fold_heart"] = {f"{p}_{r}": Hh[p] / Hh[r] for p in ["human", "macaque"] for r in ["mouse", "rat"]}
rc = {sp: L[sp] / N["cm"]["CDH5_liver_norm"][sp] for sp in ["human", "macaque", "mouse", "rat"]}
N["cm"]["RAMP3_CDH5_fold_liver"] = {f"{p}_{r}": rc[p] / rc[r] for p in ["human", "macaque"] for r in ["mouse", "rat"]}
# liver development
st = {}
for sp, d in traj.groupby("species"):
    st[sp] = {"max": float(d.median_rpkm.max()), "max_stage": str(d.loc[d.median_rpkm.idxmax(), "stage"]),
              "adult_min": float(d[d.adult].median_rpkm.min()), "adult_max": float(d[d.adult].median_rpkm.max())}
rat = traj[traj.species == "rat"].set_index("stage")
st["rat"]["e14"] = float(rat.loc["e14", "median_rpkm"])
st["rat"]["P14_on"] = [float(rat.loc[s, "median_rpkm"]) for s in ["P14", "P42", "P112"]]
hu = traj[traj.species == "human"].set_index("stage")
pre = hu.index[hu.index.str.endswith("wpc")]
st["human"]["prenatal_max"] = float(hu.loc[pre, "median_rpkm"].max())
N["cm"]["liver_stages"] = st

# ---------------------------------------------------------------- GTEx / TMS / rat BodyMap
def b(organ, gene, col):
    return float(bulk.loc[(organ, gene), col])


g = {}
for organ in ["Liver", "Heart"]:
    g[organ] = {"n_gtex": int(b(organ, "RAMP3", "n_gtex")), "n_tms": int(b(organ, "RAMP3", "n_tms")),
                "n_rat": int(b(organ, "RAMP3", "n_rat")), "n_universe": int(b(organ, "RAMP3", "n_universe"))}
    for gene_ in ["RAMP3", "CALCRL", "CALCR", "RAMP2", "CDH5"]:
        for col in ["gtex_raw", "tms_raw", "gtex_renorm", "tms_renorm", "rat_renorm"]:
            g[organ][f"{gene_}_{col}"] = b(organ, gene_, col)
    g[organ]["fold_raw_tms"] = b(organ, "RAMP3", "gtex_raw") / b(organ, "RAMP3", "tms_raw")
    g[organ]["fold_renorm_tms"] = b(organ, "RAMP3", "gtex_renorm") / b(organ, "RAMP3", "tms_renorm")
    g[organ]["fold_renorm_rat"] = b(organ, "RAMP3", "gtex_renorm") / b(organ, "RAMP3", "rat_renorm")
    r = comp.loc[(organ, "RAMP3/CDH5")]
    g[organ]["RAMP3_CDH5"] = {"gtex": float(r.gtex), "tms": float(r.tms), "rat": float(r.rat),
                              "fold_tms": float(r.gtex / r.tms), "fold_rat": float(r.gtex / r.rat)}
    g[organ]["spearman"] = {m: float(cor.loc[(organ, m), "rho"]) for m in ["CLEC4G", "STAB2", "CDH5", "PECAM1", "ALB"]}
g["Liver"]["CALCRL_tms_over_gtex"] = b("Liver", "CALCRL", "tms_raw") / b("Liver", "CALCRL", "gtex_raw")
N["gtex_tms"] = g

# ---------------------------------------------------------------- Brawand
bv = {(r.organ, r.species): r.median_fpkm for r in br[br.gene == "RAMP3"].itertuples()}
N["brawand"] = {o: {"human": bv[(o, "Homo sapiens")], "macaque": bv[(o, "Macaca mulatta")],
                    "mouse": bv[(o, "Mus musculus")], "opossum": bv[(o, "Monodelphis domestica")]}
                for o in ["liver", "heart"]}
for o in ["liver", "heart"]:
    N["brawand"][o]["fold_human_mouse"] = N["brawand"][o]["human"] / N["brawand"][o]["mouse"]
    N["brawand"][o]["fold_macaque_mouse"] = N["brawand"][o]["macaque"] / N["brawand"][o]["mouse"]

# ---------------------------------------------------------------- Merkin (Bgee)
med = mk.groupby(["organ", "gene", "species"]).tpm.median()
cnt = mk.groupby(["organ", "gene", "species"]).tpm.count()
N["merkin"] = {}
for o in ["liver", "heart"]:
    d = {sp: float(med[(o, "RAMP3", sp)]) for sp in ["Macaca_mulatta", "Bos_taurus", "Mus_musculus", "Rattus_norvegicus"]}
    d["n"] = {sp: int(cnt[(o, "RAMP3", sp)]) for sp in ["Macaca_mulatta", "Bos_taurus", "Mus_musculus", "Rattus_norvegicus"]}
    d["fold_macaque_mouse"] = d["Macaca_mulatta"] / d["Mus_musculus"]
    d["fold_macaque_rat"] = d["Macaca_mulatta"] / d["Rattus_norvegicus"]
    d["fold_cow_mouse"] = d["Bos_taurus"] / d["Mus_musculus"]
    d["CALCRL"] = {sp: float(med[(o, "CALCRL", sp)]) for sp in ["Macaca_mulatta", "Bos_taurus", "Mus_musculus", "Rattus_norvegicus"]}
    N["merkin"][o] = d

# ---------------------------------------------------------------- single cell
ts = hs[hs.dataset == "tabula_sapiens"].set_index("cell_type")
gu = hs[hs.dataset == "guilliams"].set_index(["cell_type", "suspension_type"])
LS = "endothelial cell of hepatic sinusoid"
mms = mm.set_index(["dataset", "cell_type"])
sc = {"ts_lsec": {k: float(ts.loc[LS, c]) for k, c in [("n", "n_cells"), ("donors", "n_donors"), ("RAMP3", "RAMP3_cp10k"),
                                                       ("frac", "RAMP3_frac"), ("RAMP2", "RAMP2_cp10k"),
                                                       ("CALCRL", "CALCRL_cp10k"), ("CDH5", "CDH5_cp10k")]},
      "ts_n_cells": int(ts.n_cells.sum())}
others = ts.drop(index=LS)
others = others[others.n_cells >= 30]
sc["ts_other_max"] = float(others.RAMP3_cp10k.max())
sc["ts_other_max_type"] = str(others.RAMP3_cp10k.idxmax())
sc["ts_lsec_over_other_max"] = sc["ts_lsec"]["RAMP3"] / sc["ts_other_max"]
sc["ts_hepatocyte"] = float(ts.loc["hepatocyte", "RAMP3_cp10k"])
sc["ts_lsec_donor_frac"] = [float(x) for x in hsd[hsd.cell_type == LS].RAMP3_frac.sort_values()]
for sus in ["cell", "nucleus"]:
    r = gu.loc[("endothelial cell", sus)]
    sc[f"guilliams_ec_{sus}"] = {"n": int(r.n_cells), "donors": int(r.n_donors), "RAMP3": float(r.RAMP3_cp10k),
                                 "frac": float(r.RAMP3_frac), "RAMP2": float(r.RAMP2_cp10k), "CALCRL": float(r.CALCRL_cp10k)}
an_ = hs[hs.dataset == "andrews"].set_index(["cell_type", "suspension_type"])
for sus in ["cell", "nucleus"]:
    r = an_.loc[("endothelial cell of pericentral hepatic sinusoid", sus)]
    sc[f"andrews_lsec_{sus}"] = {"n": int(r.n_cells), "donors": int(r.n_donors), "RAMP3": float(r.RAMP3_cp10k),
                                 "frac": float(r.RAMP3_frac), "RAMP2": float(r.RAMP2_cp10k), "CALCRL": float(r.CALCRL_cp10k)}
# Andrews et al.: the only other endothelial class is portal endothelium (author label PortalEndo), not sinusoidal
for sus in ["cell", "nucleus"]:
    r = an_.loc[("blood vessel endothelial cell", sus)]
    sc[f"andrews_portal_{sus}"] = {"n": int(r.n_cells), "donors": int(r.n_donors), "RAMP3": float(r.RAMP3_cp10k),
                                   "frac": float(r.RAMP3_frac), "RAMP2": float(r.RAMP2_cp10k),
                                   "CALCRL": float(r.CALCRL_cp10k)}
    sc[f"andrews_portal_over_lsec_{sus}"] = sc[f"andrews_portal_{sus}"]["RAMP3"] / sc[f"andrews_lsec_{sus}"]["RAMP3"]
sc["andrews_lsec_per_portal"] = ((sc["andrews_lsec_cell"]["n"] + sc["andrews_lsec_nucleus"]["n"])
                                 / (sc["andrews_portal_cell"]["n"] + sc["andrews_portal_nucleus"]["n"]))
for key, ds in [("mouse_ss2_lsec", "smartseq2"), ("mouse_10x_lsec", "10x")]:
    r = mms.loc[(ds, LS)]
    sc[key] = {"n": int(r.n_cells), "donors": int(r.n_donors), "RAMP3": float(r.Ramp3_cp10k), "frac": float(r.Ramp3_frac),
               "RAMP2": float(r.Ramp2_cp10k), "CALCRL": float(r.Calcrl_cp10k), "CDH5": float(r.Cdh5_cp10k)}
sc["fold_ts_over_ss2"] = sc["ts_lsec"]["RAMP3"] / sc["mouse_ss2_lsec"]["RAMP3"]
sc["fold_ts_over_10x"] = sc["ts_lsec"]["RAMP3"] / sc["mouse_10x_lsec"]["RAMP3"]
sc["ramp2_over_ramp3"] = {"human_ts": sc["ts_lsec"]["RAMP2"] / sc["ts_lsec"]["RAMP3"],
                          "mouse_ss2": sc["mouse_ss2_lsec"]["RAMP2"] / sc["mouse_ss2_lsec"]["RAMP3"],
                          "mouse_10x": sc["mouse_10x_lsec"]["RAMP2"] / sc["mouse_10x_lsec"]["RAMP3"],
                          "human_andrews_cell": sc["andrews_lsec_cell"]["RAMP2"] / sc["andrews_lsec_cell"]["RAMP3"],
                          "human_guilliams_cell": sc["guilliams_ec_cell"]["RAMP2"] / sc["guilliams_ec_cell"]["RAMP3"]}
N["sc"] = sc

# all bulk liver comparisons (fold, primate over rodent) for the range quoted on the page
F = {"cm_human_mouse": N["cm"]["fold_liver"]["human_mouse"], "cm_human_rat": N["cm"]["fold_liver"]["human_rat"],
     "cm_macaque_mouse": N["cm"]["fold_liver"]["macaque_mouse"], "cm_macaque_rat": N["cm"]["fold_liver"]["macaque_rat"],
     "gtex_tms_raw": g["Liver"]["fold_raw_tms"], "gtex_tms_renorm": g["Liver"]["fold_renorm_tms"],
     "brawand_human_mouse": N["brawand"]["liver"]["fold_human_mouse"],
     "brawand_macaque_mouse": N["brawand"]["liver"]["fold_macaque_mouse"],
     "merkin_macaque_mouse": N["merkin"]["liver"]["fold_macaque_mouse"],
     "merkin_macaque_rat": N["merkin"]["liver"]["fold_macaque_rat"]}
N["folds_liver"] = F
N["fold_range_liver"] = [min(F.values()), max(F.values())]
N["n_fold_comparisons"] = len(F)
FH = {"cm_human_mouse": N["cm"]["fold_heart"]["human_mouse"], "gtex_tms_raw": g["Heart"]["fold_raw_tms"],
      "brawand_human_mouse": N["brawand"]["heart"]["fold_human_mouse"],
      "merkin_macaque_mouse": N["merkin"]["heart"]["fold_macaque_mouse"]}
N["folds_heart"] = FH


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, list):
        return [clean(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return round(float(x), 6)
    return x


json.dump(clean(N), open(AN / "numbers.json", "w"), indent=1)
print(json.dumps(clean(N), indent=1)[:6000])
