"""Collect every value quoted on the page into numbers.json (rounding happens in the text; values here are exact)."""
import json

import numpy as np
import pandas as pd

from common import AN, RES

N = {}
cm = pd.read_csv(RES / "cm_adult.tsv", sep="\t")
norm = pd.read_csv(RES / "cm_normalization.tsv", sep="\t").set_index("organ")
traj = pd.read_csv(RES / "cm_stage_liver.tsv", sep="\t")
rbo = pd.read_csv(RES / "ratbodymap_organs.tsv", sep="\t", index_col=0)
rba = pd.read_csv(RES / "ratbodymap_liver_by_age.tsv", sep="\t", index_col=0)
gtt = pd.read_csv(RES / "gtex_tissues.tsv", sep="\t").set_index(["tissue", "gene"])
bulk = pd.read_csv(RES / "gtex_tms_rat_liver.tsv", sep="\t").set_index("gene")
reg = pd.read_csv(RES / "tms_liver_regression.tsv", sep="\t").iloc[0]
blood = pd.read_csv(RES / "blood_check.tsv", sep="\t").set_index(["dataset", "reference", "marker"])
mk = pd.read_csv(RES / "merkin_bgee.tsv", sep="\t")
mmc = pd.read_csv(RES / "sc_mouse_liver_celltypes.tsv", sep="\t")
hb = pd.read_csv(RES / "sc_mouse_hepatocyte_hb.tsv", sep="\t").set_index(["dataset", "subset"])
don = pd.read_csv(RES / "sc_mouse_hepatocyte_donors.tsv", sep="\t")
hs = pd.read_csv(RES / "sc_human_liver_celltypes.tsv", sep="\t")
tl = pd.read_csv(RES / "tms_liver_samples.tsv", sep="\t", index_col=0)
SP = ["human", "macaque", "rabbit", "opossum", "mouse", "rat"]


def cmv(organ, gene, sp, col):
    return float(cm[(cm.organ == organ) & (cm.gene == gene) & (cm.species == sp)][col].iloc[0])


# ---------------------------------------------------------------- Cardoso-Moreira
c = {"n_norm_genes": {o: int(norm.loc[o, "n_norm_genes"]) for o in norm.index},
     "n_adult_liver": {sp: int(norm.loc["Liver", f"n_adult_{sp}"]) for sp in SP}}
for organ in ["Liver", "Brain"]:
    c[f"{organ}_raw"] = {sp: cmv(organ, "SLC6A9", sp, "raw_median") for sp in SP}
    c[f"{organ}_norm"] = {sp: cmv(organ, "SLC6A9", sp, "norm_median") for sp in SP}
L = c["Liver_raw"]
c["fold_raw"] = {f"{r}_{p}": L[r] / L[p] for r in ["mouse", "rat"] for p in ["human", "macaque", "rabbit"]}
hv = np.array(cm[(cm.organ == "Liver") & (cm.gene == "SLC6A9") & (cm.species == "human")]["values"].iloc[0].split(";"), dtype=float)
c["human_liver_sample_range"] = [float(hv.min()), float(hv.max())]
c["ALAS2_liver_raw"] = {sp: cmv("Liver", "ALAS2", sp, "raw_median") for sp in ["human", "macaque", "mouse", "rat"]}
# erythroid band 3 (SLC4A1): blood content of the adult livers (ALAS2 is made by male mouse hepatocytes)
c["SLC4A1_liver_raw"] = {sp: cmv("Liver", "SLC4A1", sp, "raw_median") for sp in ["human", "macaque", "mouse", "rat"]}
st = {}
for sp, d in traj.groupby("species"):
    d = d.set_index("stage")
    st[sp] = {"max": float(d.median_rpkm.max()), "max_stage": str(d.median_rpkm.idxmax())}
rt = traj[traj.species == "rat"].set_index("stage").median_rpkm
mt = traj[traj.species == "mouse"].set_index("stage").median_rpkm
st["rat"].update({"P14": float(rt["P14"]), "P42": float(rt["P42"]), "P112": float(rt["P112"])})
st["mouse"].update({"P14": float(mt["P14"]), "P63": float(mt["P63"])})
c["liver_stages"] = st
N["cm"] = c

# ---------------------------------------------------------------- rat BodyMap
N["ratbodymap"] = {"liver": float(rbo.loc["Lvr", "Slc6a9"]), "brain": float(rbo.loc["Brn", "Slc6a9"]),
                   "liver_rank": int(list(rbo.index).index("Lvr") + 1), "n_organs": int(len(rbo)),
                   "n_liver": int(rbo.loc["Lvr", "n"]), "spleen": float(rbo.loc["Spl", "Slc6a9"]),
                   "liver_by_age": {str(a): float(rba.loc[a, "Slc6a9"]) for a in rba.index},
                   "liver_alas2_by_age": {str(a): float(rba.loc[a, "Alas2"]) for a in rba.index},
                   "n_per_age": int(rba["n"].iloc[0])}

# ---------------------------------------------------------------- GTEx, TMS, rat (rescaled)
N["gtex"] = {t: {"SLC6A9": float(gtt.loc[(t, "SLC6A9"), "median_tpm"]), "n": int(gtt.loc[(t, "SLC6A9"), "n"])}
             for t in ["Liver", "Brain - Cortex", "Whole Blood", "Spleen"]}
b = bulk.loc["SLC6A9"]
N["bulk"] = {"n_gtex": int(b.n_gtex), "n_tms": int(b.n_tms), "n_rat": int(b.n_rat), "n_universe": int(b.n_universe),
             "gtex_raw": float(b.gtex_raw), "tms_tpm": float(b.tms_tpm), "tms_cpm": float(b.tms_cpm),
             "gtex_renorm": float(b.gtex_renorm), "tms_renorm": float(b.tms_renorm), "rat_renorm": float(b.rat_renorm),
             "fold_tms_raw": float(b.tms_tpm / b.gtex_raw), "fold_tms_renorm": float(b.tms_renorm / b.gtex_renorm),
             "fold_rat_renorm": float(b.rat_renorm / b.gtex_renorm)}
N["blood"] = {"rat_obs_over_pred": float(blood.loc[("rat_bodymap", "spleen", "Alas2"), "obs_over_pred"]),
              "rat_predicted": float(blood.loc[("rat_bodymap", "spleen", "Alas2"), "predicted"]),
              "tms_spleen_obs_over_pred": float(blood.loc[("tms", "spleen", "Hbb-bs"), "obs_over_pred"]),
              "tms_marrow_obs_over_pred": float(blood.loc[("tms", "marrow", "Hbb-bs"), "obs_over_pred"]),
              "tms_spleen_predicted": float(blood.loc[("tms", "spleen", "Hbb-bs"), "predicted"]),
              "tms_marrow_predicted": float(blood.loc[("tms", "marrow", "Hbb-bs"), "predicted"]),
              "tms_hba_spleen_obs_over_pred": float(blood.loc[("tms", "spleen", "Hba-a1"), "obs_over_pred"]),
              "tms_hba_marrow_obs_over_pred": float(blood.loc[("tms", "marrow", "Hba-a1"), "obs_over_pred"]),
              "tms_regression_marker": str(reg.marker),
              "tms_intercept": float(reg.intercept), "tms_intercept_se": float(reg.intercept_se),
              "tms_median_cpm": float(reg.median_slc6a9_cpm), "tms_n": int(reg.n),
              "tms_median_hbb_bs_cpm": float(reg.median_hbb_bs_cpm),
              "tms_intercept_share": float(reg.intercept / reg.median_slc6a9_cpm)}
sx = tl.groupby("sex").Slc6a9_cpm.median()
N["blood"]["tms_cpm_by_sex"] = {"female": float(sx["f"]), "male": float(sx["m"])}
N["blood"]["tms_n_by_sex"] = {"female": int((tl.sex == "f").sum()), "male": int((tl.sex == "m").sum())}
ax2 = tl.groupby("sex").Alas2_cpm
N["blood"]["tms_alas2_by_sex"] = {"female_median": float(ax2.median()["f"]), "male_median": float(ax2.median()["m"]),
                                  "female_max": float(ax2.max()["f"]), "male_min": float(ax2.min()["m"]),
                                  "male_over_female": float(ax2.median()["m"] / ax2.median()["f"])}
hx = tl.groupby("sex").Hbb_bs_cpm.median()
N["blood"]["tms_hbb_bs_by_sex"] = {"female_median": float(hx["f"]), "male_median": float(hx["m"])}
N["blood"]["tms_sexadj"] = {"intercept": float(reg.sexadj_intercept), "intercept_se": float(reg.sexadj_intercept_se),
                            "slope": float(reg.sexadj_slope), "slope_se": float(reg.sexadj_slope_se),
                            "slope_p": float(reg.sexadj_slope_p), "male": float(reg.sexadj_male),
                            "male_se": float(reg.sexadj_male_se), "male_p": float(reg.sexadj_male_p),
                            "male_intercept": float(reg.sexadj_male_intercept),
                            "male_intercept_se": float(reg.sexadj_male_intercept_se)}
N["blood"]["tms_slope"] = float(reg.slope)
N["blood"]["tms_slope_se"] = float(reg.slope_se)
N["blood"]["tms_slope_p"] = float(reg.slope_p)

# ---------------------------------------------------------------- Merkin (Bgee)
m = mk[mk.gene == "SLC6A9"].groupby(["organ", "species"]).tpm
med, lo, hi, n = m.median(), m.min(), m.max(), m.count()
N["merkin"] = {o: {sp: {"median": float(med[(o, sp)]), "min": float(lo[(o, sp)]), "max": float(hi[(o, sp)]),
                        "n": int(n[(o, sp)])} for sp in ["Macaca_mulatta", "Mus_musculus", "Rattus_norvegicus"]}
               for o in ["liver", "brain"]}
lv = N["merkin"]["liver"]
N["merkin"]["fold_mouse_macaque"] = lv["Mus_musculus"]["median"] / lv["Macaca_mulatta"]["median"]
N["merkin"]["fold_rat_macaque"] = lv["Rattus_norvegicus"]["median"] / lv["Macaca_mulatta"]["median"]

# all bulk comparisons, rodent over primate
F = {"cm_mouse_human": c["fold_raw"]["mouse_human"], "cm_rat_human": c["fold_raw"]["rat_human"],
     "cm_mouse_macaque": c["fold_raw"]["mouse_macaque"], "cm_rat_macaque": c["fold_raw"]["rat_macaque"],
     "tms_gtex_raw": N["bulk"]["fold_tms_raw"], "tms_gtex_renorm": N["bulk"]["fold_tms_renorm"],
     "rat_gtex_renorm": N["bulk"]["fold_rat_renorm"], "merkin_mouse_macaque": N["merkin"]["fold_mouse_macaque"],
     "merkin_rat_macaque": N["merkin"]["fold_rat_macaque"]}
N["folds"] = F
N["fold_range"] = [min(F.values()), max(F.values())]
N["n_fold_comparisons"] = len(F)

# ---------------------------------------------------------------- single cell
sc = {}
for ds in ["smartseq2", "10x"]:
    d = mmc[mmc.dataset == ds].set_index("cell_type")
    oth = d.drop(index="hepatocyte")
    oth = oth[oth.n_cells >= 30]
    sc[ds] = {"hep_n": int(hb.loc[(ds, "all"), "n_cells"]), "hep_frac": float(hb.loc[(ds, "all"), "Slc6a9_frac"]),
              "hbneg_n": int(hb.loc[(ds, "Hb_neg"), "n_cells"]), "hbneg_frac": float(hb.loc[(ds, "Hb_neg"), "Slc6a9_frac"]),
              "other_max_frac": float(oth.Slc6a9_frac.max()), "other_max_type": str(oth.Slc6a9_frac.idxmax()),
              "other_median_frac": float(oth.Slc6a9_frac.median()),
              # sequencing depth: median total counts per hepatocyte (plate-based counts are reads, droplet are UMIs)
              "hep_median_total": float(hb.loc[(ds, "all"), "median_total"])}
    sc[ds]["hbneg_alas2_frac"] = {sx: float(hb.loc[(ds, f"Hb_neg_{sx}"), "Alas2_frac"]) for sx in ["male", "female"]}
    sc[ds]["hbneg_n_by_sex"] = {sx: int(hb.loc[(ds, f"Hb_neg_{sx}"), "n_cells"]) for sx in ["male", "female"]}
    # per-mouse spread over adult mice with at least 20 hepatocytes
    dd = don[(don.dataset == ds) & don.adult & (don.n_cells >= 20)]
    sc[ds]["donor_frac_range"] = [float(dd.Slc6a9_frac.min()), float(dd.Slc6a9_frac.max())]
    sc[ds]["n_donors"] = int(len(dd))
sc["hep_over_other_median"] = {ds: sc[ds]["hep_frac"] / sc[ds]["other_median_frac"] for ds in ["smartseq2", "10x"]}
sc["other_max_frac"] = max(sc[ds]["other_max_frac"] for ds in ["smartseq2", "10x"])
sc["donor_frac_range"] = [min(sc[ds]["donor_frac_range"][0] for ds in ["smartseq2", "10x"]),
                          max(sc[ds]["donor_frac_range"][1] for ds in ["smartseq2", "10x"])]
# droplet hepatocytes split by age: the droplet file includes two 4-week-old mice, which are left out of the
# cell-type and hemoglobin tables (the plate-based file has none)
if don.adult.dtype != bool:
    raise ValueError(f"adult flag not boolean: {don.adult.dtype}")
d10 = don[don.dataset == "10x"].copy()
d10["n_pos"] = np.rint(d10.Slc6a9_frac * d10.n_cells)
young = ~d10.adult
if not young.any():
    raise ValueError("no young mice in the droplet hepatocyte table")
if not don[don.dataset == "smartseq2"].adult.all():
    raise ValueError("plate-based hepatocyte table has mice younger than 3 months")
sc["10x_by_age"] = {"young_n_mice": int(young.sum()), "young_hep_n": int(d10[young].n_cells.sum()),
                    "young_hep_frac": float(d10[young].n_pos.sum() / d10[young].n_cells.sum()),
                    "adult_n_mice": int((~young).sum()), "adult_hep_n": int(d10[~young].n_cells.sum()),
                    "adult_hep_frac": float(d10[~young].n_pos.sum() / d10[~young].n_cells.sum())}
if sc["10x_by_age"]["adult_hep_n"] != sc["10x"]["hep_n"]:
    raise ValueError("adult droplet hepatocytes in the per-mouse table do not match the hepatocyte table")
h = hs[hs.group == "hepatocyte"]
hum = {}
for r in h.itertuples():
    if r.n_cells < 100:
        continue
    hum[f"{r.dataset}_{r.suspension_type}"] = {"n": int(r.n_cells), "donors": int(r.n_donors), "frac": float(r.SLC6A9_frac),
                                               "cp10k": float(r.SLC6A9_cp10k), "median_total": float(r.median_total)}
sc["human_hepatocytes"] = hum
sc["human_frac_range"] = [min(v["frac"] for v in hum.values()), max(v["frac"] for v in hum.values())]
sc["human_n_total"] = sum(v["n"] for v in hum.values())
sc["human_median_total_range"] = [min(v["median_total"] for v in hum.values()),
                                  max(v["median_total"] for v in hum.values())]
N["sc"] = sc


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, list):
        return [clean(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return round(float(x), 6)
    return x


json.dump(clean(N), open(AN / "numbers.json", "w"), indent=1)
print(json.dumps(clean(N), indent=1))
