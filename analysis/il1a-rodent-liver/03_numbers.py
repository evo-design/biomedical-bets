"""Collect the values shown on the page into numbers.json (rounded as displayed), including the marker-normalized
IL1A difference between human and mouse sinusoidal endothelial cells."""
import json

import numpy as np
import pandas as pd

from common import HERE, RES, ENDO_MARKERS

r = lambda x, d: round(float(x), d)
b = json.load(open(RES / "bulk_summary.json"))
n = {}

# bulk
n["cm_median"] = {sp: r(v["median"], 2) for sp, v in b["cm"].items()}
n["cm_n"] = {sp: int(v["count"]) for sp, v in b["cm"].items()}
n["cm_max"] = {sp: r(v["max"], 2) for sp, v in b["cm"].items()}
n["cm_min"] = {sp: r(v["min"], 2) for sp, v in b["cm"].items()}
nonrod = ["Human", "Macaque", "Rabbit", "Opossum"]
n["cm_nonrodent_max_sample"] = r(max(b["cm"][s]["max"] for s in nonrod), 2)
n["cm_rodent_min_sample"] = r(min(b["cm"][s]["min"] for s in ["Mouse", "Rat"]), 1)
n["cm_mouse_over_human"] = r(b["cm"]["Mouse"]["median"] / b["cm"]["Human"]["median"], -1)
n["cm_rat_over_human"] = r(b["cm"]["Rat"]["median"] / b["cm"]["Human"]["median"], -1)
g = b["gtex"]
n["gtex_n"] = g["n"]
n["gtex_median"] = r(g["median"], 2)
n["gtex_max"] = r(g["max"], 2)
n["gtex_n_ge1"] = g["n_ge1"]
n["gtex_p90"] = r(g["p90"], 2)
n["gtex_pct_zero"] = r(100 * g["frac_zero"], 0)
t = b["tms"]
n["tms_n"] = t["n"]
n["tms_n_failed_qc"] = t["n_failed_qc"]
n["tms_min_assigned_reads"] = t["min_assigned_reads"]
n["tms_median"] = r(t["median"], 1)
n["tms_max"] = r(t["max"], 1)
n["tms_pct_ge2"] = r(100 * t["frac_ge2"], 0)
n["tms_n_ages"] = t["n_ages"]
n["tms_median_3mo"] = r(t["median_3mo"], 1)
_age = pd.read_csv(RES / "bulk_tms_liver_tpm.tsv", sep="\t", index_col=0).age_mo
n["tms_age_min"], n["tms_age_max"] = int(_age.min()), int(_age.max())
n["tms_n_3mo"] = t["n_3mo"]
n["tms_median_ge18mo"] = r(t["median_ge18mo"], 1)
n["tms_rho_tpm"] = {k: r(v["tpm"], 2) for k, v in t["rho"].items()}
n["tms_rho_cpm"] = {k: r(v["cpm"], 2) for k, v in t["rho"].items()}
infl = ["Tnf", "Il6", "Cxcl1", "Cxcl2", "Saa1", "Saa2", "Lcn2", "Orm2"]
n["tms_rho_inflammation_max"] = r(max(t["rho"][k]["tpm"] for k in infl), 2)
kup = ["Clec4f", "Vsig4", "Cd5l", "Adgre1"]
n["tms_rho_kupffer_min"] = r(min(t["rho"][k]["tpm"] for k in kup), 2)
n["tms_rho_kupffer_max"] = r(max(t["rho"][k]["tpm"] for k in kup), 2)
# other organs (TMS bulk against GTEx v8)
n["organ_mouse_median"] = {o["organ"]: r(o["median_tpm"], 1) for o in b["other_organs"] if o["set"] == "mouse_tms"}
n["organ_mouse_n"] = {o["organ"]: o["n"] for o in b["other_organs"] if o["set"] == "mouse_tms"}
n["organ_gtex_median"] = {o["site"]: r(o["median_tpm"], 1) for o in b["other_organs"] if o["set"] == "human_gtex"}
n["organ_gtex_n"] = {o["site"]: o["n"] for o in b["other_organs"] if o["set"] == "human_gtex"}
n["rat_n"] = b["rat"]["n"]
n["rat_median"] = r(b["rat"]["median"], 1)
n["rat_min"] = r(b["rat"]["min"], 1)
n["rat_max"] = r(b["rat"]["max"], 1)
n["rat_ages"] = b["rat"]["ages"]

# single cell
s = pd.read_csv(RES / "sc_groups.tsv", sep="\t")


def get(ds, su, ct, gene, col):
    q = s[(s.dataset == ds) & (s.suspension == su) & (s.cell_type == ct) & (s.gene == gene)]
    assert len(q) == 1, (ds, su, ct, gene, len(q))
    return float(q[col].iloc[0])


def ncell(ds, su, ct):
    q = s[(s.dataset == ds) & (s.suspension == su) & (s.cell_type == ct)]
    return int(q.n_cells.iloc[0])


LSEC_M = "endothelial cell of hepatic sinusoid"
LSEC_H = "endothelial cell of pericentral hepatic sinusoid"
groups = {  # key: (dataset, suspension, cell type)
    "mouse_10x_lsec": ("mouse_10x", "cell", LSEC_M),
    "mouse_ss2_lsec": ("mouse_smartseq2", "cell", LSEC_M),
    "mouse_10x_adult_lsec": ("mouse_10x_3mo_plus", "cell", LSEC_M),
    "mouse_10x_kupffer": ("mouse_10x", "cell", "Kupffer cell"),
    "mouse_ss2_kupffer": ("mouse_smartseq2", "cell", "Kupffer cell"),
    "mouse_10x_adult_kupffer": ("mouse_10x_3mo_plus", "cell", "Kupffer cell"),
    "mouse_10x_hep": ("mouse_10x", "cell", "hepatocyte"),
    "mouse_10x_adult_hep": ("mouse_10x_3mo_plus", "cell", "hepatocyte"),
    "mouse_ss2_hep": ("mouse_smartseq2", "cell", "hepatocyte"),
    "human_int_cell_lsec": ("human_integrated", "cell", LSEC_H),
    "human_int_nuc_lsec": ("human_integrated", "nucleus", LSEC_H),
    "human_int_cell_kupffer": ("human_integrated", "cell", "Kupffer cell"),
    "human_int_cell_vessel": ("human_integrated", "cell", "blood vessel endothelial cell"),
    "human_atlas_cell_endo": ("human_atlas", "cell", "endothelial cell"),
    "human_atlas_nuc_endo": ("human_atlas", "nucleus", "endothelial cell"),
    "human_atlas_cell_macro": ("human_atlas", "cell", "macrophage"),
    "human_atlas_cell_mono": ("human_atlas", "cell", "monocyte"),
}
n["sc"] = {}
for k, (ds, su, ct) in groups.items():
    d = {"n": ncell(ds, su, ct), "il1a_cp10k": r(get(ds, su, ct, "IL1A", "mean_cp10k"), 2),
         "il1a_pct": r(100 * get(ds, su, ct, "IL1A", "frac_detected"), 1),
         "il1a_n_pos": int(round(get(ds, su, ct, "IL1A", "frac_detected") * ncell(ds, su, ct)))}
    if not ds.endswith("3mo_plus"):
        d["il1b_pct"] = r(100 * get(ds, su, ct, "IL1B", "frac_detected"), 1)
    n["sc"][k] = d
n["sc_mouse_10x_lsec_4wk_n"] = n["sc"]["mouse_10x_lsec"]["n"] - n["sc"]["mouse_10x_adult_lsec"]["n"]
n["sc_hep_pct_max"] = r(max(n["sc"]["mouse_10x_hep"]["il1a_pct"], n["sc"]["mouse_ss2_hep"]["il1a_pct"]), 1)
n["sc_mouse_lsec_pct_min"] = min(n["sc"]["mouse_10x_lsec"]["il1a_pct"], n["sc"]["mouse_ss2_lsec"]["il1a_pct"])
n["sc_mouse_lsec_pct_max"] = max(n["sc"]["mouse_10x_lsec"]["il1a_pct"], n["sc"]["mouse_ss2_lsec"]["il1a_pct"])
n["sc_human_lsec_cells_total"] = n["sc"]["human_int_cell_lsec"]["n"] + n["sc"]["human_int_nuc_lsec"]["n"]
n["sc_human_atlas_endo_total"] = n["sc"]["human_atlas_cell_endo"]["n"] + n["sc"]["human_atlas_nuc_endo"]["n"]
n["sc_human_endo_pos_total"] = sum(n["sc"][k]["il1a_n_pos"] for k in
                                   ["human_int_cell_lsec", "human_int_nuc_lsec", "human_atlas_cell_endo",
                                    "human_atlas_nuc_endo"])

# donors behind the human sinusoidal endothelial cells
dn = pd.read_csv(RES / "sc_human_endo_donors.tsv", sep="\t")
dn["years"] = pd.to_numeric(dn.age.str.extract(r"^(\d+)-year-old")[0], errors="coerce")
n["sc_human_int_endo_donors"] = int(dn[dn.dataset == "human_integrated"].donor_id.nunique())
n["sc_human_atlas_endo_donors"] = int(dn[dn.dataset == "human_atlas"].donor_id.nunique())
old = dn[dn.years >= 60]
n["sc_human_endo_donors_60plus"] = int(old.donor_id.nunique())
n["sc_human_endo_cells_60plus"] = int(old.n_cells.sum())
n["sc_human_endo_age_max"] = int(dn.years.max())
n["sc_human_endo_60plus_age_min"] = int(old.years.min())
n["sc_human_endo_donors_total"] = n["sc_human_int_endo_donors"] + n["sc_human_atlas_endo_donors"]
# donor balance: the largest single-donor contributions
nuc_int = dn[(dn.dataset == "human_integrated") & (dn.suspension == "nucleus")]
n["sc_human_int_nuc_top_donor_n"] = int(nuc_int.n_cells.max())
n["sc_human_int_nuc_top_donor_pct"] = r(100 * nuc_int.n_cells.max() / nuc_int.n_cells.sum(), 1)
old_by_donor = old.groupby("donor_id").n_cells.sum()
n["sc_human_endo_60plus_top_donor_n"] = int(old_by_donor.max())
n["sc_human_endo_60plus_top_donor_pct"] = r(100 * old_by_donor.max() / old_by_donor.sum(), 1)
n["sc_human_endo_all_total"] = n["sc_human_lsec_cells_total"] + n["sc_human_atlas_endo_total"]
assert int(dn.n_il1a_pos.sum()) == n["sc_human_endo_pos_total"]


# marker-normalized difference, sinusoidal endothelium: D = [log2 IL1A - mean log2 markers]_human - [same]_mouse,
# on group mean CP10K with a pseudocount of 0.01 CP10K; markers present in both datasets of a pair
def rel(ds, su, ct, markers):
    v = {g: get(ds, su, ct, g, "mean_cp10k") + 0.01 for g in ["IL1A"] + markers}
    return np.log2(v["IL1A"]) - np.mean([np.log2(v[m]) for m in markers])


def present(ds, su, ct):
    q = s[(s.dataset == ds) & (s.suspension == su) & (s.cell_type == ct)]
    return set(q.gene)


D = []
for hk in ["human_int_cell_lsec", "human_int_nuc_lsec", "human_atlas_cell_endo", "human_atlas_nuc_endo"]:
    for mk in ["mouse_10x_lsec", "mouse_ss2_lsec"]:
        hm, mm = groups[hk], groups[mk]
        markers = [m for m in ENDO_MARKERS if m in present(*hm) and m in present(*mm)]
        d = rel(*hm, markers) - rel(*mm, markers)
        D.append({"human": hk, "mouse": mk, "markers": ",".join(markers), "D_log2": d})
D = pd.DataFrame(D)
D.to_csv(RES / "lsec_marker_normalized.tsv", sep="\t", index=False, float_format="%.6g")
n["lsec_D_min"] = r(D.D_log2.min(), 1)
n["lsec_gap_log2_low"], n["lsec_gap_log2_high"] = r(-D.D_log2.max(), 1), r(-D.D_log2.min(), 1)
n["lsec_D_max"] = r(D.D_log2.max(), 1)
# the same gap against the Smart-seq2 mouse cells only, all from mice 3 months or older (the 10x group spans all ages)
Dss2 = D[D.mouse == "mouse_ss2_lsec"].D_log2
# Fig. 2C markers in the human sinusoidal groups relative to mouse 10x sinusoidal cells (mouse / human mean CP10K)
fold = [get(*groups["mouse_10x_lsec"], g, "mean_cp10k") / get(*groups[hk], g, "mean_cp10k")
        for hk in ["human_int_cell_lsec", "human_int_nuc_lsec", "human_atlas_cell_endo", "human_atlas_nuc_endo"]
        for g in ["KDR", "STAB2", "CLEC4G"]]
n["lsec_marker_mouse_over_human_min"], n["lsec_marker_mouse_over_human_max"] = r(min(fold), 2), r(max(fold), 1)
n["lsec_marker_human_over_mouse_max"] = r(1 / min(fold), 1)
n["lsec_gap_ss2_log2_low"], n["lsec_gap_ss2_log2_high"] = r(-Dss2.max(), 1), r(-Dss2.min(), 1)
n["lsec_fold_min"] = r(2 ** -D.D_log2.max(), -1)
n["lsec_D"] = {f"{a}|{c}": r(v, 2) for a, c, v in zip(D.human, D.mouse, D.D_log2)}

json.dump(n, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(n, indent=1, sort_keys=True))
