#!/usr/bin/env python3
"""Collect the values shown on the page into numbers.json (rounding and derived values computed here)."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
R = HERE / "results"
C = pd.read_csv(R / "depmap_contrasts.tsv", sep="\t")
GM = pd.read_csv(R / "depmap_group_means.tsv", sep="\t")
GW = pd.read_csv(R / "depmap_genomewide.tsv", sep="\t", index_col=0)
PERM = pd.read_csv(R / "depmap_permutation.tsv", sep="\t").set_index("statistic")["value"]
S = pd.read_csv(R / "sanger_contrasts.tsv", sep="\t")
PSM = pd.read_csv(R / "ps2019_group_means.tsv", sep="\t").set_index("group")
HM = pd.read_csv(R / "sanger_heldout_models.tsv", sep="\t", index_col=0)
HP = pd.read_csv(R / "sanger_heldout_patients.tsv", sep="\t", index_col=0)   # the unit of the held-out fits


def r3(x):
    return round(float(x), 3)


def fit(analysis, subset, gene, term):
    s = C[(C.analysis == analysis) & (C.subset == subset) & (C.gene == gene) & (C.term == term)]
    if len(s) != 1:
        raise SystemExit(f"expected one row for {analysis}/{subset}/{gene}/{term}, got {len(s)}")
    s = s.iloc[0]
    return {"estimate": r3(s.estimate), "lo95": r3(s.lo95), "hi95": r3(s.hi95), "p": float(f"{s.p_two_sided:.2g}"),
            "n": int(s.n), "n1": int(s.n1), "n2": int(s.n2)}


def sfit(analysis, term):
    s = S[(S.analysis == analysis) & (S.term == term)]
    if len(s) != 1:
        raise SystemExit(f"expected one row for {analysis}/{term}, got {len(s)}")
    s = s.iloc[0]
    return {"estimate": r3(s.estimate), "lo95": round(float(s.lo95), 4) if abs(s.lo95) < 0.01 else r3(s.lo95),
            "hi95": r3(s.hi95), "p": float(f"{s.p:.2g}"), "p3": round(float(s.p), 3), "n": int(s.n),
            "n1": int(s.n1), "n2": int(s.n2)}


def gmean(subset, grouping, group):
    s = GM[(GM.subset == subset) & (GM.grouping == grouping) & (GM.group == group)].iloc[0]
    return {"n": int(s.n), "PELO_mean": r3(s.PELO_mean), "PELO_median": r3(s.PELO_median),
            "HBS1L_mean": r3(s.HBS1L_mean), "pct_below_m1": round(100 * float(s.frac_PELO_below_m1)),
            "n_brain": int(s.n_brain), "n_bowel_uterus": int(s.n_bowel_uterus)}


N = {}
dm = N["depmap (02_depmap.py)"] = {}
dm["n_models"] = int(GM[(GM.subset == "all") & (GM.grouping == "route")].n.sum())
dm["n_heldout"] = int(GM[(GM.subset == "held_out") & (GM.grouping == "route")].n.sum())
for split in ["discovery", "held_out", "all"]:
    for route in ["either", "FOCAD_only", "MSI_only"]:
        dm[f"{split}_{route}_vs_neither"] = fit("marker_vs_neither", split, "PELO", f"{route} vs neither")
dm["heldout_route"] = fit("route_contrast", "held_out", "PELO", "FOCAD_only minus MSI_only")
dm["all_route"] = fit("route_contrast", "all", "PELO", "FOCAD_only minus MSI_only")
dm["heldout_route_growth"] = fit("route_contrast_growth", "held_out", "PELO", "FOCAD_only minus MSI_only")
dm["all_route_growth"] = fit("route_contrast_growth", "all", "PELO", "FOCAD_only minus MSI_only")
dm["shared_lineage_route"] = fit("route_contrast", "shared_lineages_route", "PELO", "FOCAD_only minus MSI_only")
for g in ["FOCAD_only", "MSI_SKIdef", "MSI_SKIintact"]:
    dm[f"ttc37_{g}_vs_neither"] = fit("ttc37_groups", "all", "PELO", f"{g} vs neither")
dm["ttc37_FOCAD_minus_SKIdef"] = fit("ttc37_groups", "all", "PELO", "FOCAD_only minus MSI_SKIdef")
dm["ttc37_FOCAD_minus_SKIintact"] = fit("ttc37_groups", "all", "PELO", "FOCAD_only minus MSI_SKIintact")
dm["ttc37_SKIdef_minus_SKIintact"] = fit("ttc37_groups", "all", "PELO", "MSI_SKIdef minus MSI_SKIintact")
for sub in ["polyT9_only", "polyT10_or_coding", "held_out", "shared_lineages_ski"]:
    dm[f"resid_{sub}"] = fit("ttc37_groups", sub, "PELO", "FOCAD_only minus MSI_SKIdef")
dm["hbs1l_FOCAD_minus_SKIdef"] = fit("ttc37_groups", "all", "HBS1L", "FOCAD_only minus MSI_SKIdef")
dm["hbs1l_FOCAD_vs_neither"] = fit("ttc37_groups", "all", "HBS1L", "FOCAD_only vs neither")
dm["hbs1l_SKIdef_vs_neither"] = fit("ttc37_groups", "all", "HBS1L", "MSI_SKIdef vs neither")
dm["hbs1l_heldout_FOCAD_minus_SKIdef"] = fit("ttc37_groups", "held_out", "HBS1L", "FOCAD_only minus MSI_SKIdef")
dm["hbs1l_shared_FOCAD_minus_SKIdef"] = fit("ttc37_groups", "shared_lineages_ski", "HBS1L",
                                            "FOCAD_only minus MSI_SKIdef")
for gene in ["WRN", "PRMT5", "WDR77", "MAT2A"]:
    dm[f"control_{gene}_route"] = fit("route_contrast", "all", gene, "FOCAD_only minus MSI_only")
for gene in ["PRMT5", "WDR77", "MAT2A"]:
    dm[f"mtap_calibration_{gene}"] = fit("mtap_calibration", "all_non_MSI", gene, "MTAP deleted vs intact")
dm["ninep21_MTAPonly_vs_neither"] = fit("ninep21_control", "all", "PELO", "MTAPdel_FOCADkept vs neither")
dm["ninep21_FOCAD_minus_MTAPonly"] = fit("ninep21_control", "all", "PELO", "FOCAD_only minus MTAPdel_FOCADkept")
dm["permutation"] = {"n_as_extreme": int(round(PERM["p_one_sided"] * (PERM["n_perm"] + 1) - 1)),
                     "observed": r3(PERM["observed"]), "null_mean": r3(PERM["null_mean"]),
                     "null_sd": r3(PERM["null_sd"]), "p_one_sided": float(f"{PERM['p_one_sided']:.2g}"),
                     "n_perm": int(PERM["n_perm"])}
dm["genomewide_n_genes"] = int(len(GW))
for gene in ["PELO", "HBS1L", "WRN", "PRMT5", "WDR77", "MAT2A"]:
    r = GW.loc[gene]
    dm[f"gw_{gene}"] = {"either_t": round(float(r.either_t), 2), "either_rank": int(r.either_rank),
                        "route_t": round(float(r.route_t), 2), "route_rank_focad": int(r.route_rank_focad),
                        "route_rank_msi": int(r.route_rank_msi)}
for subset in ["all", "held_out"]:
    for grouping, groups in [("route", ["neither", "FOCAD_only", "MSI_only", "both"]),
                             ("group", ["neither", "FOCAD_only", "MSI_SKIdef", "MSI_SKIintact"])]:
        for g in groups:
            dm[f"means_{subset}_{grouping}_{g}"] = gmean(subset, grouping, g)

MOD = pd.read_csv(R / "depmap_models.tsv", sep="\t", index_col=0)
foc = MOD[MOD.route == "FOCAD_only"]
dm["n_focad_only_mtap_deleted"] = int((foc.MTAP_cn < 0.25).sum())
dm["n_shared_lineages_route"] = int(MOD[MOD.route.isin(["FOCAD_only", "MSI_only"])].groupby("lineage").route.nunique().eq(2).sum())

ps = N["sanger (03_sanger.py)"] = {}
ps["ps2019_route"] = sfit("ps2019_route[either+prolif]", "FOCAD_only minus MSI_only (SD)")
ps["ps2019_route_lineage"] = sfit("ps2019_route[either+prolif+lineage]", "FOCAD_only minus MSI_only (SD)")
for g in ["FOCAD_only", "MSI_SKIdef", "MSI_SKIintact", "neither"]:
    ps[f"ps2019_mean_{g}"] = {"n": int(PSM.loc[g, "n"]), "z_mean": r3(PSM.loc[g, "mean"])}
ps["heldout_control"] = sfit("heldout_sanger", "either vs neither")
ps["heldout_test"] = sfit("heldout_sanger", "FOCAD_only minus MSI_only")
ps["heldout_test_lineage"] = sfit("heldout_sanger[lineage]", "FOCAD_only minus MSI_only")
ps["heldout_organoids_only"] = sfit("heldout_organoids_only", "FOCAD_only minus MSI_only")
ps["heldout_organoids_only_control"] = sfit("heldout_organoids_only", "either vs neither")
ps["heldout_test_first_model"] = sfit("heldout_sanger[first model per patient]", "FOCAD_only minus MSI_only")
loo = S[S.analysis.str.startswith("heldout_sanger[drop") & (S.term == "FOCAD_only minus MSI_only")]
ps["heldout_loo_max_estimate"] = r3(loo.estimate.max())
ps["heldout_loo_max_p"] = round(float(loo.p.max()), 3)
ps["heldout_loo"] = {a.split("drop ")[1].rstrip("]"): sfit(a, "FOCAD_only minus MSI_only") for a in loo.analysis}
ps["ps2_all_sanger"] = sfit("ps2_all_sanger", "FOCAD_only minus MSI_only")
ps["ps2_all_sanger_lineage"] = sfit("ps2_all_sanger[lineage]", "FOCAD_only minus MSI_only")
K = HM.dropna(subset=["group"])
IND = pd.read_csv(R / "sanger_independence.tsv", sep="\t").set_index("check")["n"]
ps["heldout_n_marker_positive"] = int(IND["marker_positive_heldout"])
ps["heldout_n_marker_positive_sharing_patient"] = int(IND["marker_positive_sharing_patient_with_depmap_screened"])
ps["heldout_n_classified"] = int(len(K))
ps["heldout_n_organoids_classified"] = int((K.kind == "organoid").sum())
ps["heldout_n_lines_classified"] = int((K.kind == "cell line").sum())
ps["heldout_n_patients_classified"] = int(len(HP))
ps["heldout_n_models_merged"] = int(IND["models_merged_same_patient"])
ps["heldout_n_marker_positive_patients"] = int(IND["marker_positive_patients"])
for g in ["neither", "FOCAD_only", "MSI_only"]:   # per patient
    s = HP[HP.group == g]
    ps[f"heldout_{g}"] = {"n": int(len(s)), "n_models": int((K.group == g).sum()), "mean": r3(s.PELO.mean()),
                          "median": r3(s.PELO.median())}
# the held-out cell lines all lack both markers, so they enter only the reference group
cl = HP[HP.kind == "cell line"]
ps["heldout_lines_patients"] = {"n": int(len(cl)), "n_neither": int((cl.group == "neither").sum()),
                                "mean": r3(cl.PELO.mean())}
ps["heldout_organoid_neither_mean"] = r3(HP[(HP.kind == "organoid") & (HP.group == "neither")].PELO.mean())
fo = K[K.group == "FOCAD_only"].sort_values("PELO")   # per model
ps["heldout_focad_values"] = [r3(v) for v in fo.PELO]
ps["heldout_focad_lineages"] = fo.lineage.tolist()
ps["heldout_focad_patients"] = int(fo.patient_id.nunique())
fp = HP[HP.group == "FOCAD_only"].sort_values("PELO")
ps["heldout_focad_patient_values"] = [r3(v) for v in fp.PELO]
ps["heldout_focad_patient_models"] = fp.n_models.astype(int).tolist()
ps["heldout_msi_n_bowel"] = int((HP[HP.group == "MSI_only"].lineage.isin(["Large Intestine", "Bowel"])).sum())

d = N["derived (04_numbers.py)"] = {}
h_f, h_m = dm["held_out_FOCAD_only_vs_neither"]["estimate"], dm["held_out_MSI_only_vs_neither"]["estimate"]
a_f, a_m = dm["all_FOCAD_only_vs_neither"]["estimate"], dm["all_MSI_only_vs_neither"]["estimate"]
d["heldout_msi_over_focad_pct"] = round(100 * h_m / h_f)
d["all_msi_over_focad_pct"] = round(100 * a_m / a_f)
n_def = dm["means_all_group_MSI_SKIdef"]["n"]
n_int = dm["means_all_group_MSI_SKIintact"]["n"]
d["n_msi_only"] = n_def + n_int
d["pct_msi_ttc37_intact"] = round(100 * n_int / (n_def + n_int))
gap = dm["all_route"]["estimate"]
d["pct_gap_explained_all"] = round(100 * (1 - dm["ttc37_FOCAD_minus_SKIdef"]["estimate"] / gap))
d["pct_gap_explained_heldout"] = round(100 * (1 - dm["resid_held_out"]["estimate"] / dm["heldout_route"]["estimate"]))
d["hbs1l_ratio_focad_over_skidef"] = round(dm["hbs1l_FOCAD_vs_neither"]["estimate"]
                                           / dm["hbs1l_SKIdef_vs_neither"]["estimate"], 1)

json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(d, indent=1))
