"""Collect every number shown on the page into analysis/catheter-arm-fatty-acids/numbers.json (reads results/ only)."""
import json
import math

import pandas as pd

from common import BORDER, HEALTHY, HERE, LOWRISK, NORMAL, PAH, RES

out = {}

# Deposit design
ct = pd.read_csv(RES / "crosstab.tsv", sep="\t")
samples = pd.read_csv(RES / "samples.tsv", sep="\t")
arms = samples.groupby("group")["type"].agg(lambda s: sorted(set(s)))
out["deposit"] = {
    "n_samples": int(len(samples)),
    "n_rest": int((samples.exercise == "No").sum()),
    "n_peak": int((samples.exercise == "Yes").sum()),
    "n_features": json.load(open(RES / "deposit_header.json"))["n_features"],
    "groups_in_one_arm": bool(all(len(v) == 1 for v in arms)),
    "arm_of_group": {k: v[0] for k, v in arms.items()},
    "n_by_group_rest": {r.group: int(r.n) for r in ct[ct.exercise == "No"].itertuples()},
    "n_by_group_peak": {r.group: int(r.n) for r in ct[ct.exercise == "Yes"].itertuples()},
}
rest_n = out["deposit"]["n_by_group_rest"]
out["deposit"]["n_cath_rest"] = rest_n[PAH] + rest_n[BORDER] + rest_n[NORMAL]
out["deposit"]["n_noninvasive_rest"] = rest_n[HEALTHY] + rest_n[LOWRISK]
out["deposit"]["n_cath_no_pah_rest"] = rest_n[BORDER] + rest_n[NORMAL]
out["deposit"]["n_ssc_rest"] = rest_n[PAH] + rest_n[BORDER] + rest_n[NORMAL] + rest_n[LOWRISK]

# FFA(20:1) group means
gm = pd.read_csv(RES / "group_means.tsv", sep="\t")
out["ffa201_mean_log2"] = {lab: {r.group: r.mean_log2 for r in gm[gm.exercise == st].itertuples()}
                           for st, lab in (("No", "rest"), ("Yes", "peak"))}

# FFA(20:1) contrasts
cf = pd.read_csv(RES / "contrasts_ffa201.tsv", sep="\t")
keep = ["n_case", "n_ctrl", "log2_diff", "fc", "fc_lo", "fc_hi", "smd", "smd_lo", "smd_hi", "d_pooled", "p",
        "power_d1p2", "power_d0p8"]
out["ffa201"] = {st: {r["contrast"]: {k: (int(r[k]) if k.startswith("n_") else float(r[k])) for k in keep}
                      for _, r in cf[cf.state == st].iterrows()} for st in ("rest", "peak")}
ffa_rest = out["ffa201"]["rest"]
# how much of the cross-arm rise remains within the arm: upper CI of the within-arm fold change vs cross-arm rise
out["ffa201_summary"] = {
    "cross_arm_log2_rise_pah_vs_lowrisk": ffa_rest["PAH_vs_LowRisk"]["log2_diff"],
    "within_arm_upper_log2": math.log2(ffa_rest["PAH_vs_CathNoPAH"]["fc_hi"]),
}
out["ffa201_summary"]["within_arm_upper_share_of_cross_arm_rise"] = (
    out["ffa201_summary"]["within_arm_upper_log2"] / out["ffa201_summary"]["cross_arm_log2_rise_pah_vs_lowrisk"])
out["ffa201_summary"]["normal_vs_lowrisk_share_of_pah_rise"] = (
    ffa_rest["NormalP_vs_LowRisk"]["log2_diff"] / ffa_rest["PAH_vs_LowRisk"]["log2_diff"])

# Adjusted (sample-scaling) model and joint model
adj = pd.read_csv(RES / "adjusted_ffa201.tsv", sep="\t")
out["ffa201_adjusted"] = {st: {r.contrast: {"beta_sd": r.beta_sd, "p": r.p} for r in adj[adj.state == st].itertuples()}
                          for st in ("rest", "peak")}
jm = pd.read_csv(RES / "joint_model.tsv", sep="\t")
out["joint_model_rest_ssc"] = {f"{r.feature}|{r.covariates}": {"n": int(r.n), "arm_beta_sd": r.arm_beta_sd,
                                                              "arm_p": r.arm_p, "pah_beta_sd": r.pah_beta_sd_adj_arm,
                                                              "pah_p": r.pah_p} for r in jm.itertuples()}
others = jm[(jm.feature != "FFA(20:1)") & (jm.covariates == "median_iqr")]
out["joint_model_other7"] = {"n_species": int(len(others)), "pah_beta_min": float(others.pah_beta_sd_adj_arm.min()),
                             "pah_beta_max": float(others.pah_beta_sd_adj_arm.max())}

# 16 FFA species
sp = pd.read_csv(RES / "ffa_species.tsv", sep="\t")
piv = sp.pivot(index="feature", columns="contrast", values="smd")
out["ffa_species"] = {
    "n_species": int(len(piv)),
    "n_absSMD_lt_0.5_pah_vs_cathnopah": int((piv["PAH_vs_CathNoPAH"].abs() < 0.5).sum()),
    "max_absSMD_pah_vs_cathnopah": float(piv["PAH_vs_CathNoPAH"].abs().max()),
    "n_higher_cathnopah_vs_lowrisk": int((piv["CathNoPAH_vs_LowRisk"] > 0).sum()),
    "median_smd_cathnopah_vs_lowrisk": float(piv["CathNoPAH_vs_LowRisk"].median()),
    "median_smd_pah_vs_cathnopah": float(piv["PAH_vs_CathNoPAH"].median()),
    "median_smd_pah_vs_lowrisk": float(piv["PAH_vs_LowRisk"].median()),
}

# Whole-deposit scan
scan = pd.read_csv(RES / "feature_scan.tsv", sep="\t")
out["scan"] = {}
for c, d in scan.groupby("contrast"):
    out["scan"][c] = {"n_tested": int(len(d)), "n_q05": int((d.q < 0.05).sum()), "n_p05": int((d.p < 0.05).sum()),
                      "frac_p05": float((d.p < 0.05).mean())}
    tg = d[d["class"] == "TG"]
    out["scan"][c]["tg"] = {"n": int(len(tg)), "median_smd": float(tg.smd.median()), "n_neg": int((tg.smd < 0).sum()),
                            "n_neg_p05": int(((tg.smd < 0) & (tg.p < 0.05)).sum())}
pl = scan[scan.contrast == "PAH_vs_LowRisk"].set_index("feature")
cl = scan[scan.contrast == "CathNoPAH_vs_LowRisk"].set_index("feature")
pc = scan[scan.contrast == "PAH_vs_CathNoPAH"].set_index("feature")
hits = pl.index[pl.q < 0.05]
both = [f for f in hits if f in cl.index]
out["scan_overlap"] = {
    "n_hits_pah_vs_lowrisk": int(len(hits)),
    "n_hits_also_q05_cathnopah_vs_lowrisk": int(sum(cl.loc[f, "q"] < 0.05 for f in both)),
    "n_hits_same_sign_p05_cathnopah_vs_lowrisk": int(sum((cl.loc[f, "p"] < 0.05) and
                                                         (cl.loc[f, "smd"] * pl.loc[f, "smd"] > 0) for f in both)),
    "n_hits_q05_pah_vs_cathnopah": int(sum(pc.loc[f, "q"] < 0.05 for f in hits if f in pc.index)),
    "n_hits_ffa": int(sum("::FFA(" in f for f in hits)),
    "n_hits_tg": int(sum("::TG " in f for f in hits)),
}
out["scan_overlap"]["n_features_in_both_pah_contrasts"] = int(len(pl.index.intersection(pc.index)))
out["scan_overlap"]["n_hits_in_both_pah_contrasts"] = int(sum(f in pc.index for f in hits))
out["scan_overlap"]["expected_p05_by_chance_pah_vs_cathnopah"] = 0.05 * out["scan"]["PAH_vs_CathNoPAH"]["n_tested"]

# Named untargeted features (exploratory)
nf = pd.read_csv(RES / "named_features.tsv", sep="\t")
out["named"] = {f"{r.feature.split('::')[1]}|{r.contrast}": {"smd": r.smd, "fc": r.fc, "p": r.p, "n_case": int(r.n_case),
                                                              "n_ctrl": int(r.n_ctrl)} for r in nf.itertuples()}
ut = nf[nf.feature.str.contains("OLEIC|PALMITIC|LINOLEIC|PALMITOLEIC") & (nf.contrast == "CathNoPAH_vs_LowRisk")]
utw = nf[nf.feature.str.contains("OLEIC|PALMITIC|LINOLEIC|PALMITOLEIC") & (nf.contrast == "PAH_vs_CathNoPAH")]
out["untargeted_ffa"] = {"n": int(len(ut)), "smd_min": float(ut.smd.min()), "smd_max": float(ut.smd.max()),
                         "p_min": float(ut.p.min()), "p_max": float(ut.p.max()),
                         "fc_min": float(ut.fc.min()), "fc_max": float(ut.fc.max()),
                         "within_smd_min": float(utw.smd.min()), "within_smd_max": float(utw.smd.max())}

# Coursen et al. 2024 supplement values
cv = pd.read_csv(RES / "coursen_values.tsv", sep="\t")
out["coursen"] = {f"{r.metabolite}|{r.cohort}|{r.comparison}": {"fc": r.fc, "p": r.p} for r in cv.itertuples()}
uni = cv[cv.metabolite.str.startswith("FFA") & (((cv.cohort == "JHSC") & (cv.comparison == "proximate")) |
                                                 cv.cohort.isin(["JHPHP"]))]
out["coursen_summary"] = {
    "uniform_cohorts_ffa_fc_max": float(uni.fc.max()), "uniform_cohorts_ffa_fc_min": float(uni.fc.min()),
    "uniform_cohorts_ffa_n_p05": int((uni.p < 0.05).sum()), "uniform_cohorts_ffa_n": int(len(uni)),
    "pvdomics_ffa_fc_max": float(cv[cv.metabolite.str.startswith("FFA") & (cv.cohort == "PVDOMICS")].fc.max()),
    "michigan_overt_ffa_fc_min": float(cv[cv.metabolite.str.startswith("FFA") &
                                          (cv.comparison == "overt PH vs low-risk")].fc.min()),
}

json.dump(out, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print("numbers.json written:", len(json.dumps(out)), "bytes")
