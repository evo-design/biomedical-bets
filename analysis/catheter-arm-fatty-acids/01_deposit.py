"""Read the Michigan deposit (Metabolomics Workbench ST000763) and compute every contrast the page uses.

Outputs (analysis/catheter-arm-fatty-acids/results/):
  deposit_header.json      study summary text, the four analyses (instrument, ion mode, protocol), and matrix shape
  samples.tsv              one row per sample: group, exercise, sex, type (protocol arm) as deposited
  crosstab.tsv             group x exercise x type counts
  ffa201_samples.tsv       log2 FFA(20:1) (lipidomics, negative mode, AN001203) per sample
  group_means.tsv          mean log2 FFA(20:1) per group, rest and peak exercise
  contrasts_ffa201.tsv     FFA(20:1) group contrasts: fold change, standardised difference, 95% CIs, p, power
  adjusted_ffa201.tsv      the same contrasts adjusted for per-sample median and IQR (sample-scaling adjustment)
  joint_model.tsv          resting SSc samples: FFA ~ arm + PAH (+ sample median and IQR), for 8 FFA species
  ffa_species.tsv          the 16 FFA species of AN001203: standardised differences for four contrasts
  feature_scan.tsv         every feature: standardised difference, p and BH q for four contrasts (rest)
  named_features.tsv       named features of other classes used in the text (untargeted fatty acids, cortisol,
                           caffeine, a plasticiser), cath-no-PAH vs low-risk and PAH vs cath-no-PAH
"""
import json

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

from common import (BORDER, CATH_NO_PAH, FFA_MAIN, GROUP_ORDER, HEALTHY, LOWRISK, NORMAL, PAH, RES, contrast,
                    ols_group, parse_mwtab, power_two_sample, sample_scale_covariates)

RES.mkdir(exist_ok=True)
meta, L, header = parse_mwtab()
if L.shape != (673, 218):
    raise ValueError(f"unexpected deposit shape {L.shape}")
header = dict(header, n_features=int(L.shape[0]), n_samples=int(L.shape[1]))
json.dump(header, open(RES / "deposit_header.json", "w"), indent=1, sort_keys=True)

samples = meta[["subject", "group", "exercise", "sex", "type"]].sort_index()
samples.to_csv(RES / "samples.tsv", sep="\t")
ct = samples.groupby(["group", "exercise", "type"]).size().rename("n").reset_index()
ct = ct.sort_values(["group", "exercise", "type"]).reset_index(drop=True)
ct.to_csv(RES / "crosstab.tsv", sep="\t", index=False)
# arm purity: each diagnosis group sits in exactly one protocol arm
arms = samples.groupby("group")["type"].nunique()
if not (arms == 1).all():
    print("WARNING: some groups span both protocol arms:", arms.to_dict())

g, ex = meta["group"], meta["exercise"]
rest, peak = ex == "No", ex == "Yes"
y = L.loc[FFA_MAIN]
pd.DataFrame({"group": g, "exercise": ex, "type": meta["type"], "log2_ffa_20_1": y}).sort_index() \
    .to_csv(RES / "ffa201_samples.tsv", sep="\t")
gm = y.groupby([ex, g]).agg(["mean", "std", "count"]).reset_index()
gm.columns = ["exercise", "group", "mean_log2", "sd_log2", "n"]
gm["group"] = pd.Categorical(gm["group"], GROUP_ORDER)
gm.sort_values(["exercise", "group"]).to_csv(RES / "group_means.tsv", sep="\t", index=False)


def masks(state):
    s = rest if state == "rest" else peak
    return {
        "PAH_vs_LowRisk": (s & (g == PAH), s & (g == LOWRISK), "cross-arm"),
        "PAH_vs_Healthy": (s & (g == PAH), s & (g == HEALTHY), "cross-arm"),
        "NormalP_vs_LowRisk": (s & (g == NORMAL), s & (g == LOWRISK), "cross-arm"),
        "Borderline_vs_LowRisk": (s & (g == BORDER), s & (g == LOWRISK), "cross-arm"),
        "CathNoPAH_vs_LowRisk": (s & g.isin(CATH_NO_PAH), s & (g == LOWRISK), "cross-arm"),
        "PAH_vs_NormalP": (s & (g == PAH), s & (g == NORMAL), "within-arm"),
        "PAH_vs_Borderline": (s & (g == PAH), s & (g == BORDER), "within-arm"),
        "Borderline_vs_NormalP": (s & (g == BORDER), s & (g == NORMAL), "within-arm"),
        "PAH_vs_CathNoPAH": (s & (g == PAH), s & g.isin(CATH_NO_PAH), "within-arm"),
        "LowRisk_vs_Healthy": (s & (g == LOWRISK), s & (g == HEALTHY), "within-arm"),
    }


rows = []
for state in ("rest", "peak"):
    for name, (c, k, kind) in masks(state).items():
        r = contrast(y, c, k)
        r.update(contrast=name, state=state, kind=kind,
                 power_d1p2=power_two_sample(r["n_case"], r["n_ctrl"], 1.2),
                 power_d0p8=power_two_sample(r["n_case"], r["n_ctrl"], 0.8))
        rows.append(r)
cf = pd.DataFrame(rows)
cols = ["state", "contrast", "kind", "n_case", "n_ctrl", "mean_case", "mean_ctrl", "log2_diff", "fc", "fc_lo",
        "fc_hi", "smd", "smd_lo", "smd_hi", "d_pooled", "p", "power_d1p2", "power_d0p8"]
cf[cols].to_csv(RES / "contrasts_ffa201.tsv", sep="\t", index=False, float_format="%.10g")

# Sample-scaling adjustment: y/SD ~ group + per-sample median + IQR (features present in >= 60% of both)
adj = []
for state in ("rest", "peak"):
    for name, (c, k, kind) in masks(state).items():
        case, ctrl = list(meta.index[c]), list(meta.index[k])
        s = case + ctrl
        C = sample_scale_covariates(L, s, case, ctrl)
        gg = pd.Series([1.0] * len(case) + [0.0] * len(ctrl), index=s)
        b, se, p = ols_group(L.loc[FFA_MAIN, s], gg, C)
        adj.append({"state": state, "contrast": name, "n_case": len(case), "n_ctrl": len(ctrl), "beta_sd": b,
                    "se": se, "p": p})
pd.DataFrame(adj).to_csv(RES / "adjusted_ffa201.tsv", sep="\t", index=False, float_format="%.10g")

# Joint model in resting SSc samples (low-risk, normal, borderline, PAH): FFA ~ arm + PAH, with and without the
# sample covariates (median and IQR over all features of these samples)
ssc = rest & g.isin([LOWRISK, NORMAL, BORDER, PAH])
s = list(meta.index[ssc])
sub = L[s]
scale = pd.DataFrame({"s_med": sub.median(axis=0), "s_iqr": sub.quantile(0.75) - sub.quantile(0.25)})
cath = (meta.loc[s, "type"] == "Cath").astype(float)
pah = (g[s] == PAH).astype(float)
keys = ["FFA(20:1)", "FFA(20:2)", "FFA(22:2)", "FFA(22:3)", "FFA(24:2)", "FFA(18:1)", "FFA(16:0)", "FFA(18:2)"]
jm = []
for kname in keys:
    f = "AN001203::" + kname
    for covs, lab in ((pd.DataFrame(index=s), "none"), (scale, "median_iqr")):
        b_arm, se_arm, p_arm = ols_group(L.loc[f, s], cath, covs.join(pah.rename("pah")))
        b_pah, se_pah, p_pah = ols_group(L.loc[f, s], pah, covs.join(cath.rename("cath")))
        jm.append({"feature": kname, "covariates": lab, "n": len(s), "arm_beta_sd": b_arm, "arm_p": p_arm,
                   "pah_beta_sd_adj_arm": b_pah, "pah_se": se_pah, "pah_p": p_pah})
pd.DataFrame(jm).to_csv(RES / "joint_model.tsv", sep="\t", index=False, float_format="%.10g")

# All 16 FFA species
ffa = [i for i in L.index if i.startswith("AN001203::FFA(")]
sp_contrasts = {k: v for k, v in masks("rest").items()
                if k in ("CathNoPAH_vs_LowRisk", "PAH_vs_CathNoPAH", "NormalP_vs_LowRisk", "PAH_vs_LowRisk")}
sp = []
for f in ffa:
    for name, (c, k, kind) in sp_contrasts.items():
        r = contrast(L.loc[f], c, k)
        sp.append({"feature": f.split("::")[1], "contrast": name, "n_case": r["n_case"], "n_ctrl": r["n_ctrl"],
                   "smd": r["smd"], "fc": r["fc"], "p": r["p"]})
pd.DataFrame(sp).sort_values(["contrast", "feature"]).to_csv(RES / "ffa_species.tsv", sep="\t", index=False,
                                                             float_format="%.10g")

# Every feature, four resting contrasts; features need >= 60% non-missing values in both groups
scan_contrasts = {k: v for k, v in masks("rest").items()
                  if k in ("PAH_vs_LowRisk", "CathNoPAH_vs_LowRisk", "PAH_vs_CathNoPAH", "LowRisk_vs_Healthy")}
scan = []
for name, (c, k, kind) in scan_contrasts.items():
    part = []
    for f in L.index:
        v = L.loc[f]
        if v[c].notna().mean() < 0.6 or v[k].notna().mean() < 0.6:
            continue
        r = contrast(v, c, k)
        part.append({"contrast": name, "feature": f, "n_case": r["n_case"], "n_ctrl": r["n_ctrl"],
                     "smd": r["smd"], "fc": r["fc"], "p": r["p"]})
    part = pd.DataFrame(part)
    part["q"] = multipletests(part["p"], method="fdr_bh")[1]
    scan.append(part)
scan = pd.concat(scan).sort_values(["contrast", "feature"]).reset_index(drop=True)
scan["class"] = np.select([scan.feature.str.contains("::FFA\\("), scan.feature.str.contains("::TG ")],
                          ["FFA", "TG"], "other")
scan.to_csv(RES / "feature_scan.tsv", sep="\t", index=False, float_format="%.10g")

# Named features used in the text (exploratory)
named = ["AN001201::OLEIC ACID (M-H)-", "AN001201::PALMITIC ACID (M-H)-", "AN001201::LINOLEIC ACID (M-H)-",
         "AN001201::PALMITOLEIC ACID (M-H)-", "AN001202::CORTISOL (M+H)+", "AN001202::CORTISOL (M+NA)+",
         "AN001201::CORTISOL (M+CL)-", "AN001202::CAFFEINE (M+H)+", "AN001202::BIS(2-ETHYLHEXYL)PHTHALIC ACID (M+NA)+"]
nf = []
for f in named:
    for name in ("CathNoPAH_vs_LowRisk", "PAH_vs_CathNoPAH", "LowRisk_vs_Healthy"):
        c, k, kind = masks("rest")[name]
        r = contrast(L.loc[f], c, k)
        nf.append({"feature": f, "contrast": name, "n_case": r["n_case"], "n_ctrl": r["n_ctrl"], "smd": r["smd"],
                   "fc": r["fc"], "p": r["p"]})
pd.DataFrame(nf).to_csv(RES / "named_features.tsv", sep="\t", index=False, float_format="%.10g")
print("deposit contrasts written to", RES)
