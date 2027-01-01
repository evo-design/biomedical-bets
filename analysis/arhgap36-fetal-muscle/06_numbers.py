#!/usr/bin/env python3
"""Collect every number shown on the arhgap36-fetal-muscle page into numbers.json (from results/)."""
import json

import pandas as pd

from common import AN, RES

N = {}
# ---- fetal cell atlas
fr = pd.read_csv(RES / "fetal_ranks.tsv", sep="\t").set_index("gene")
N["fetal_n_cell_types"] = int(fr.loc["ARHGAP36", "n_cell_types"])
for g, r in fr.iterrows():
    N[f"fetal_{g}_rank"] = int(r.rank_skeletal_muscle)
    N[f"fetal_{g}_cpm"] = round(float(r.cpm_skeletal_muscle), 1)
    N[f"fetal_{g}_next_cpm"] = round(float(r.top_other_cpm), 1)
    N[f"fetal_{g}_ratio_next"] = round(float(r.ratio_to_top_other), 2)
fc = pd.read_csv(RES / "fetal_celltypes.tsv", sep="\t", index_col=0)
N["fetal_ARHGAP36_eye_muscle_cpm"] = round(float(fc.loc["Eye-Skeletal muscle cells", "ARHGAP36"]), 1)
N["fetal_ARHGAP36_satellite_cpm"] = round(float(fc.loc["Muscle-Satellite cells", "ARHGAP36"]), 1)

# ---- GTEx
gm = pd.read_csv(RES / "gtex_models.tsv", sep="\t")
for r in gm.itertuples():
    k = f"gtex_{r.gene}_{r.model}"
    N[k + "_n"] = int(r.n)
    N[k + "_fc"] = round(r.fc_75v25, 4)
    N[k + "_lo"] = round(r.fc_lo, 4)
    N[k + "_hi"] = round(r.fc_hi, 4)
    N[k + "_p"] = float(f"{r.p_age:.2g}")
a = gm[gm.gene == "ARHGAP36"].set_index("model")
N["gtex_adjusted_share_of_log_effect"] = round(float(a.loc["all_scores", "beta_age"] / a.loc["base", "beta_age"]), 3)
N["gtex_adjusted_share_removed"] = round(1 - float(a.loc["all_scores", "beta_age"] / a.loc["base", "beta_age"]), 3)
gc = pd.read_csv(RES / "gtex_counts.tsv", sep="\t").set_index("key")["value"]
N["gtex_n_missing_hardy"] = int(gc["n_missing_hardy"])
dec = pd.read_csv(RES / "gtex_decades.tsv", sep="\t").set_index("AGE")
for age, r in dec.iterrows():
    k = "gtex_dec_" + age.split("-")[0]
    N[k + "_n"] = int(r.n)
    N[k + "_median_tpm"] = round(float(r.median_tpm), 2)
    N[k + "_frac_ge1"] = round(float(r.frac_ge1), 3)
N["gtex_dec_70_over_20"] = round(float(dec.loc["70-79", "median_tpm"] / dec.loc["20-29", "median_tpm"]), 1)
sr = pd.read_csv(RES / "gtex_score_rho.tsv", sep="\t").set_index("score")
for s, r in sr.iterrows():
    N[f"gtex_rho_{s}"] = round(float(r.rho_arhgap36), 2)
    N[f"gtex_rho_age_{s}"] = round(float(r.rho_age), 2)

# ---- GSE167186
s = pd.read_csv(RES / "gse167186_summary.tsv", sep="\t", index_col=0)["value"]
for k in ["n_bulk", "n_young", "n_old", "n_sarc", "n_unclassified", "age_min_young", "age_max_young", "age_min_old",
          "age_max_old", "n_age_all", "n_age_within_old", "n_sppb_within_old", "n_grip_within_old"]:
    N[f"g167_{k}"] = int(s[k])
for k in ["median_cpm_young", "median_cpm_old", "median_cpm_sarc"]:
    N[f"g167_{k}"] = round(float(s[k]), 2)
for k in ["rho_age_all", "rho_age_within_old", "rho_sppb_all", "rho_sppb_within_old", "rho_sppb_within_old_age_adj",
          "rho_grip_within_old", "rho_grip_within_old_age_adj"]:
    N[f"g167_{k}"] = round(float(s[k]), 2)
for k in ["p_old_gt_young_1s", "p_sarc_vs_old_2s", "p_age_all", "p_age_within_old", "p_sppb_all", "p_sppb_within_old",
          "p_sppb_within_old_age_adj", "p_grip_within_old", "p_grip_within_old_age_adj"]:
    N[f"g167_{k}"] = float(f"{s[k]:.2g}")

# ---- GESTALT
s = pd.read_csv(RES / "gestalt_summary.tsv", sep="\t", index_col=0)["value"]
for k in ["n", "age_min", "age_max", "n_lt40", "n_ge65"]:
    N[f"gestalt_{k}"] = int(s[k])
for k in ["rho_age", "rho_age_MYH8", "rho_age_CDKN1A", "median_cpm_lt40", "median_cpm_ge65", "ols_fc_75v25"]:
    N[f"gestalt_{k}"] = round(float(s[k]), 2)
for k in ["p_age", "ols_p", "p_ge65_gt_lt40_1s", "p_age_MYH8", "p_age_CDKN1A"]:
    N[f"gestalt_{k}"] = float(f"{s[k]:.2g}")

# ---- Tabula Muris Senis
o = pd.read_csv(RES / "tms_organs.tsv", sep="\t").set_index("organ")
N["tms_n_organs"] = len(o)
N["tms_organ_n_min"], N["tms_organ_n_max"] = int(o.n.min()), int(o.n.max())
N["tms_limb_n"] = int(o.loc["Limb_Muscle", "n"])
N["tms_limb_median_cpm"] = round(float(o.loc["Limb_Muscle", "median_cpm"]), 2)
N["tms_limb_mean_cpm"] = round(float(o.loc["Limb_Muscle", "mean_cpm"]), 2)
N["tms_limb_reads"] = int(o.loc["Limb_Muscle", "reads"])
N["tms_limb_frac_detected"] = round(float(o.loc["Limb_Muscle", "frac_detected"]), 3)
lm = pd.read_csv(RES / "tms_limb_muscle_samples.tsv", sep="\t")
assert len(lm) == N["tms_limb_n"] and int(lm.reads_Arhgap36.sum()) == N["tms_limb_reads"]
N["tms_limb_n_detected"] = int((lm.reads_Arhgap36 > 0).sum())   # samples with at least one read
N["tms_limb_max_reads"] = int(lm.reads_Arhgap36.max())
N["tms_brain_n"] = int(o.loc["Brain", "n"])
N["tms_brain_median_cpm"] = round(float(o.loc["Brain", "median_cpm"]), 1)
N["tms_brain_frac_detected"] = round(float(o.loc["Brain", "frac_detected"]), 3)
# organs tied at the same median share a rank (method "min"); limb muscle is tied with others at the lowest median
N["tms_limb_rank_min"] = int(o.median_cpm.rank(ascending=False, method="min")["Limb_Muscle"])
N["tms_n_organs_at_lowest_median"] = int((o.median_cpm == o.median_cpm.min()).sum())
N["tms_limb_at_lowest_median"] = bool(o.loc["Limb_Muscle", "median_cpm"] == o.median_cpm.min())
t = pd.read_csv(RES / "tms_limb_muscle_trend.tsv", sep="\t").set_index("gene")
for g, r in t.iterrows():
    N[f"tms_{g}_rho"] = round(float(r.rho_age), 2)
    N[f"tms_{g}_p"] = float(f"{r.p_age:.2g}")
    N[f"tms_{g}_median_cpm"] = round(float(r.median_cpm), 2)
    N[f"tms_{g}_max_age_median_cpm"] = round(float(r.max_age_median_cpm), 2)
N["tms_n_ages"] = int(t.loc["Arhgap36", "n_ages"])
ages = [int(x) for x in t.loc["Arhgap36", "ages"].split(",")]
N["tms_age_min_months"], N["tms_age_max_months"] = min(ages), max(ages)

json.dump(N, open(AN / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
