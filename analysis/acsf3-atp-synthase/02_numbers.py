#!/usr/bin/env python3
"""Step 02: collect every number quoted on the page into numbers.json, with derived values computed here.

Reads results/numbers_01.json and results tables (step 01); writes analysis/acsf3-atp-synthase/numbers.json.
"""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
n1 = json.loads((RES / "numbers_01.json").read_text())

d = {}
d["atp5l_pos_mitocarta_pct"] = 100 * n1["spec_ATP5L_pos_mitocarta_frac"]
d["genome_mitocarta_pct"] = 100 * n1["spec_ATP5L_genome_mitocarta_frac"]
d["atp5l_n_ge_acsf3_not_mitocarta"] = n1["spec_ATP5L_n_ge_acsf3"] - n1["spec_ATP5L_n_ge_acsf3_mitocarta"]
prof = pd.read_csv(RES / "acsf3_profile.tsv", sep="\t")
cv = prof[prof["query"].isin(["ATP5L", "ATP5J", "ATPAF2"])]
d["cv_qgi_min"], d["cv_qgi_max"] = float(cv["qgi"].min()), float(cv["qgi"].max())
d["cv_lfc_min"], d["cv_lfc_max"] = float(cv["lfc_in_query"].min()), float(cv["lfc_in_query"].max())
d["cv_fdr_max"] = float(cv["fdr"].max())
d["cv_all_dmf_above_less_fit_single"] = bool((cv["dmf"] > cv["less_fit_single"]).all())
d["cv_dmf_minus_query_smf_min"] = float((cv["dmf"] - cv["query_smf"]).min())
sig_neg = prof[(prof["fdr"] < 0.05) & (prof["qgi"] < 0)]
d["acsf3_neg_fdr05_qgi_min"], d["acsf3_neg_fdr05_qgi_max"] = float(sig_neg["qgi"].min()), float(sig_neg["qgi"].max())
cmp_ = pd.read_csv(RES / "mechanism_comparators.tsv", sep="\t")
sdh = cmp_[cmp_["gene"].isin(["SDHA", "SDHB", "SDHC", "SDHD"])]
d["sdh_mean_cv_qgi_min"], d["sdh_mean_cv_qgi_max"] = float(sdh["mean_cv_qgi"].min()), float(sdh["mean_cv_qgi"].max())
d["sdh_pct_min"], d["sdh_pct_max"] = float(sdh["pct_mean_cv_qgi"].min()), float(sdh["pct_mean_cv_qgi"].max())
mtfas = cmp_[cmp_["gene"].isin(["MCAT", "OXSM", "MECR"])]
d["mtfas_mean_cv_qgi_max"] = float(mtfas["mean_cv_qgi"].max())
d["mtfas_pct_min"], d["mtfas_pct_max"] = float(mtfas["pct_mean_cv_qgi"].min()), float(mtfas["pct_mean_cv_qgi"].max())
d["acsf3_over_sdhb_ratio"] = n1["acsf3_mean_cv_qgi"] / float(sdh["mean_cv_qgi"].max())
cen = pd.read_csv(RES / "centroid_correction.tsv", sep="\t")
d["cv_corrected_drop_max"] = float((cen.loc[cen["query"].isin(["ATP5L", "ATP5J", "ATPAF2"]), "qgi_published"]
                                    - cen.loc[cen["query"].isin(["ATP5L", "ATP5J", "ATPAF2"]), "qgi_corrected"]).max())
to = pd.read_csv(RES / "to2019_k562.tsv", sep="\t")
d["to_ci_median_z_min"], d["to_ci_median_z_max"] = float(to["ci_median_z"].min()), float(to["ci_median_z"].max())
d["acsf3_wt_rich_abs"] = abs(n1["acsf3_smf_rich"])
tol = pd.read_csv(RES / "tolerable_suppressors_top40.tsv", sep="\t")
d["mild_above_n_mitocarta"] = int(tol.loc[tol["rank"] < n1["mild_acsf3_rank"], "mitocarta"].sum())

out = {"01_compute": n1, "02_derived": d}
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(json.dumps(d, indent=1, sort_keys=True))
