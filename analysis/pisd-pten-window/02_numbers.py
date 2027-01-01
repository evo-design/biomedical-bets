#!/usr/bin/env python3
"""Step 02: collect every number shown on the page into numbers.json (from results/ only)."""
import json

import pandas as pd

from common import HERE, RES

c = json.load(open(RES / "compute.json"))
A = pd.read_csv(RES / "assoc.tsv", sep="\t")
L = pd.read_csv(RES / "lineage.tsv", sep="\t").set_index("lineage")
N = {"compute": c}


def pick(analysis, gene, covariates, exposure="loss"):
    r = A[(A.analysis == analysis) & (A.gene == gene) & (A.covariates == covariates) & (A.exposure == exposure)]
    if len(r) != 1:
        raise KeyError((analysis, gene, covariates, exposure, len(r)))
    return r.iloc[0]


assoc = {}
for _, r in A.iterrows():
    assoc[f"{r.analysis}_{r.gene}_{r.covariates}"] = {k: (float(r[k]) if k not in ("n", "exposed", "k") else int(r[k]))
                                                      for k in ("n", "exposed", "r", "p", "lo", "hi", "k", "med_loss",
                                                                "med_other", "shift", "frac_strong_loss",
                                                                "frac_strong_other")}
N["assoc"] = assoc
N["lineage"] = {k: {kk: float(vv) for kk, vv in v.items()} for k, v in L.to_dict(orient="index").items()}

# headline values, rounded as shown on the page
h = {}
for key, (an, g, cs) in {
        "pisd_main": ("main", "PISD", "lineage_sex_screen"), "pisd_lineage": ("main", "PISD", "lineage"),
        "pisd_lineage_sex": ("main", "PISD", "lineage_sex"), "pisd_essential": ("main", "PISD", "lineage_sex_screen_essential"),
        "pik3cb_main": ("main", "PIK3CB", "lineage_sex_screen"), "pik3cb_lineage": ("main", "PIK3CB", "lineage"),
        "pik3ca_main": ("main", "PIK3CA", "lineage_sex_screen"), "pcyt2_main": ("main", "PCYT2", "lineage_sex_screen"),
        "pcyt2_lineage": ("main", "PCYT2", "lineage"), "etnk1_main": ("main", "ETNK1", "lineage_sex_screen"),
        "pisd_myc_high": ("myc_high", "PISD", "lineage"), "pisd_myc_low": ("myc_low", "PISD", "lineage"),
        "pik3cb_myc_high": ("myc_high", "PIK3CB", "lineage"), "pik3cb_myc_low": ("myc_low", "PIK3CB", "lineage"),
        "pisd_uncorrected": ("uncorrected", "PISD", "lineage"), "pik3cb_uncorrected": ("uncorrected", "PIK3CB", "lineage"),
        "pisd_ps": ("projectscore", "PISD", "lineage_sex"), "pik3cb_ps": ("projectscore", "PIK3CB", "lineage_sex"),
        "pisd_d2": ("demeter2", "PISD", "lineage_sex")}.items():
    r = pick(an, g, cs)
    h[key] = round(float(r.r), 3)
    h[key + "_p"] = float(f"{r.p:.2g}")
    h[key + "_n"] = int(r.n)
    h[key + "_exposed"] = int(r.exposed)
    h[key + "_lo"] = round(float(r.lo), 3)
    h[key + "_hi"] = round(float(r.hi), 3)
for key, g in [("pisd_biallelic", "PISD"), ("pik3cb_biallelic", "PIK3CB")]:
    r = pick("biallelic", g, "lineage", "biallelic")
    h[key] = round(float(r.r), 3)
    h[key + "_p"] = float(f"{r.p:.2g}")
for key, g in [("pisd", "PISD"), ("pik3cb", "PIK3CB"), ("pik3ca", "PIK3CA"), ("pcyt2", "PCYT2")]:
    r = pick("main", g, "lineage")
    h[key + "_med_loss"] = round(float(r.med_loss), 3)
    h[key + "_med_other"] = round(float(r.med_other), 3)
    h[key + "_shift"] = round(float(r["shift"]), 3)
    h[key + "_pct_strong_loss"] = round(100 * float(r.frac_strong_loss), 1)
    h[key + "_pct_strong_other"] = round(100 * float(r.frac_strong_other), 1)
h["pisd_pct_strong_all"] = round(100 * c["frac_strong"], 1)
h["pisd_mwu_p"] = float(f'{c["mwu_p"]:.2g}')
h["pisd_p10"] = round(c["p10"], 2)
h["pisd_pct_loss_below_p10"] = round(100 * c["frac_loss_below_p10"], 1)
h["gw_pisd_pct"] = round(c["gw_PISD_pct"], 1)
h["gw_pisd_r"] = round(c["gw_PISD_r"], 3)
h["n_other"] = c["n"] - c["n_loss"]
h["alt_r"] = round(c["alt_r"], 3)
h["alt_p"] = float(f'{c["alt_p"]:.2g}')
h["d2_pisd_median"] = round(c["d2_pisd_median"], 2)
h["d2_pisd_min"] = round(c["d2_pisd_min"], 2)
for lin, key in [("Lymphoid", "lymphoid"), ("Ovary/Fallopian Tube", "ovary"), ("Uterus", "uterus"), ("Bowel", "bowel"),
                 ("CNS/Brain", "cns")]:
    h[f"lineage_{key}_shift"] = round(L.loc[lin, "shift"], 2)
    h[f"lineage_{key}_loss"] = int(L.loc[lin, "loss"])
    h[f"lineage_{key}_p"] = float(f'{L.loc[lin, "mwu_p"]:.2g}')
h["n_lineages_tested"] = int(len(L))
h["pisd_shift_abs"] = abs(h["pisd_shift"])
h["pisd_median_all"] = round(c["pisd_median_all"], 3)
h["gw_median_r"] = round(c["gw_median_r"], 3)
N["headline"] = h

with open(HERE / "numbers.json", "w") as f:
    json.dump(N, f, indent=1, sort_keys=True)
print("02_numbers: wrote numbers.json")
