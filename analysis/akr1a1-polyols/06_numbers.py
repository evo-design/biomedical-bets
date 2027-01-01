#!/usr/bin/env python3
"""Merge the per-step number files into numbers.json (keys prefixed by source script) and add derived values."""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
R = HERE / "results"
src = {"locus (02_locus.py)": "numbers_locus.json", "metabolome (03_metabolome.py)": "numbers_metabolome.json",
       "catalog (04_catalog.py)": "numbers_catalog.json", "gtex_vep (05_gtex_vep.py)": "numbers_gtex_vep.json"}
out = {k: json.load(open(R / f)) for k, f in src.items()}

loc, met, cat = out["locus (02_locus.py)"], out["metabolome (03_metabolome.py)"], out["catalog (04_catalog.py)"]
eaf = met["eaf_G_clsa_erythritol"]
pan = met["panel"]
der = {
    # carriers of at least one Ser52 allele under Hardy-Weinberg proportions, from the CLSA allele frequency
    "carrier_frac_clsa": round(1 - (1 - eaf) ** 2, 3),
    "ser_allele_pct_clsa": round(100 * eaf, 1),
    "ser_allele_pct_1000g_eur": round(100 * loc["af_G_eur"], 1),
    "r2_lead_2dp": round(loc["r2_named"]["rs72692616"], 2),
    "r2_metsim_lead_2dp": round(loc["r2_named"]["rs72690839"], 2),
    "r2_tesk2_lead_2dp": round(loc["r2_named"]["rs72686491"], 2),
    "r2_secondary_clump_2dp": round(loc["r2_named"]["rs56174961"], 2),
    "ribitol_over_erythritol_beta": round(pan["ribitol"]["beta"] / pan["erythritol"]["beta"], 1),
    "sorbitol_over_erythritol_beta_pct": round(100 * pan["mannitol/sorbitol"]["beta"] / pan["erythritol"]["beta"]),
    "gulonate_detectable_pct_of_erythritol": round(100 * met["gulonate_test"]["detectable_frac_of_erythritol"]),
    "bonferroni_p_2sig": float(f"{met['bonferroni_p']:.2g}"),
    "ribitol_cond_outlier_distance_mb": round((loc["ribitol"]["cond_max_pos"] - 45566639) / 1e6, 2),
    # lowest r^2 with rs2229540 among the catalog lead rows of Fig. 2C, rounded down for "r^2 >= x" in the caption
    "cohort_rows_min_r2_floor_2dp": math.floor(100 * cat["cohort_rows_min_r2"]) / 100,
}
out["derived (06_numbers.py)"] = der
json.dump(out, open(HERE / "numbers.json", "w"), indent=1)
print(json.dumps(der, indent=1))
