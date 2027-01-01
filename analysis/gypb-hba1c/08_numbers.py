#!/usr/bin/env python3
"""Merge the per-step results into numbers.json and add the derived values quoted on the web page.

Reads results/lookups.tsv and results/ensembl_ld.json (01_lookups.py) and results/tests.json (02_tests.py) only.
Writes numbers.json.
"""
import json
import math
from pathlib import Path

import pandas as pd


HERE = Path(__file__).resolve().parent
RES = HERE / "results"

L = pd.read_csv(RES / "lookups.tsv", sep="\t")
T = json.loads((RES / "tests.json").read_text())

lookups = {}
for r in L.itertuples():
    key = f"{r.cohort}|{r.trait}|{r.variant}-{r.allele}"
    d = dict(beta=r.beta, se=r.se, z=r.z, p_reported=r.p_reported, p_wald=r.p_wald, ci_lo=r.ci_lo, ci_hi=r.ci_hi,
             allele_freq=None if pd.isna(r.allele_freq) else r.allele_freq, units=r.units)
    if r.units == "log OR":
        d.update(odds_ratio=math.exp(r.beta), or_ci=[math.exp(r.ci_lo), math.exp(r.ci_hi)])
    for k in ("n", "n_cases", "n_controls"):
        v = getattr(r, k)
        if not pd.isna(v):
            d[k] = int(v)
    lookups[key] = {k: v for k, v in d.items() if v is not None}

E = json.loads((RES / "ensembl_ld.json").read_text())
ld, ens_release = E["ld"], E["release"]


def lk(cohort, trait, var):
    return lookups[f"{cohort}|{trait}|{var}"]


MVP, PAN = "MVP European ancestry", "UK Biobank European ancestry"
h, gl = lk(MVP, "HbA1c", "rs7679687-T"), lk(MVP, "glucose", "rs7679687-T")
mag = T["magic_fg_per_hba1c"]
ill = T["illustration"]
neglog10 = {}
for r in L.itertuples():
    if r.source == "Pan-UKBB" and "-log10 p" in str(r.note):
        neglog10[f"{r.trait}|{r.variant}"] = float(str(r.note).split("-log10 p ")[1])
derived = {
    "mvp_T_freq_pct": 100 * h["allele_freq"],
    "ukb_T_freq_pct": 100 * lk(PAN, "HbA1c", "rs7679687-T")["allele_freq"],
    "carrier_pct": {k: 100 * v for k, v in T["carrier_freq"].items()},
    "mvp_glucose_per_hba1c_gypb": T["mvp_glucose_per_hba1c"]["rs7679687"],
    "pan_glucose_per_hba1c_gypb": lk(PAN, "glucose", "rs7679687-T")["beta"] / lk(PAN, "HbA1c", "rs7679687-T")["beta"],
    "magic_fg_per_hba1c_gypb": mag["rs7679687"]["ratio"],
    "illustration_excess_per_100k": {k: v["excess_per_100k"] for k, v in ill.items()},
    "pan_neglog10_p": neglog10,
    "t2d_odds_pct": {c: 100 * (math.exp(lk(c, t, "rs7679687-T")["beta"]) - 1)
                     for c, t in ((MVP, "T2D_250.2"), ("FinnGen", "T2D"), (PAN, "T2D_250.2"))},
    "ensembl_release": ens_release,
    "magic_share_lead_pct": [100 * x for x in T["magic_implied_glycaemic_share_lead"]],
    "magic_share_upper_pct": {k: 100 * v for k, v in T["magic_glycaemic_share_upper"].items()},
    "hk1_weight_pct": {k: 100 * v["red_cell_weights"]["rs17476364"] for k, v in T["t2d_per_sd_hba1c"].items()},
    "gypb_vs_spta1_ank1_z_range": [min(v["gypb_vs_each_red_cell_z"][r] for v in T["t2d_per_sd_hba1c"].values()
                                       for r in ("rs857691", "rs4737009")),
                                   max(v["gypb_vs_each_red_cell_z"][r] for v in T["t2d_per_sd_hba1c"].values()
                                       for r in ("rs857691", "rs4737009"))],
}

out = dict(lookups=lookups, tests=T, ld=ld, derived=derived)
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True))
print(f"wrote {HERE / 'numbers.json'}")
