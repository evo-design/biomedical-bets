#!/usr/bin/env python3
"""Merge the per-step results into numbers.json and add the derived values quoted on the web page.

Reads results/lookups.tsv and results/ensembl_ld.json (01_lookups.py) and results/tests.json (02_tests.py).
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
T.pop("threshold_curve")

lookups = {}
for r in L.itertuples():
    key = f"{r.cohort}|{r.trait}|{r.variant}-{r.allele}"
    d = dict(beta=r.beta, se=r.se, z=r.z, p_reported=r.p_reported, p_wald=r.p_wald, ci_lo=r.ci_lo, ci_hi=r.ci_hi,
             allele_freq=None if pd.isna(r.allele_freq) else r.allele_freq, units=r.units)
    if r.units == "log OR":
        d.update(odds_ratio=math.exp(r.beta), or_ci=[math.exp(r.ci_lo), math.exp(r.ci_hi)],
                 odds_change_pct=100 * (math.exp(r.beta) - 1))
    for k in ("n", "n_cases", "n_controls"):
        v = getattr(r, k)
        if not pd.isna(v):
            d[k] = int(v)
    if r.allele_freq == r.allele_freq and r.allele_freq is not None:
        d["allele_freq_pct"] = 100 * r.allele_freq
    lookups[key] = {k: v for k, v in d.items() if v is not None}

E = json.loads((RES / "ensembl_ld.json").read_text())
ld, ens_release = E["ld"], E["ensembl_release"]


def lk(cohort, trait, var):
    return lookups[f"{cohort}|{trait}|{var}"]


MVP = "MVP African ancestry"
h, gl, d = (lk(MVP, t, "rs145091408-G") for t in ("HbA1c", "glucose", "T2D_250.2"))
derived = {
    "mvp_t2d_cases": d["n_cases"],
    "mvp_t2d_controls": d["n_controls"],
    "mvp_t2d_total": d["n_cases"] + d["n_controls"],
    "mvp_t2d_case_fraction_pct": 100 * T["mvp_t2d_case_fraction"],
    "mvp_t2d_or_2dp": round(d["odds_ratio"], 2),
    "mvp_t2d_odds_lower_pct": -d["odds_change_pct"],
    "mvp_g_freq_pct": h["allele_freq_pct"],
    "mvp_g_carrier_pct": 100 * (1 - (1 - h["allele_freq"]) ** 2),
    "observed_fraction_of_bound_pct": 100 * T["observed_fraction_of_bound"],
    "illustration_q12_per_100k": T["illustration"]["q12"]["change_per_100k"],
    "illustration_q6_per_100k": T["illustration"]["q6"]["change_per_100k"],
    "illustration_q20_per_100k": T["illustration"]["q20"]["change_per_100k"],
    "illustration_q12_noncarrier_pct": 100 * T["illustration"]["q12"]["frac_noncarrier"],
    "illustration_q12_het_pct": 100 * T["illustration"]["q12"]["frac_het"],
    "hba1c_z_abs": abs(h["z"]),
    "glucose_ci": [gl["ci_lo"], gl["ci_hi"]],
    "hap_tags_mvp_hba1c_range": [min(lk(MVP, "HbA1c", v)["beta"] for v in ("rs145091408-G", "rs11887523-A", "rs114686503-C")),
                                 max(lk(MVP, "HbA1c", v)["beta"] for v in ("rs145091408-G", "rs11887523-A", "rs114686503-C"))],
    "hap_tags_mvp_t2d_range": [min(lk(MVP, "T2D_250.2", v)["beta"] for v in ("rs145091408-G", "rs11887523-A", "rs114686503-C")),
                               max(lk(MVP, "T2D_250.2", v)["beta"] for v in ("rs145091408-G", "rs11887523-A", "rs114686503-C"))],
    "ensembl_release": ens_release,
}

out = dict(lookups=lookups, tests=T, ld=ld, derived=derived)
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True))
print(f"wrote {HERE / 'numbers.json'}")
