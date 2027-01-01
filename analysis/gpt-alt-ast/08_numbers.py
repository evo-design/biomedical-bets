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

ens = json.loads((RES / "ensembl_ld.json").read_text())
ld, ens_release = ens["ld"], ens["release"]


def lk(cohort, trait, var):
    return lookups[f"{cohort}|{trait}|{var}"]


MVP = "MVP African ancestry"
alt, ast = lk(MVP, "ALT", "rs73716220-A"), lk(MVP, "AST", "rs73716220-A")
ill = T["illustration_q10"]
derived = {
    "mvp_A_freq_pct": 100 * alt["allele_freq"],
    "mvp_carrier_pct": 100 * T["mvp_carrier_freq"],
    "mvp_ast_ci_abs_max_over_alt_abs": max(abs(ast["ci_lo"]), abs(ast["ci_hi"])) / abs(alt["beta"]),
    "ast_alt_ratio_pct": 100 * T["ast_per_alt"]["rs73716220"]["ast_per_alt"],
    "illustration_noncarrier_pct": 100 * ill["frac_noncarrier"],
    "illustration_het_pct": 100 * ill["frac_het"],
    "illustration_hom_pct": 100 * ill["frac_hom"],
    "illustration_change_per_100k": ill["change_per_100k"],
    "illustration_het_fewer_pct": 100 * (1 - ill["het_relative_to_noncarrier"]),
    "gnomad_af_pct": {k: 100 * v["af"] for k, v in T["gnomad_genomes"].items()},
    "gnomad_carrier_pct": {k: 100 * v["carrier"] for k, v in T["gnomad_genomes"].items()},
    "uganda_A_freq_pct": 100 * T["uganda_A_freq"],
    "ensembl_release": ens_release,
    "small_cohorts_n": sum(int(lk(c, "ALT", "rs73716220-A")["n"]) for c in ("DCC", "DDS", "AADM")),
}

out = dict(lookups=lookups, tests=T, ld=ld, derived=derived)
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True))
print(f"wrote {HERE / 'numbers.json'}")
