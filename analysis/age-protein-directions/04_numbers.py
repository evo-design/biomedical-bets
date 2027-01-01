#!/usr/bin/env python3
"""Step 4: collect the values shown on the page into numbers.json (rounded as displayed)."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
T = json.load(open(RES / "tally.json"))
C = json.load(open(RES / "cao_tally.json"))


def r(x, d):
    return round(float(x), d)


def tally(x):
    out = {k: x[k] for k in ("aligned", "opposed") if k in x}
    for k in ("mixed", "units"):
        if k in x:
            out[k] = x[k]
    if "no_age_association" in x:
        out["no_age_association"] = x["no_age_association"]
        out["causal_pairs"] = x["causal_pairs"]
        out["proteins"] = x["proteins"]
    out["n_classified"] = x["aligned"] + x["opposed"]
    out["fraction_aligned"] = r(x["fraction_aligned"], 3)
    out["fraction_aligned_2dp"] = r(x["fraction_aligned"], 2)
    out["fraction_opposed_pct"] = r(100 * x["opposed"] / (x["aligned"] + x["opposed"]), 1)
    out["fraction_aligned_pct"] = r(100 * x["fraction_aligned"], 1)
    out["ci_low"] = r(x["ci_low"], 3)
    out["ci_high"] = r(x["ci_high"], 3)
    out["ci_low_2dp"] = r(x["ci_low"], 2)
    out["ci_high_2dp"] = r(x["ci_high"], 2)
    out["ci_low_pct"] = r(100 * x["ci_low"], 0)
    out["ci_high_pct"] = r(100 * x["ci_high"], 0)
    out["p"] = r(x["p"], 3)
    out["p_2dp"] = r(x["p"], 2)
    return out


N = {
    "lehallier (02_tally.py)": T["lehallier"],
    "credible_sets (02_tally.py)": T["credible_sets"],
    "discovery UKB-PPP x FinnGen R12 (02_tally.py)": tally(T["discovery"]),
    "discovery_by_gene (02_tally.py)": T["discovery_by_gene"],
    "quadrants (02_tally.py)": T["quadrants"],
    "single_endpoint_proteins (02_tally.py)": T["single_endpoint"],
    "somascan INTERVAL x FinnGen R12 (02_tally.py)": tally(T["somascan"]),
    "gwas_catalog UKB-PPP x GWAS Catalog (02_tally.py)": tally(T["gwas_catalog"]),
    "fg_gc_agreement (02_tally.py)": T["fg_gc_agreement"],
    "agreeing_subset (02_tally.py)": tally(T["agreeing_subset"]),
    "exploratory (02_tally.py)": {k: tally(T[k]) for k in ("expl_strong_age", "expl_no_cardiovascular", "expl_no_cancer",
                                                            "expl_two_endpoints", "expl_top_credible_set", "expl_minus_doubtful")},
    "base_rate (02_tally.py)": {**{k: T["base_rate"][k] for k in ("age_hit", "age_n", "nonage_hit", "nonage_n")},
                                "odds_ratio": r(T["base_rate"]["odds_ratio"], 2), "p": r(T["base_rate"]["p"], 2),
                                "age_hit_pct": r(100 * T["base_rate"]["age_hit"] / T["base_rate"]["age_n"], 1),
                                "nonage_hit_pct": r(100 * T["base_rate"]["nonage_hit"] / T["base_rate"]["nonage_n"], 1)},
    "positive_controls (02_tally.py)": T["positive_controls"],
    "cao2025 bonferroni (03_cao.py)": tally(C["bonferroni"]),
    "cao2025 fdr (03_cao.py)": tally(C["fdr"]),
}
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print("wrote numbers.json")
