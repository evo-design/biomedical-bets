#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (results of step 1 plus a few derived values)."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
L = json.load(open(HERE / "results" / "lookups.json"))


def g(var, cohort, ep):
    return L[f"{var} | {cohort} | {ep}"]


ARTERIAL = ("I9_STR", "C_STROKE", "I9_TIA", "I9_MI_STRICT", "I9_CHD", "I9_IHD")
fg_str = g("Basel", "FinnGen", "I9_STR")
fg_vte = g("Basel", "FinnGen", "I9_VTE")
uk_str = g("Basel", "UK Biobank", "I9_STR")
coag = g("Basel", "FinnGen", "D3_COAGOTHER")
derived = {
    # carriers in the FinnGen venous thromboembolism analysis, rounded to the nearest hundred for the text
    "finngen_carriers_vte_rounded": round(fg_vte["carriers"], -2),
    "finngen_carriers_stroke": fg_str["carriers"],
    # carriers in the six FinnGen arterial analyses (they differ because each endpoint excludes different controls),
    # rounded to the nearest hundred for the text
    "finngen_carriers_arterial_min_rounded": round(min(g("Basel", "FinnGen", e)["carriers"] for e in ARTERIAL), -2),
    "finngen_carriers_arterial_max_rounded": round(max(g("Basel", "FinnGen", e)["carriers"] for e in ARTERIAL), -2),
    "finngen_max_excess_stroke_pct": 100 * fg_str["max_abs_excess"],
    "finngen_max_excess_stroke_cases": fg_str["max_abs_excess"] * fg_str["carriers"],
    "finngen_excess_stroke_if_OR2_pct": 100 * fg_str["abs_excess_if_OR2"],
    "finngen_stroke_prevalence_pct": 100 * fg_str["prevalence"],
    "finngen_coag_diagnosis_carrier_cases": coag["carrier_cases"],
    "finngen_coag_diagnosis_share_of_carriers_pct": 100 * coag["carrier_cases"] / coag["carriers"],
    "ukbb_carriers_one_in": 1 / (2 * uk_str["af"]),
    "finngen_carriers_one_in": 1 / (2 * fg_str["af"]),
    # rounded to the nearest ten for the text ("about 1 in 140", "about 1 in 380")
    "ukbb_carriers_one_in_rounded": round(1 / (2 * uk_str["af"]), -1),
    "finngen_carriers_one_in_rounded": round(1 / (2 * fg_str["af"]), -1),
    # smallest power to detect an odds ratio of 2 across the FinnGen arterial endpoints
    "finngen_arterial_min_power_OR2": min(g("Basel", "FinnGen", e)["power_OR2"]
                                          for e in ARTERIAL),
}
numbers = dict(lookups={k: v for k, v in L.items() if " | " in k}, antithrombin_activity=L["antithrombin_activity"],
               basel_variant_record=L["basel_variant_record"], derived=derived)
json.dump(numbers, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(derived, indent=1))
