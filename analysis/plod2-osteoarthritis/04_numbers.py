"""Merge results/*.json into numbers.json, with the derived values the web page shows.

    python3 -I analysis/plod2-osteoarthritis/04_numbers.py
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402

A = REPO / "analysis" / "plod2-osteoarthritis"
R = A / "results"
lof = json.load(open(R / "lof.json"))
reg = json.load(open(R / "region.json"))
ukb = json.load(open(R / "ukb.json"))

E = lof["endpoints"]
st = reg["assoc"]["stop"]
d = {
    "any_oa_or_2dp": round(E["M13_ARTHROSIS_INCLAVO"]["OR"], 2),
    "hip_or_2dp": round(E["M13_ARTHTROSIS_COX"]["OR"], 2),
    "knee_or_2dp": round(E["M13_ARTHROSIS_KNEE"]["OR"], 2),
    "lower_odds_any_pct": round(E["M13_ARTHROSIS_INCLAVO"]["lower_odds_pct"]),
    "lower_odds_hip_pct": round(E["M13_ARTHTROSIS_COX"]["lower_odds_pct"]),
    "lower_odds_knee_pct": round(E["M13_ARTHROSIS_KNEE"]["lower_odds_pct"]),
    "allele_freq_pct": 100 * E["M13_ARTHROSIS_INCLAVO"]["A1FREQ"],
    "af_cases_pct": 100 * st["M13_ARTHROSIS_INCLAVO"]["af_cases"],
    "af_controls_pct": 100 * st["M13_ARTHROSIS_INCLAVO"]["af_controls"],
    "intergenic_distance_kb": (reg["assoc"]["stop"]["M13_ARTHROSIS_INCLAVO"]["pos"]
                               - reg["assoc"]["intergenic"]["M13_ARTHROSIS_INCLAVO"]["pos"]) / 1000,
    "bonferroni_all_oa_protective": lof["n_bonferroni_protective"] == lof["n_bonferroni"],
    "ukb_power_hip_pct": 100 * ukb["power"]["finngen_hip"]["power"],
    "ukb_power_any_pct": 100 * ukb["power"]["finngen_any"]["power"],
    "mediation_pred_or": reg["mediation"]["rs6801418_oa_pred_OR"],
}
out = {"lof": lof, "region": reg, "ukb": ukb, "derived": d}
json.dump(out, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(d, indent=1))
