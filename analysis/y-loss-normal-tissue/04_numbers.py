#!/usr/bin/env python3
"""Merge the per-step number files into numbers.json and add the derived values quoted in the text."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
R = HERE / "results"
out = {
    "oesophagus (02_oesophagus.py)": json.load(open(R / "numbers_oes.json")),
    "tissues (03_tissues.py)": json.load(open(R / "numbers_tissues.json")),
}
o = out["oesophagus (02_oesophagus.py)"]
t = out["tissues (03_tissues.py)"]
est = o["estimates"]
d = o["deep"]
der = {
    # pooled oesophagus: original donor-level null and the state-matched null (percent, 1 decimal)
    "oes_donor_exact_pct": round(100 * est["donor|all|exact"]["f"], 1),
    "oes_state_exact_pct": round(100 * est["donor_state|all|exact"]["f"], 1),
    # deeply sequenced oesophageal cells: Y-silent cells over dropout expectation
    "deep_fold_over_null": round(d["n_zero"] / d["expected_zero"]),
    "deep_per_1000": round(1000 * d["zY"], 1),
    "deep_expected_zero_2dp": round(d["expected_zero"], 2),
    # tissues: deep cells across the other epithelia
    "tissues_deep_fold_over_null": round(t["n_deep_zero"] / t["deep_expected_zero"]),
    # stricter negative binomial null: deep cells and the state-matched estimates (percent, 1 decimal)
    "deep_expected_zero_indep_2dp": round(d["expected_zero_indep"], 2),
    "deep_fold_over_indep": round(d["n_zero"] / d["expected_zero_indep"]),
    "tissues_deep_expected_zero_indep_1dp": round(t["deep_expected_zero_indep"], 1),
    "oes_indep_pct": {k: round(100 * v["f"], 1) for k, v in o["indep_null"].items()},
    # XIST in Y-silent male cells, oesophagus and Tabula Sapiens together
    "xist_yzero_n_total": o["xist"]["inf_yzero_n"] + t["tabula_xist"]["male_yzero_n"],
    "xist_yzero_pos_total": o["xist"]["inf_yzero_xist_pos"] + t["tabula_xist"]["male_yzero_xist_pos"],
    "tabula_female_xist_frac": t["tabula_xist"]["female_inf_xist_pos"] / t["tabula_xist"]["female_inf_n"],
    # activator expression in upper-layer cells and their Y expression relative to dividing cells
    "upper_vs_dividing_lamY_ratio": round(o["states"]["dividing"]["lam_y"] / o["states"]["upper"]["lam_y"], 1),
}
out["derived (04_numbers.py)"] = der
json.dump(out, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(der, indent=1))
