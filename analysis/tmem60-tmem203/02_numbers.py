#!/usr/bin/env python3
"""Step 02: collect the values shown on the page into numbers.json, with 95% intervals for the Spearman correlations."""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
n1 = json.loads((RES / "numbers_01.json").read_text())
out = dict(n1)

# 95% intervals for Spearman rho (Fisher z with the Bonett-Wright standard error)
ci = {}
for k, v in n1.items():
    if k.endswith("_rho") and k.replace("_rho", "_n") in n1:
        n = n1[k.replace("_rho", "_n")]
        se = np.sqrt((1 + v * v / 2) / (n - 3))
        lo, hi = np.tanh(np.arctanh(v) - 1.96 * se), np.tanh(np.arctanh(v) + 1.96 * se)
        ci[k.replace("_rho", "_ci")] = [float(lo), float(hi)]
out.update(ci)
out["eff_TMEM60_pct_below_m05"] = 100 * n1["eff_TMEM60_n_below_m05"] / n1["eff_TMEM60_n"]
out["ky_overlap_av_n"] = n1["ky_n_models"] - n1["kyonly_n_models"]
out["gls_TMEM60_ratio_second_to_third"] = n1["gls_TMEM60_JKAMP_z"] / n1["gls_TMEM60_third_z"]
out["parameters"] = {"min_present_fraction": 0.9, "max_missing_fraction_gls": 0.05, "effect_threshold": -0.5,
                     "ci_level_pct": 95}
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(f"numbers.json: {len(out)} entries")
