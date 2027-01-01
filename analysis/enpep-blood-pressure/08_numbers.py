#!/usr/bin/env python3
"""Merge the per-step number files into numbers.json (keys prefixed by source script) and add derived values used
in the web text (rounded estimates, percentages, carrier frequency)."""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
R = HERE / "results"
src = {"sumstats (01_sumstats.py)": "numbers_sumstats.json",
       "public_rows (02_public_rows.py)": "numbers_public_rows.json",
       "gtex (03_gtex.py)": "numbers_gtex.json"}
out = {k: json.load(open(R / f)) for k, f in src.items()}

s = out["sumstats (01_sumstats.py)"]
p = out["public_rows (02_public_rows.py)"]
g = out["gtex (03_gtex.py)"]
# rs2087160 stands in for rs6818198 in CSF. Ensembl LD gives r2 without phase, so check from allele frequencies that
# rs2087160-T travels with rs6818198-A: their frequencies must agree (the opposite coupling would give 1 - f).
lead = s["csf_common_lead"]
if lead["rsid"] != "rs2087160" or lead["effect_allele"] != "T":
    raise RuntimeError(f"CSF common lead is not rs2087160-T: {lead}")
f_t, f_a = lead["eaf"], p["finngen_htn_rs6818198"]["af_alt"]
if not abs(f_t - f_a) < abs(f_t - (1 - f_a)):
    raise RuntimeError(f"rs2087160-T ({f_t}) does not pair with rs6818198-A ({f_a}) by frequency")
af = p["ot_af_nfe"]
carrier = 2 * af * (1 - af)
csf = s["csf_stop"]
der = {
    "csf_beta_2dp": round(csf["beta"], 2),
    "csf_se_2dp": round(csf["se"], 2),
    "csf_ci_2dp": [round(csf["ci_lo"], 2), round(csf["ci_hi"], 2)],
    "csf_expected_carriers": round(2 * csf["eaf"] * csf["n"]),
    "csf_common_lead_beta_2dp": round(s["csf_common_lead"]["beta"], 2),
    "sbp_teixeira_beta_2dp": round(s["sbp_teixeira_stop"]["beta"], 2),
    "sbp_teixeira_se_2dp": round(s["sbp_teixeira_stop"]["se"], 2),
    "sbp_teixeira_ci_2dp": [round(s["sbp_teixeira_stop"]["ci_lo"], 2), round(s["sbp_teixeira_stop"]["ci_hi"], 2)],
    "af_nfe_pct_1dp": round(100 * af, 1),
    "carrier_freq_nfe": round(carrier, 4),
    "carrier_one_in": round(1 / carrier),
    "finngen_htn_or_pct": round(100 * (p["finngen_htn_stop"]["or"] - 1)),
    "finngen_htn_or_2dp": [round(p["finngen_htn_stop"][k], 2) for k in ("or", "or_lo", "or_hi")],
    "ukb_htn_or_pct": round(100 * (p["ot_htn_backman"]["or"] - 1)),
    "ukb_htn_or_2dp": [round(p["ot_htn_backman"][k], 2) for k in ("or", "or_lo", "or_hi")],
    "finngen_rs6818198_or_2dp": [round(p["finngen_htn_rs6818198"][k], 3) for k in ("or", "or_lo", "or_hi")],
    "finngen_rs6818198_or_lower_pct_1dp": round(100 * (1 - p["finngen_htn_rs6818198"]["or"]), 1),
    "gtex_hypothalamus_nes_2dp": round(g["gtex_Brain_Hypothalamus"]["nes"], 2),
    "gtex_nacc_nes_2dp": round(g["gtex_Brain_Nucleus_accumbens_basal_ganglia"]["nes"], 2),
    "gtex_kidney_nes_2dp": round(g["gtex_Kidney_Cortex"]["nes"], 2),
    "gtex_cerebellum_nes_2dp": round(g["gtex_Brain_Cerebellum"]["nes"], 2),
    "csf_vs_plasma_somascan_ratio": round(csf["beta"] / p["gc_plasma_somascan_pietzner"]["beta"], 2),
    "proxy_rs2087160_T_freq_csf_3dp": round(f_t, 3),
    "proxy_rs6818198_A_freq_finngen_3dp": round(f_a, 3),
}
if not all(math.isfinite(v) for v in der.values() if isinstance(v, float)):
    raise RuntimeError(f"non-finite derived value: {der}")
out["derived (08_numbers.py)"] = der
json.dump(out, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(der, indent=1))
