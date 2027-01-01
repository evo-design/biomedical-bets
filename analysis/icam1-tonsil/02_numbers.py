#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (results of 01_analysis.py plus values derived here)."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
R = HERE / "results"
a = json.load(open(R / "analysis.json"))
ep = pd.read_csv(R / "endpoints.tsv", sep="\t").set_index("endpoint")
pq = pd.read_csv(R / "pqtl.tsv", sep="\t")

endpoints = {e: dict(beta=r.BETA, se=r.SE, p=r.P, OR=round(r.OR, 3), OR_2dp=round(r.OR, 2), OR_lo=round(r.OR_lo, 2),
                     OR_hi=round(r.OR_hi, 2), n_cases=int(r.n_cases), n_controls=int(r.n_controls), rank=int(r["rank"]))
             for e, r in ep.iterrows()}
pqtl = {f"{r.platform} {r.variant}": dict(beta=r.beta, se=r.se, p=r.p, n=int(r.n), expected_carriers=round(r.expected_carriers))
        for r in pq.itertuples()}
# members of the two specificity groups of the primary comparison, from the full PheWAS table
ph = pd.read_csv(R / "icam1_lof_phewas.tsv", sep="\t").set_index("PHENO")
SETS = {"U": ["J10_UPPERINFEC", "J10_ACUTEUPPERINFEC", "J10_COLD", "J10_SINUSITIS", "J10_CHRONSINUSITIS", "J10_TONSILLITIS",
              "J10_CHRONRHINITIS", "H8_MED_SUPP"],
        "C": ["N14_CYSTITIS", "AB1_ERYSIPELAS", "L12_CELLULITIS", "AB1_INTESTINAL_INFECTIONS", "AB1_ZOSTER", "AB1_HERPES_SIMPLEX"]}
set_members = {f"{k} {e}": dict(beta=float(ph.loc[e, "BETA"]), p=float(ph.loc[e, "P"]), OR_2dp=round(float(ph.loc[e, "OR"]), 2),
                                n_cases=int(ph.loc[e, "n_cases"]))
               for k, es in SETS.items() for e in es}
for k, es in SETS.items():
    if len(es) != a[f"set_{k}"]["n"]:
        raise RuntimeError(f"set {k} here has {len(es)} endpoints, 01_analysis.py used {a[f'set_{k}']['n']}")
sv = a["single_variant"]
fs_main = sv["J10_CHRONTONSADEN 19_10283576_C_CG"]
gn = a["gnomad_frameshift_exome"]
derived = {
    "af_main_pct": round(100 * a["a1freq_main"], 3),
    "fs_af_cases_pct": round(100 * fs_main["af_cases"], 2), "fs_af_controls_pct": round(100 * fs_main["af_controls"], 2),
    "carrier_pct": round(100 * (1 - (1 - a["a1freq_main"]) ** 2), 2),
    "one_in_n_carriers": round(1 / (1 - (1 - a["a1freq_main"]) ** 2)),
    "gnomad_fin_af_pct": round(100 * gn["fin"]["af"], 2),
    "gnomad_nfe_one_in_n_alleles": round(1 / gn["nfe"]["af"] / 1e6, 1),   # millions of alleles per copy
    "set_U_beta": a["set_U"]["beta"], "set_C_beta": a["set_C"]["beta"], "z_C_minus_U": a["z_C_minus_U"],
    "set_U_OR": round(a["set_U"]["OR"], 2), "set_C_OR": round(a["set_C"]["OR"], 2),
    "ratio_main_to_sets": [round(a["ratio_main_to_set_U"]), round(a["ratio_main_to_set_C"])],
    "susie_pip_fs": a["susie_members"]["19_10283576_C_CG"], "susie_pip_intronic": a["susie_members"]["19_10279738_T_C"],
    "susie_r2_fs_intronic": a["susie_lead_r2"]["19_10283576_C_CG"],
    "fs_intronic_distance_kb": round((10283576 - 10279738) / 1000, 1),
    "intronic_cdta_p": sv["J10_CHRONTONSADEN 19_10279738_T_C"]["p"],
    "intronic_af_pct": round(100 * sv["J10_CHRONTONSADEN 19_10279738_T_C"]["af"], 3),
    "fs_single_variant_cdta_OR": round(fs_main["OR"], 3), "fs_single_variant_cdta_p": fs_main["p"],
    "bonferroni_p": a["bonferroni_p"], "n_endpoints": a["n_endpoints"], "rank_main": a["rank_main"],
    "n_below_bonferroni": a["n_below_bonferroni"], "n_risk_below_bonferroni": a["n_risk_below_bonferroni"],
    "min_p_risk_direction": a["min_p_risk_direction"],
}
out = {"analysis (01_analysis.py)": a, "endpoints_burden": endpoints, "specificity_set_members": set_members, "pqtl_finngen_r10": pqtl, "derived (02_numbers.py)": derived}
json.dump(out, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True, default=float)
print(json.dumps(derived, indent=1, default=float))
print(json.dumps(endpoints, indent=1, default=float))
print(json.dumps(pqtl, indent=1, default=float))
