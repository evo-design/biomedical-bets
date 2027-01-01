"""Step 05: merge the per-step number files into numbers.json and add derived values.

Every number quoted on the web page is in numbers.json (or in cited_numbers.tsv when it comes from a paper or is a
parameter or identifier).
"""
import json

from common import HERE, RESULTS

STEPS = {"01_locus": "numbers_01.json", "02_eqtl": "numbers_02.json", "02b_gwascat": "numbers_02b.json",
         "03_coloc": "numbers_03.json", "04_pqtl": "numbers_04.json"}
out = {}
for step, fn in STEPS.items():
    out[step] = json.load(open(RESULTS / fn))

L, E, C, P = out["01_locus"], out["02_eqtl"], out["03_coloc"], out["04_pqtl"]
d = {}
# Results that would contradict the claim (listed in README.md under Controls); True means the claim fails
checks = {}
checks["clsa_reversed_or_absent"] = not (L["clsa_ethylmalonate_z"] >= 3)
checks["replication_reversed"] = any(L[f"{k}_z"] < 0 and L[f"{k}_p"] < 0.01
                                     for k in ("gckd_urine_ethylmalonate", "knight_plasma_ethylmalonate"))
checks["controls_move"] = (L["controls_max_abs_z"] >= L["controls_half_em_z"]
                           or L["top10_controls_max_abs_z"] >= L["controls_half_em_z"]
                           or L["controls_any_p_lt_1e8"])
checks["lyplal1_lowered"] = E["gtex_lyplal1_n_down"] > E["gtex_lyplal1_n_up"]
checks["neighbour_colocalises_lyplal1_does_not"] = (
    (C["coloc_lyplal1_dt_n_pp4_gt_0.8"] + C["coloc_lyplal1_as1_n_pp4_gt_0.8"] > 0)
    and C["coloc_lyplal1_n_pp4_gt_0.8"] == 0)
checks["protein_lowered"] = any(P[f"{k}_z"] < 0 and P[f"{k}_p"] < 1e-3
                                for k in ("pqtl_ages", "pqtl_interval", "pqtl_knight_csf", "pqtl_knight_plasma",
                                          "pqtl_aask"))
d["claim_checks"] = checks
d["any_claim_check_failed"] = any(checks.values())
# Ratios used in the text
d["controls_max_abs_z_fraction_of_em_z"] = round(L["controls_max_abs_z"] / L["clsa_ethylmalonate_z"], 2)
d["acads_butyrylcarnitine_fraction_of_em_z"] = round(L["acads_clsa_butyrylcarnitine_z"] / L["acads_em_abs_z"], 2)
out["derived"] = d

with open(HERE / "numbers.json", "w") as f:
    json.dump(out, f, indent=1, sort_keys=True)
    f.write("\n")
print(json.dumps(d, indent=1))
