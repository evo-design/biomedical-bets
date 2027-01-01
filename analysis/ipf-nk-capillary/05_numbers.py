#!/usr/bin/env python3
"""Merge results/n01.json, n02.json, and n03.json into analysis/ipf-nk-capillary/numbers.json and add the derived values
quoted in the web text (percentages, ranges). No computation on raw data happens here."""
from common import *

T = json.load(open(RES / "n02.json"))
SC = json.load(open(RES / "n03.json"))
SCORING = json.load(open(RES / "n01.json"))
S = T["strata"]
D = {}


def frac(c):
    return c[0] / c[1]


# NK-low prevalence: LTRC matrices and their controls
ltrc3 = ["GSE47460-GPL14550", "GSE47460-GPL6480", "GSE32537"]
D["ltrc3_ipf_pct_range"] = [100 * min(frac(S[s]["counts"]["IPF"]) for s in ltrc3),
                            100 * max(frac(S[s]["counts"]["IPF"]) for s in ltrc3)]
D["ltrc_hc_pct_range"] = [100 * min(frac(S[s]["counts"]["HC_LOO"]) for s in LTRC_STRATA),
                          100 * max(frac(S[s]["counts"]["HC_LOO"]) for s in LTRC_STRATA)]
D["pct_nklow"] = {s: {k: 100 * frac(v) for k, v in S[s]["counts"].items()} for s in S}
for grp in ["LTRC", "nonLTRC"]:
    D[f"{grp}_ipf_pct"] = 100 * T["site"][grp]["share_ipf"]
    D[f"{grp}_hc_pct"] = 100 * T["site"][grp]["share_hc"]
# decomposition
dec = T["decomp"]
D["share_cap_pct_band"] = [100 * x for x in dec["share_band_range"]]
D["remain_after_cap_pct"] = 100 * dec["remain_total"] / dec["nklow_total"]
D["median_share_pct"] = {k: 100 * v for k, v in dec["median_share"].items()}
shifted = [s for s in DECOMP_STRATA if S[s]["decomposition"]["coef_unadj"] < -0.3]
D["n_shifted"] = len(shifted)
rc = {s: dec["rho_NK_CAP"][s] for s in DECOMP_STRATA}
D["rho_cap_main"] = sorted(v for v in rc.values() if v > 0.4)
D["rho_cap_main_range"] = [min(D["rho_cap_main"]), max(D["rho_cap_main"])]
D["n_rho_cap_main"] = len(D["rho_cap_main"])
D["rho_fib_range"] = [min(dec["rho_NK_FIB"].values()), max(dec["rho_NK_FIB"].values())]
D["rho_at1_range"] = [min(dec["rho_NK_AT1"].values()), max(dec["rho_NK_AT1"].values())]
D["n_rho_cap_gt_fib"] = int(sum(dec["rho_NK_CAP"][s] > dec["rho_NK_FIB"][s] for s in DECOMP_STRATA))
# module shifts (median IPF minus control) across the 10 strata
md = {m: [S[s]["median_diff"][m] for s in DECOMP_STRATA] for m in ["CAP", "FIB", "AT1", "NK_CYTO"]}
D["median_shift_range"] = {m: [min(v), max(v)] for m, v in md.items()}
# capillary module shift across the 9 primary cohorts (the "lower in IPF in all 9 cohorts" sentence)
cap9 = [S[s]["median_diff"]["CAP"] for s in PRIMARY_COHORTS]
assert len(cap9) == 9 and all(v < 0 for v in cap9)
D["cap_shift_range_cohorts"] = [min(cap9), max(cap9)]
# controls
C = T["controls"]
D["random_median_pct_range"] = [100 * x for x in C["random_median_range"]]
D["planted_cap_pct_range"] = [100 * x for x in C["planted_cap_range"]]
D["planted_ipf_pct_range"] = [100 * x for x in C["planted_ipf_range"]]
D["random_frac_ge_cap_max_pct"] = 100 * max(C["per_stratum"][s]["random_frac_ge_CAP"] for s in shifted)
# regional and stage contrasts
loc = S["GSE213001"]["location"]
D["apex_pct"] = 100 * loc["Apex"]["nk_low"] / loc["Apex"]["n"]
D["base_pct"] = 100 * loc["Base"]["nk_low"] / loc["Base"]["n"]
st = S["GSE150910-full"]["sample_type"]
D["explant_pct"] = 100 * frac(st["explant"])
D["biopsy_pct"] = 100 * frac(st["biopsy"])
# fully adjusted residual NK-low lungs
D["resid_full_ltrc_pct"] = 100 * T["site"]["LTRC"]["resid_full_centred"][0] / T["site"]["LTRC"]["resid_full_centred"][1]
# single cell
D["sc_lt10_pct"] = 100 * SC["n_lt10_capillary_all"] / (SC["n_ipf"] + SC["n_control"])
N = {"tests": T, "singlecell": SC, "scoring": SCORING, "derived": D}
dump(N, HERE / "numbers.json")
print(json.dumps(D, indent=1, default=float)[:3000])
