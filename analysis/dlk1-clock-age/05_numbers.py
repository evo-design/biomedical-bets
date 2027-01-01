#!/usr/bin/env python3
"""Step 5: collect the values shown on the page into numbers.json (rounded as displayed)."""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
T = json.load(open(HERE / "results" / "clock_tally.json"))
D = json.load(open(HERE / "results" / "dlk1.json"))
Z = 1.959964


def sig(x, n=2):
    return float(f"{x:.{n}g}")


def ci(b, se, nd=2):
    return {"or": round(math.exp(b), nd), "or_lo": round(math.exp(b - Z * se), nd), "or_hi": round(math.exp(b + Z * se), nd)}


N = {}
N["clock tally (03_clock_tally.py)"] = {
    "n_clock_aptamers": T["n_clock_aptamers"], "n_instrumented": T["n_instrumented"], "n_genes": T["n_instrumented_genes"],
    "pbo": T["calls"]["pbo"], "conc": T["calls"]["conc"], "n_called": T["calls"]["n"], "binom_p": round(T["calls"]["binom_p"], 2),
    "lifespan_only": T["lifespan_only_calls"], "disease_pbo": T["disease_supported"]["pbo"],
    "disease_conc": T["disease_supported"]["conc"],
    "disease_n": T["disease_supported"]["pbo"] + T["disease_supported"]["conc"], "lifespan_p05": T["lifespan_p05"]["n"],
    "lifespan_tested": T["lifespan_p05"]["tested"]}
c = D["clock"]
N["DLK1 clock (03_clock_tally.py)"] = {"weight": round(c["clock_coef"], 2), "weight_3dp": round(c["clock_coef"], 3),
                                       "beta": round(c["beta"], 2), "beta_3dp": round(c["beta"], 3),
                                       "shift_years": round(c["shift"], 2), "shift_3dp": round(c["shift"], 3),
                                       "lifespan_mr_p": round(c["p_mr"], 2)}
N["DLK1 age (04_dlk1.py)"] = {"q": sig(D["lehallier_age"]["q"])}
N["coloc osteoarthritis (04_dlk1.py)"] = {k: {"h4": round(v["h4"], 2), "h4_3dp": round(v["h4"], 3), "sign": v["sign"]}
                                          for k, v in D["coloc_oa"].items()}
N["coloc body size and blood (04_dlk1.py)"] = {t: {k: {"h4": round(v["h4"], 2), "sign": v["sign"]} for k, v in d.items()}
                                               for t, d in D["coloc_other"].items()}
N["FinnGen cases (04_dlk1.py)"] = {k: v["cases"] for k, v in D["finngen_counts"].items()}
look = {}
for k, v in D["lookups"].items():
    look[k] = {"beta": round(v["beta"], 3), "p": sig(v["p"]), **ci(v["beta"], v["se"], 3),
               "wald": round(v["wald"], 3), "wald_p": sig(v["p"]), "wald_or": round(math.exp(v["wald"]), 2)}
N["lookups per allele and per SD (04_dlk1.py)"] = look
N["Olink signals (04_dlk1.py)"] = {k: {"lead": v["lead"], "rsid": v["rsid"], "beta": round(v["beta"], 2), "p": sig(v["p"])}
                                   for k, v in D["olink_signals"].items()}
N["n_olink_signals"] = len(D["olink_signals"])
N["IVW over Olink signals (04_dlk1.py)"] = {k: {"k": v["k"], "log_or": round(v["ivw"], 3), **ci(v["ivw"], v["se"]),
                                                "p": sig(v["p"]), "p_Q": round(v["p_Q"], 2), "n_negative": v["n_negative"],
                                                "n_negative_p05": v["n_negative_p05"], "n_positive_p05": v["n_positive_p05"]}
                                            for k, v in D["ivw"].items()}
N["ld_r2 (04_dlk1.py)"] = {k: (round(v, 3) if v is not None else None) for k, v in D["ld_r2"].items()}
N["ld_r2_2dp (04_dlk1.py)"] = {k: (round(v, 2) if v is not None else None) for k, v in D["ld_r2"].items()}
t = D["tag_in_somascan_set"]
N["rs12882815 in SomaScan set (04_dlk1.py)"] = {"beta": round(t["beta"], 2), "beta_3dp": round(t["beta"], 3),
                                                "pip": round(t["pip"], 3), "n_variants": t["n_variants_in_set"]}
N["Timmers rs12882815 (04_dlk1.py)"] = {"beta_G": round(D["timmers_tag"]["beta_G"], 4), "p": round(D["timmers_tag"]["p"], 2)}
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print("wrote numbers.json")
