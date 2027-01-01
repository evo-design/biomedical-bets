"""Collect every number shown on the page into numbers.json (from results/models.json and bracket_means.tsv)."""
import json
import math

import pandas as pd
from scipy import stats

from common import HERE, MODELS, NAMED_K, RES

M = json.load(open(RES / "models.json"))
br = pd.read_csv(RES / "bracket_means.tsv", sep="\t").set_index("bracket")
NAMED = M["named_genes"]
r2 = lambda x: round(x, 2)  # noqa: E731
r3 = lambda x: round(x, 3)  # noqa: E731


def sci(p, d=1):
    """Mantissa and exponent of a p-value, as shown in the text (2.1 x 10^-5)."""
    s = f"{p:.{d}e}"
    return {"p": p, "mantissa": float(s.split("e")[0]), "exponent": int(s.split("e")[1])}


sel = {}
for m in MODELS:
    s = M["selection"][m]
    sel[m] = {"top15_pos": s["pre_to_post_top15_pos"], "top15_p": r3(s["pre_to_post_top15_p"]),
              "top15_p_sci": sci(s["pre_to_post_top15_p"]),
              "top50_pos": s["pre_to_post_top50_pos"], "top50_p_sci": sci(s["pre_to_post_top50_p"]),
              "top200_pos": s["pre_to_post_top200_pos"], "top200_p_sci": sci(s["pre_to_post_top200_p"]),
              "background_pct": round(100 * s["pre_to_post_background"]),
              "top15_pct": round(100 * s["pre_to_post_top15_pos"] / 15),
              "top50_pct": round(100 * s["pre_to_post_top50_pos"] / 50),
              "top200_pct": round(100 * s["pre_to_post_top200_pos"] / 200),
              "reverse_top15_pos": s["post_to_pre_top15_pos"], "reverse_top15_p": r2(s["post_to_pre_top15_p"]),
              "reverse_top50_pos": s["post_to_pre_top50_pos"], "reverse_background_pct": round(100 * s["post_to_pre_background"]),
              "genomewide_rho": r2(s["genomewide_rho"]),
              # permutation P values (age brackets permuted within the selection group; genes kept correlated)
              **{f"top{k}_perm_p": r3(s[f"pre_to_post_top{k}_perm_p"]) for k in (15, 50, 200)},
              **{f"reverse_top{k}_perm_p": r3(s[f"post_to_pre_top{k}_perm_p"]) for k in (15, 50, 200)},
              "reverse_top200_pos": s["post_to_pre_top200_pos"],
              "top15_symbols": [x["symbol"] for x in s["pre_to_post_top15"]],
              "top15_negative": [x["symbol"] for x in s["pre_to_post_top15"] if x["t_test"] <= 0]}
named = {}
for g in NAMED:
    r = M["named"][g]
    named[g] = {"median_tpm": round(r["median_tpm"], 1),
                **{f"{m}_{h}": r2(r[f"{m}_{h}"]) for m in MODELS for h in ("pre", "post")},
                **{f"{m}_{h}_rank": r[f"{m}_{h}_rank"] for m in MODELS for h in ("pre", "post")},
                "median_tpm_20s": round(br.loc["20-29", f"{g}_median_tpm"], 1),
                "median_tpm_60s": round(br.loc["60-69", f"{g}_median_tpm"], 1),
                "fold_60s_vs_20s": round(br.loc["60-69", f"{g}_median_tpm"] / br.loc["20-29", f"{g}_median_tpm"], 1),
                # one-sided P of the age t after 50 (each named gene was chosen in donors 20-49 only)
                **{f"{m}_post_p1": float(f"{stats.t.sf(r[f'{m}_post'], M['dof'][f'{m}_post']):.1g}") for m in MODELS}}
fol = {k: {"rho": r2(v["rho"]), "p": r3(v["p"]), "p_sci": sci(v["p"])} for k, v in M["follicle"].items()}
N = {
    "ovary_samples_with_tpm": M["n_ovary_tpm_columns"], "donors": M["n_donors"], "pre": M["n_pre"], "post": M["n_post"], "universe": M["n_universe"],
    "bracket_n": {k: int(v) for k, v in M["age_brackets"].items()},
    "decade_bounds": [20, 29, 30, 39, 40, 49, 50, 59, 60, 69, 70, 79],
    "ages": {"min": 20, "pre_max": 49, "split": 50, "max": 79, "sixties": 60, "twenties": 20},
    "min_median_tpm": 1, "top_k": [15, 50, 200], "min_batch_samples": 5, "n_compartments": 10,
    "follicle": fol, "follicle_n_genes": M["follicle_n_genes"],
    "selection": sel, "named": named,
    "named_genes": NAMED, "n_named": len(NAMED), "named_k": NAMED_K,
    # rounded down, so that "a median of at least" this value holds for every named gene
    "named_min_tpm": math.floor(10 * min(M["named"][g]["median_tpm"] for g in NAMED)) / 10,
    "named_all_positive": all(M["named"][g][f"{m}_{h}"] > 0 for g in NAMED for m in MODELS for h in ("pre", "post")),
    "named_min_post_t": r2(min(M["named"][g][f"{m}_post"] for g in NAMED for m in MODELS)),
    "named_max_post_t": r2(max(M["named"][g][f"{m}_post"] for g in NAMED for m in MODELS)),
    "n_perm": M["n_perm"],
}
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
