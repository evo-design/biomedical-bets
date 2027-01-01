"""Collect every number shown on the page into numbers.json.

Input:  results/stats.json
Output: numbers.json"""
import json

from common import HERE, RES

s = json.load(open(RES / "stats.json"))


def r(x, k=4):
    return None if x is None else round(float(x), k)


n = {"agreement": {k: {"rho": r(v["rho"]), "n_genes": v["n_genes"], "both_fdr10": v["both_fdr10"],
                       "same_sign": v["same_sign"], "binom_p": v["binom_p"],
                       "same_sign_frac": r(v["same_sign"] / v["both_fdr10"], 3) if v["both_fdr10"] else None,
                       "group": v["group"]}
                   for k, v in s["agreement"].items()},
     "samples": {"afca": s["afca_samples_glial cell"], "davie_glia": s["davie_libraries_glia"],
                 "davie_neuron": s["davie_libraries_neuron"], "ximerakis": s["xim_mice"], "tms": s["tms_mice"], "tms_young": s["tms_young"], "tms_old": s["tms_old"],
                 "allen_adult": s["allen_adult"], "allen_aged": s["allen_aged"],
                 "allen": s["allen_mice"], "psychad": s["psychad_donors"], "human_pooled": s["human_pooled_donors"],
                 "heldout_datasets": s["heldout_datasets"], "heldout_donors": s["heldout_donors"]},
     "davie_genes_fdr10": {"glia": s["davie_fdr10_glia"], "neuron": s["davie_fdr10_neuron"]},
     "psychad_median_age": s["psychad_median_age"],
     "xim_tms_top_tertile": {"rho": r(s["xim_tms_top_tertile"]["rho"]), "n_genes": s["xim_tms_top_tertile"]["n_genes"]}}
json.dump(n, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(n, indent=1, sort_keys=True))
