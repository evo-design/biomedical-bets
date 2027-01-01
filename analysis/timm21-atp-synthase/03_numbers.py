#!/usr/bin/env python3
"""Write numbers.json: the analysis numbers (results/numbers_analysis.json) plus derived values used in the text."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
a = json.load(open(HERE / "results" / "numbers_analysis.json"))
# unrounded double-mutant table (02_analysis.py), so that the gains are not differences of rounded values
dm = pd.read_csv(HERE / "results" / "timm21_double_mutant_fitness.tsv", sep="\t").set_index(["query", "medium"])

der = {
    # HAP1: how much fitter the double mutant is than the sicker single mutant (rich medium, as in File S17)
    "dmf_gain_ATP5L_rich": round(float(dm.loc[("ATP5L", "rich"), "double_minus_smf_min"]), 2),
    "dmf_gain_ATP5J_rich": round(float(dm.loc[("ATP5J", "rich"), "double_minus_smf_min"]), 2),
    "dmf_gain_NDUFA2_rich": round(float(dm.loc[("NDUFA2", "rich"), "double_minus_smf_min"]), 2),
    # share of strong ATP5L alleviators in MitoCarta3.0, and the library background
    "atp5l_strong_pct_mitocarta": round(100 * a["atp5l_strong_frac_mitocarta"]),
    "library_pct_mitocarta": round(100 * a["mitocarta_frac_of_library"], 1),
    # mean qGI over the other queries, signed
    "timm21_n_sig_mito_total": a["timm21_n_sig_pos_mito"] + a["timm21_n_sig_neg_mito"],
    "timm21_n_sig_neg_total": a["timm21_n_sig_neg_mito"] + a["timm21_n_sig_neg_other"],
    # K562 percentile expressed as top-percent
    "timm21_k562_top_pct": round(100 - a["timm21_k562_pct"], 2),
    "timm21_hap1_top_pct": round(100 - a["timm21_mean19_pct_minimal"], 2),
    # galactose screen: TIMM21 rank as a percentile of ranked genes
    "timm21_arroyo_rank_pct": round(100 * a["timm21_arroyo_rank"] / a["arroyo_max_rank"], 0),
}
out = {"analysis (02_analysis.py)": a, "derived (03_numbers.py)": der}
json.dump(out, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(der, indent=1))
