#!/usr/bin/env python3
"""Step 03: collect every number quoted on the page into numbers.json, with derived and rounded values computed here.

Reads results/numbers_02.json (step 02) and results tables; writes analysis/pafah1b2-garp/numbers.json.
"""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
n2 = json.loads((RES / "numbers_02.json").read_text())

d = {}
# share of the VPS52 (or VPS54) growth defect that PAFAH1B2 loss restores, in percent (the suppression score x 100)
for q in ("VPS52", "VPS54"):
    d[f"pct_defect_restored_{q}"] = 100 * n2[f"suppression_pafah1b2_{q}"]
d["pct_strong_vps52_silent"] = 100 * n2["frac_strong_vps52_silent"]
d["pct_all_genes_silent"] = 100 * n2["all_genes_frac_zero_sig_nongarp"]
d["n_strong_vps52_not_silent"] = n2["n_strong_vps52"] - n2["n_strong_vps52_silent"]
d["n_named_vps52_above_pafah1b2"] = n2["named_VPS52_n"] - n2["named_VPS52_n_below_pafah1b2"]
d["vps52_n_hits_standard"] = n2["VPS52_n_pos_standard"] + n2["VPS52_n_neg_standard"]
d["vps52_hits_fold_over_median"] = d["vps52_n_hits_standard"] / n2["median_standard_hits_per_screen"]
d["n_silent_strong_also_vps54_besides_pafah1b2"] = n2["n_strong_vps52_silent_and_vps54"] - 1
d["ratio_vps52_to_vps54_qgi"] = n2["pafah1b2_VPS52_qgi"] / n2["pafah1b2_VPS54_qgi"]
named = pd.read_csv(RES / "named_suppressors.tsv", sep="\t")
for q in ("VPS52", "VPS54"):
    s = named[named["query"] == q].s17_score
    d[f"named_{q}_score_min"] = float(s.min())
    d[f"named_{q}_score_max"] = float(s.max())
# DepMap: best correlation with any GARP gene for each comparator computed in step 02 (every gene ranked above
# PAFAH1B2 in the main VPS52 screen), and how many reach r >= 0.1 with at least one GARP gene
cod = pd.read_csv(RES / "depmap_codependency.tsv", sep="\t")
ranked = pd.read_csv(RES / "vps52_screen_ranked.tsv", sep="\t").set_index("gene")
comp = cod[cod.gene != "PAFAH1B2"]
best = comp.groupby("gene").r.max()
absmax = comp.assign(a=comp.r.abs()).groupby("gene").a.max()
assert sorted(best.index) == sorted(n2["vps52_top_genes_above_pafah1b2"]), "DepMap comparators differ from step 02"
d["depmap_n_comparators"] = int(len(best))
for g, v in best.items():
    d[f"depmap_best_r_{g}"] = float(v)
    d[f"vps52_rank_{g}"] = int(ranked.at[g, "rank"])
d["depmap_absr_max_SQLE"] = float(absmax["SQLE"])
co = best >= 0.1
d["depmap_n_comparators_r_ge_0.1"] = int(co.sum())
d["depmap_n_comparators_r_lt_0.1"] = int((~co).sum())
d["depmap_comparators_r_ge_0.1"] = [g for g in n2["vps52_top_genes_above_pafah1b2"] if co[g]]
d["depmap_comparators_r_ge_0.1_best_r_min"] = float(best[co].min())
d["depmap_comparators_r_ge_0.1_best_r_max"] = float(best[co].max())
d["depmap_comparators_r_lt_0.1_absr_max"] = float(absmax[~co].max())
out = {"02_analysis": n2, "03_derived": d}
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(json.dumps(d, indent=1, sort_keys=True))
