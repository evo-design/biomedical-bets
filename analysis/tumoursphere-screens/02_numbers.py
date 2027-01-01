#!/usr/bin/env python3
"""Step 02: collect every number quoted on the page into numbers.json (numeric values only), with derived and
rounded values computed here. Reads results/numbers_01.json and results/auroc_orcs.tsv; writes
analysis/tumoursphere-screens/numbers.json."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
n1 = json.loads((HERE / "results" / "numbers_01.json").read_text())
num = {k: v for k, v in n1.items() if isinstance(v, (int, float)) and not isinstance(v, bool)}

d = {}
# width of the 95% interval of the breast-pair correlation, against the gap between no and complete sharing
d["breast_ci_width"] = round(n1["orcs_breast_ci_hi"] - n1["orcs_breast_ci_lo"], 3)
d["ceiling_3d2d"] = round(n1["ceiling_between_3D_vs_2D"], 3)
d["lung_min_over_ceiling"] = round(n1["orcs_lung_spearman_min"] / n1["ceiling_between_3D_vs_2D"], 2)
# every breast arm below every lung arm, by both reference sets
auc = pd.read_csv(HERE / "results" / "auroc_orcs.tsv", sep="\t")
for s in ("hart", "depmap"):
    g = auc[auc.set == s]
    d[f"n_breast_arms_below_all_lung_{s}"] = int((g[g.study == "Stiff"].auroc < g[g.study == "Han"].auroc.min()).sum())
    five = g[(g.study == "Han") & ~((g.line == "H23") & (g.condition == "2D"))]
    d[f"auroc_Han_{s}_five_arm_min"] = float(five.auroc.min())
    d[f"auroc_Han_{s}_five_arm_max"] = float(five.auroc.max())
d["n_lung_arms"] = int((auc[auc.set == "hart"].study == "Han").sum())
d["n_breast_arms"] = int((auc[auc.set == "hart"].study == "Stiff").sum())
# fidelity as a percentage, and the share of guides under 10 reads
d["fidelity_pct_min"] = round(100 * n1["fidelity_equal_frac_min"], 1)
for ln in ("HCC1395", "MCF7"):
    for s in ("T0", "2D", "3D"):
        d[f"pct_under10_{ln}_{s}"] = round(100 * n1[f"frac_under10_{ln}_{s}"], 1)
d["counts_vs_supp_spearman_min"] = round(min(v for k, v in n1.items() if k.startswith("counts_vs_supp_spearman")), 2)
d["counts_vs_supp_spearman_max"] = round(max(v for k, v in n1.items() if k.startswith("counts_vs_supp_spearman")), 2)
# the highest correlation the deposited 3D-versus-2D scores of each line could reach with a perfect re-screen
for ln in ("HCC1395", "MCF7"):
    d[f"max_r_vs_perfect_rescreen_{ln}"] = round(max(n1[f"split_rel6_{ln}_3D_vs_2D"], 0.0) ** 0.5, 2)
# each line pair's correlation (averaged duplicates) and the number of points in the fidelity scatter
pairs = pd.read_csv(HERE / "results" / "pairs_orcs.tsv", sep="\t")
for _, r in pairs[pairs.dup == "mean"].iterrows():
    d[f"pair_spearman_{r.a}_{r.b}"] = float(r.spearman)
d["fidelity_scatter_points"] = int(len(pd.read_csv(HERE / "results" / "fidelity_genes.tsv", sep="\t")))
out = {"01_compute": num, "02_derived": d}
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(json.dumps(d, indent=1, sort_keys=True))
