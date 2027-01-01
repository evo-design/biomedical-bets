#!/usr/bin/env python3
"""Step 02: collect every number quoted on the page into numbers.json (numeric values only), with derived and
rounded values computed here. Reads results/numbers_01.json; writes analysis/orcs-oxygen-swap/numbers.json."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
n1 = json.loads((HERE / "results" / "numbers_01.json").read_text())
num = {k: v for k, v in n1.items() if isinstance(v, (int, float)) and not isinstance(v, bool)}

d = {}
d["pct_1145_p_equal_1pct_side"] = round(100 * n1["orcs_1145_vs_1pct_p_equal_frac"], 2)
d["pct_1146_p_equal_21pct_side"] = round(100 * n1["orcs_1146_vs_21pct_p_equal_frac"], 2)
d["pct_1145_fdr_equal_1pct_side"] = round(100 * n1["orcs_1145_vs_1pct_fdr_equal_frac"], 1)
d["spearman_1145_vs_21pct_side"] = round(n1["orcs_1145_vs_21pct_spearman"], 2)
d["spearman_1145_vs_1pct_side"] = round(n1["orcs_1145_vs_1pct_spearman"], 4)
d["max_fdr_flagged_1145"] = round(n1["orcs_1145_max_fdr_among_hits"], 2)
d["first_unflagged_fdr_1146"] = round(n1["orcs_1146_first_unflagged_fdr"], 3)
d["guide_1145_median"] = round(n1["guide_1145_hits_median_lfc"], 2)
d["guide_1146_median"] = round(n1["guide_1146_hits_median_lfc"], 2)
d["guide_GLRX5"] = round(n1["guide_lfc_GLRX5"], 2)
d["guide_FXN"] = round(n1["guide_lfc_FXN"], 2)
d["guide_PEX5"] = round(n1["guide_lfc_PEX5"], 2)
d["guide_VHL"] = round(n1["guide_lfc_VHL"], 2)
d["ab_1145_auroc_21pct"] = round(n1["ab_1145_rank_21pct_auroc"], 2)
d["ab_1146_auroc_1pct"] = round(n1["ab_1146_rank_1pct_auroc"], 2)
d["ab_1145_hits_not_shared"] = n1["ab_1145_n_hits"] - n1["ab_1145_hits_shared_with_orcs"]
d["ab_1145_random_folds_validation"] = sum(n1[f"ab_1145_randomfold{i}"] == "validation" for i in range(3))
import pandas as pd
b = pd.read_csv(HERE / "results" / "benchmark_scores.tsv", sep="\t")
d["ab_n_genes_scored"] = int(b["n_genes_scored"].iloc[0])
assert b["n_genes_scored"].nunique() == 1
out = {"01_compare": num, "02_derived": d}
(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(json.dumps(d, indent=1, sort_keys=True))
