#!/usr/bin/env python3
"""Step 02: collect the values shown on the page into numbers.json (from results/numbers_01.json,
results/numbers_01b.json and result tables)."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
n1 = json.loads((RES / "numbers_01.json").read_text())
out = dict(n1)
n1b = json.loads((RES / "numbers_01b.json").read_text())
clash = set(n1b) & set(out)
if clash:
    raise KeyError(f"keys in both step outputs: {sorted(clash)}")
out.update(n1b)

# derived values shown in the text
out["status_PLEKHH3_mean_diff"] = n1["status_PLEKHH3_intact_mean"] - n1["status_PLEKHH3_altered_mean"]
out["pten_altered_pct"] = 100 * n1["pten_altered_n"] / n1["dm24_n_lines"]
out["expr_pct_ge1"] = 100 * n1["expr_frac_ge1"]
out["frac_lines_PLEKHH3_gt0_pct"] = 100 * n1["frac_lines_PLEKHH3_gt0"]
out["top20pten_over_all_PLEKHH3"] = n1["top20pten_mean_PLEKHH3"] / n1["all_mean_PLEKHH3"]
out["dm24_gls_ratio_PLEKHA1_to_third"] = n1["dm24_gls_PLEKHA1_z"] / n1["dm24_gls_third_z"]
out["dm24_gls_ratio_PTEN_to_third"] = n1["dm24_gls_PTEN_z"] / n1["dm24_gls_third_z"]
out["k562_n_rows_all_energy"] = n1["k562_n_rows"]
ctx = pd.read_csv(RES / "pten_context.tsv", sep="\t")
out["ctx_main_deficient_n_total"] = n1b["ctx_main_deficient_n_flag"] + n1b["ctx_main_deficient_n_ref"]
out["ctx_holm_n_tests"] = int((ctx.variant == "main").sum())
nb = pd.read_csv(RES / "neighbours.tsv", sep="\t")
out["nb_n_above_p99_PTEN"] = int((nb.gls_z_PTEN > n1["bg_z_PTEN_p99"]).sum())
out["nb_n_above_p99_PLEKHA1"] = int((nb.gls_z_PLEKHA1 > n1["bg_z_PLEKHA1_p99"]).sum())
out["parameters"] = {"max_missing_fraction": 0.05, "neighbour_window_mb": 1, "k562_energy_p_max": 0.05,
                     "min_shared_values": 50, "pten_deletion_rel_cn_below": 0.3, "drop_top_fraction": 0.05,
                     "top_pten_lines": 20, "pair_draws": 10000, "expr_log2tpm_min": 1,
                     "ctx_min_lines_per_lineage": 5, "ctx_low_rna_below": 1, "ctx_reference_rna_above": 3,
                     "ctx_ci_level_pct": 95, "ctx_gw_t_quantile": 0.001}

(HERE / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
print(f"numbers.json: {len(out)} entries")
