"""Collect every number shown on the page into numbers.json (from results/ only)."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
R = HERE / "results"
ok = json.load(open(R / "onek1k_stats.json"))
gm = pd.read_csv(R / "onek1k_global_models.tsv", sep="\t").set_index("model")
lin = pd.read_csv(R / "onek1k_lineage_models.tsv", sep="\t").set_index("cell_type")
gl = pd.read_csv(R / "onek1k_gene_models.tsv", sep="\t").set_index("model")
pc = pd.read_csv(R / "onek1k_spliced_control.tsv", sep="\t").set_index("model")

N = {}
# cohort
for k in ["cells_kept", "donors", "pools", "donors_in_more_than_one_pool", "donors_per_pool_min",
          "donors_per_pool_max", "age_min", "age_max", "age_median", "genes_deep", "genes_pool_fdr05", "intron_genes",
          "n_ct_props", "n_lineages", "perm_n"]:
    N[f"blood_{k}"] = ok[k]
N["blood_ct_prop_share_covered_pct"] = round(100 * ok["ct_prop_share_covered"], 1)
N["blood_unspliced_share_all_counts_pct"] = round(100 * ok["unspliced_share_all_counts"], 1)
N["blood_uf_median_pct"] = round(ok["uf_median"], 1)
N["blood_uf_q25_pct"] = round(ok["uf_q25"], 1)
N["blood_uf_q75_pct"] = round(ok["uf_q75"], 1)
N["blood_uf_min_pct"] = round(ok["uf_min"], 1)
N["blood_uf_max_pct"] = round(ok["uf_max"], 1)
N["blood_uf_within_pool_sd_pp"] = round(ok["uf_within_pool_sd"], 2)
N["blood_uf_between_pool_sd_pp"] = round(ok["uf_between_pool_sd"], 2)
# pool
N["blood_pool_r2"] = round(ok["pool_r2"], 4)
N["blood_pool_r2_pct"] = round(100 * ok["pool_r2"], 1)
N["blood_pool_r2_pct_int"] = round(100 * ok["pool_r2"])
N["blood_pool_F"] = round(ok["pool_F"], 2)
N["blood_pool_df1"], N["blood_pool_df2"] = ok["pool_df1"], ok["pool_df2"]
N["blood_age_on_pool_r2"] = round(ok["age_pool_r2"], 4)
N["blood_age_on_pool_r2_pct"] = round(100 * ok["age_pool_r2"], 1)
N["blood_age_on_pool_p"] = float(f'{ok["age_pool_p"]:.1e}')
N["blood_age_only_r2_pct"] = round(100 * ok["age_only_r2"], 2)
N["blood_depth_pool_r2_pct"] = round(100 * ok["depth_pool_r2"], 1)
N["blood_depth_pool_r2_pct_int"] = round(100 * ok["depth_pool_r2"])
N["blood_uf_depth_rho"] = round(ok["uf_depth_rho"], 2)
N["blood_pool_age_uf_r"] = round(ok["pool_age_uf_r"], 2)
N["blood_pool_age_uf_p"] = float(f'{ok["pool_age_uf_p"]:.2g}')
N["blood_pool_depth_uf_r"] = round(ok["pool_depth_uf_r"], 2)
N["blood_pool_mean_age_min"] = round(ok["pool_mean_age_min"], 1)
N["blood_pool_mean_age_max"] = round(ok["pool_mean_age_max"], 1)
N["blood_pool_mean_age_min_int"] = round(ok["pool_mean_age_min"])
N["blood_pool_mean_age_max_int"] = round(ok["pool_mean_age_max"])
# donor-level age models (percentage points per 50 years)
for m in gm.index:
    r = gm.loc[m]
    N[f"blood_age_{m}_beta"] = round(float(r.beta_pp_per_50y), 2)
    N[f"blood_age_{m}_lo"] = round(float(r.lo), 2)
    N[f"blood_age_{m}_hi"] = round(float(r.hi), 2)
    N[f"blood_age_{m}_t"] = round(float(r.t), 2)
    N[f"blood_age_{m}_p"] = float(f"{r.p:.2g}")
    N[f"blood_age_{m}_r2_pct"] = round(100 * float(r.r2), 1)
# lineages
short = {"naive thymus-derived CD8-positive, alpha-beta T cell": "naive_cd8",
         "naive thymus-derived CD4-positive, alpha-beta T cell": "naive_cd4",
         "naive B cell": "naive_b",
         "effector memory CD4-positive, alpha-beta T cell": "em_cd4",
         "memory B cell": "memory_b",
         "central memory CD4-positive, alpha-beta T cell": "cm_cd4",
         "effector memory CD8-positive, alpha-beta T cell": "em_cd8",
         "regulatory T cell": "treg",
         "CD14-positive monocyte": "cd14_mono",
         "CD14-low, CD16-positive monocyte": "cd16_mono",
         "CD16-negative, CD56-bright natural killer cell, human": "nk_bright",
         "mucosal invariant T cell": "mait"}
short.update({"transitional stage B cell": "trans_b", "gamma-delta T cell": "gd_t",
              "central memory CD8-positive, alpha-beta T cell": "cm_cd8", "natural killer cell": "nk"})
for c, sh in short.items():
    r = lin.loc[c]
    N[f"lin_{sh}_donors"] = int(r.donors)
    for col in ["t_unadjusted", "t_depth", "t_pool"]:
        N[f"lin_{sh}_{col}"] = round(float(r[col]), 2)
    N[f"lin_{sh}_median_uf_pct"] = round(float(r.median_uf), 1)
bt = ok["bonferroni_t_17"]
N["lin_bonferroni_t"] = round(bt, 2)
N["lin_n_neg_unadj"] = int((lin.t_unadjusted < 0).sum())
N["lin_n_sig_unadj"] = int((lin.t_unadjusted.abs() > bt).sum())
N["lin_n_sig_neg_unadj"] = int((lin.t_unadjusted < -bt).sum())
N["lin_n_sig_pool"] = int((lin.t_pool.abs() > bt).sum())
N["lin_n_sig_depth"] = int((lin.t_depth.abs() > bt).sum())
N["lin_n_abs_lt2_pool"] = int((lin.t_pool.abs() < 2).sum())
N["lin_median_uf_min_pct"] = round(float(lin.median_uf.min()), 1)
N["lin_median_uf_max_pct"] = round(float(lin.median_uf.max()), 1)
# gene level
for m in gl.index:
    N[f"gene_{m}_fdr05"] = int(gl.loc[m, "fdr05"])
    N[f"gene_{m}_maxabs_t"] = round(float(gl.loc[m, "max_abs_t"]), 2)
    N[f"gene_{m}_fdr05_neg"] = int(gl.loc[m, "fdr05_neg"])
    N[f"gene_{m}_fdr05_pos"] = int(gl.loc[m, "fdr05_pos"])
N["gene_perm_maxabs_t_mean"] = round(ok["perm_maxabs_t_mean"], 2)
N["gene_perm_maxabs_t_sd"] = round(ok["perm_maxabs_t_sd"], 2)
N["gene_perm_maxabs_t_q95"] = round(ok["perm_maxabs_t_q95"], 2)
N["gene_pool_partial_r2_median_pct"] = round(100 * ok["genes_pool_partial_r2_median"], 1)
N["gene_pool_fdr05_pct"] = round(100 * ok["genes_pool_fdr05"] / ok["genes_deep"], 1)
N["spliced_control_genes"] = int(pc.loc["pool_cell_types", "genes"])
N["spliced_control_fdr05_full"] = int(pc.loc["pool_cell_types", "fdr05"])
N["spliced_control_fdr05_unadj"] = int(pc.loc["unadjusted", "fdr05"])
N["spliced_control_maxabs_t_full"] = round(float(pc.loc["pool_cell_types", "max_abs_t"]), 2)
N["spliced_control_reduction_pct"] = round(100 * (1 - N["spliced_control_fdr05_full"] / N["spliced_control_fdr05_unadj"]))
N["spliced_control_fdr05_full_pct"] = round(100 * N["spliced_control_fdr05_full"] / N["spliced_control_genes"], 1)
N["spliced_control_fdr05_unadj_pct"] = round(100 * N["spliced_control_fdr05_unadj"] / N["spliced_control_genes"], 1)
N["gene_unadjusted_fdr05_pct"] = round(100 * N["gene_unadjusted_fdr05"] / ok["genes_deep"], 1)
N["intron_rho"] = round(ok["intron_rho"], 2)
N["intron_rho_poolF"] = round(ok["intron_rho_poolF"], 2)
# barcode join check
for k in ["join_same_pool_rows", "join_other_pool_rows", "barcode_rows", "rows_joined", "experiments", "cxg_cells",
          "cxg_pools", "cxg_donors", "cxg_cells_in_counted_pools", "cxg_donors_in_counted_pools"]:
    N[f"blood_{k}"] = ok[k]
N["blood_cxg_cells_in_counted_pools_joined_pct"] = round(100 * ok["rows_joined"] / ok["cxg_cells_in_counted_pools"], 1)
N["join_same_pool_within_half_log2_pct"] = round(100 * ok["join_same_pool_within_half_log2"], 1)
N["join_other_pool_within_half_log2_pct"] = round(100 * ok["join_other_pool_within_half_log2"], 1)
N["join_same_pool_log2_ratio_sd"] = round(ok["join_same_pool_log2_ratio_sd"], 2)
N["join_other_pool_log2_ratio_sd"] = round(ok["join_other_pool_log2_ratio_sd"], 2)
N["gene_perm_share_ge_observed_pct"] = round(100 * ok["perm_share_ge_observed"])
N["lin_n_pos_pool"] = int((lin.t_pool > 0).sum())
N["blood_age_pool_cell_types_vs_pool_ratio_pct"] = round(100 * gm.loc["pool_cell_types", "beta_pp_per_50y"] / gm.loc["pool", "beta_pp_per_50y"])
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
