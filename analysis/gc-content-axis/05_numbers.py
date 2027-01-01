"""Step 05: collect the values shown on the page into numbers.json (rounded as displayed)."""
import json

from common import A, RES, save_json

S = json.load(open(RES / "series.json"))
M = json.load(open(RES / "meta.json"))
C = json.load(open(RES / "causes.json"))


def r(x, d=2):
    return round(float(x), d)


N = {}
# Per-series GC score and gene-GC correlation
for gse in ["GSE326777", "GSE261866", "GSE293224", "GSE303431", "GSE196070", "GSE149050", "GSE309422", "GSE153781"]:
    s = S[gse]
    N[gse] = {
        "n_case": s["n_case"], "n_ctrl": s["n_ctrl"],
        "g_gc_score": r(s["g_chr_gc_score"][0]), "g_gc_score_p": float(f"{s['g_chr_gc_score'][2]:.2g}"),
        "g_gc_score_ci95": [r(s["g_chr_gc_score"][0] - 1.96 * s["g_chr_gc_score"][1]),
                            r(s["g_chr_gc_score"][0] + 1.96 * s["g_chr_gc_score"][1])],
        "g_gc_slope": r(s["g_gc_slope"][0]), "g_gc_slope_p": float(f"{s['g_gc_slope'][2]:.2g}"),
        "g_ifn": r(s["g_ifn"][0]), "g_ifn_p": float(f"{s['g_ifn'][2]:.2g}"),
        "rho_unadjusted": r(s["none_rho_within_chr"][0]), "rho_base": r(s["base_rho_within_chr"][0]),
        "rho_base_gc": r(s["base_gc_rho_within_chr"][0]),
        "n_genes_rho": s["none_rho_within_chr"][2],
    }
    if f"{gse}_none_series" in M:
        u = M[f"{gse}_none_series"]
        N[gse].update({
            "unadj_n_fdr05": u["n_fdr05"], "unadj_n_fdr05_down": u["n_fdr05_down"], "unadj_n_genes": u["n_genes"],
            "unadj_top100down_top_gc_fifth_pct": round(100 * u["top100down_top_gc_fifth"]),
            "unadj_top100up_top_gc_fifth_pct": round(100 * u["top100up_top_gc_fifth"]),
            "bg_top_gc_fifth_pct": round(100 * u["bg_top_gc_fifth"]),
            "unadj_fdr_down_top_gc_fifth_pct": None if u["fdr_down_top_gc_fifth"] is None else round(100 * u["fdr_down_top_gc_fifth"]),
            "unadj_fdr_up_top_gc_fifth_pct": None if u["fdr_up_top_gc_fifth"] is None else round(100 * u["fdr_up_top_gc_fifth"]),
            "base_top100down_gc_rich_chr_pct": round(100 * M[f"{gse}_base_series"]["top100down_gc_rich_chr"]),
            "base_top100down_top_gc_fifth_pct": round(100 * M[f"{gse}_base_series"]["top100down_top_gc_fifth"]),
            "base_gc_top100down_top_gc_fifth_pct": round(100 * M[f"{gse}_base_gc_series"]["top100down_top_gc_fifth"]),
        })
    c = C[gse]
    N[gse].update({
        "rho_gc_ifn_cases": r(c["rho_gc_ifn_cases"][0]), "rho_gc_ifn_cases_p": float(f"{c['rho_gc_ifn_cases'][1]:.2g}"),
        "rho_gc_ifn_ctrls": r(c["rho_gc_ifn_ctrls"][0]),
        "gc_case_coef_adj_ifn": r(c["gc_case_coef_adj_ifn"][0]),
        "gc_case_coef_adj_ifn_p": float(f"{c['gc_case_coef_adj_ifn'][1]:.2g}"),
    })
    if "rho_gc_loglib_all" in c:  # absent for FPKM series, which have no library size
        N[gse].update({"rho_gc_loglib": r(c["rho_gc_loglib_all"][0]),
                       "rho_gc_loglib_p": float(f"{c['rho_gc_loglib_all'][1]:.2g}")})
N["GSE261866"]["n_asdeposited"] = S["GSE261866_asdeposited_n"]
N["GSE293224"]["n_asdeposited"] = S["GSE293224_asdeposited_n"]
N["GSE149050"].update({k: (r(v[0]) if isinstance(v, list) else v) for k, v in C["GSE149050"].items()
                       if k.startswith("g_gc_IFN") or k.startswith("n_IFN")})
N["GSE149050"]["g_gc_IFNpos_vs_ctrl_p"] = float(f"{C['GSE149050']['g_gc_IFNpos_vs_ctrl'][2]:.2g}")
ra = S["GSE326777_RA_vs_ctrl"]
N["GSE326777_RA"] = {"n": ra["n"], "g_gc_score": r(ra["g_chr_gc_score"][0]), "g_gc_score_p": r(ra["g_chr_gc_score"][2]),
                     "rho_unadjusted": r(ra["none_rho_within_chr"][0])}

# Meta-analyses
for name in ["lupus3", "lupus3_asdeposited", "lupus_once", "ssc"]:
    for model in ("base", "base_gc", "full"):
        k = f"{name}_{model}"
        if k not in M:
            continue
        m = M[k]
        N[k] = {"n_genes": m["n_genes"], "n_fdr05": m["n_fdr05"], "n_replicated": m["n_replicated"],
                "top100down_gc_rich_chr_pct": round(100 * m["top100down_gc_rich_chr"]),
                "top100down_at_rich_chr_pct": round(100 * m["top100down_at_rich_chr"]),
                "bg_gc_rich_chr_pct": round(100 * m["bg_gc_rich_chr"]),
                "bg_at_rich_chr_pct": round(100 * m["bg_at_rich_chr"]),
                "top100down_top_gc_fifth_pct": round(100 * m["top100down_top_gc_fifth"]),
                "bg_top_gc_fifth_pct": round(100 * m["bg_top_gc_fifth"]),
                "rho_within_chr": r(m["rho_within_chr"][0]), "rho_chr_gc": r(m["rho_chr_gc"][0]),
                "joint_t_exon_gc": round(m["joint_t"]["exon_gc"], 1), "joint_t_chr_gc": round(m["joint_t"]["chr_gc"], 1),
                "joint_t_log_exon_len": round(m["joint_t"]["log_exon_len"], 1),
                "pct_I2_zero_among_fdr05": None if m["frac_I2_zero_among_fdr05"] is None else round(100 * m["frac_I2_zero_among_fdr05"])}

# Shared libraries and agreement between series
sl = M["shared_libraries"]
N["shared"] = {"n_gse261866": sl["n_gse261866"], "n_gse326777": sl["n_gse326777"], "n_shared": sl["n_sample_id_in_gse326777"],
               "shared_case": sl["shared_case"], "shared_ctrl": sl["shared_ctrl"],
               "r_matched_min": round(sl["r_matched_min"], 4), "r_matched_max": round(sl["r_matched_max"], 4),
               "r_best_other_max": round(sl["r_best_other_max"], 3), "n_genes_compared": sl["n_genes_compared"],
               "dup_pair_identical": sl["gse261866_1235188_vs_1235189_identical_genes"] == sl["gse261866_n_genes"],
               "pct_gse326777_shared": round(100 * sl["n_sample_id_in_gse326777"] / sl["n_gse326777"]),
               # share of the SLE and control libraries of GSE326777 analyzed here (rheumatoid arthritis and
               # Sjogren libraries excluded)
               "n_gse326777_analyzed": S["GSE326777"]["n_case"] + S["GSE326777"]["n_ctrl"],
               "pct_gse326777_analyzed_shared": round(100 * sl["n_sample_id_in_gse326777"]
                                                      / (S["GSE326777"]["n_case"] + S["GSE326777"]["n_ctrl"])),
               "pct_gse326777_case_shared": round(100 * sl["shared_case_in_gse326777"] / S["GSE326777"]["n_case"]),
               "pct_gse326777_ctrl_shared": round(100 * sl["shared_ctrl_in_gse326777"] / S["GSE326777"]["n_ctrl"])}
assert sl["shared_case_in_gse326777"] + sl["shared_ctrl_in_gse326777"] == sl["n_sample_id_in_gse326777"]
for k in ("none", "base"):
    N["shared"][f"effect_rho_{k}_261866_326777"] = r(M[f"effect_rho_{k}_GSE261866_vs_GSE326777"][0])
    N["shared"][f"effect_rho_{k}_293224_326777"] = r(M[f"effect_rho_{k}_GSE293224_vs_GSE326777"][0])

# Controls
for gse in ("GSE326777", "GSE196070", "GSE293224"):
    p = M[f"perm_{gse}"]
    N[f"perm_{gse}"] = {"observed": r(p["observed"]), "null_q025": r(p["null_q025"]), "null_q975": r(p["null_q975"]),
                        "n_as_negative": p["n_as_negative"], "n_perm": p["n_perm"], "p": round(p["p_one_sided"], 3),
                        "n_abs_ge": p["n_abs_ge"], "p_two_sided": round(p["p_two_sided"], 3)}
pl = M["planted_GSE293224"]
N["planted_GSE293224"] = {"rho_before": r(pl["rho_before"]), "rho_after": r(pl["rho_after"])}

# Sequencing blocks in GSE326777
b = C["GSE326777_blocks"]
N["GSE326777_blocks"] = {
    "n_blocks": len(b["crosstab"]),
    "early_ctrl": b["early_n"][0], "early_case": b["early_n"][1], "late_ctrl": b["late_n"][0], "late_case": b["late_n"][1],
    "slope_case_coef_alone": r(b["gc_slope"]["case_coef_alone"][0]),
    "slope_case_p_alone": float(f"{b['gc_slope']['case_coef_alone'][1]:.2g}"),
    "slope_case_coef_with_block": r(b["gc_slope"]["case_coef_with_block"][0]),
    "slope_case_p_with_block": float(f"{b['gc_slope']['case_coef_with_block'][1]:.2g}"),
    "slope_block_F_p": round(b["gc_slope"]["block_F_p"], 3),
    "score_case_coef_alone": r(b["chr_gc_score"]["case_coef_alone"][0]),
    "score_case_coef_with_block": r(b["chr_gc_score"]["case_coef_with_block"][0]),
    "score_case_p_with_block": float(f"{b['chr_gc_score']['case_coef_with_block'][1]:.2g}"),
    "score_block_F_p": round(b["chr_gc_score"]["block_F_p"], 3),
    "score_ctrl_only_block_kruskal_p": round(b["chr_gc_score"]["ctrl_only_block_kruskal_p"], 2),
    "slope_ctrl_only_block_kruskal_p": round(b["gc_slope"]["ctrl_only_block_kruskal_p"], 2),
}
import pandas as pd  # noqa: E402
N["mane_select_genes"] = int(len(pd.read_csv(RES / "gene_gc.tsv", sep="\t")))
save_json(N, A / "numbers.json")
print(json.dumps(N["GSE326777"], indent=0)[:2000])
