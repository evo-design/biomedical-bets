"""Collect every number shown on the page into numbers.json (from results/*.json)."""
import json

from common import HERE, LINING, RES

g = json.load(open(RES / "gse198520.json"))
x = json.load(open(RES / "external.json"))
r3 = lambda v: round(v, 3)  # noqa: E731
p2 = lambda v: float(f"{v:.2g}")  # noqa: E731

n = {
    "gse198520": {
        "patients": g["patients"], "weeks": g["weeks"], "deposited_genes": g["deposited_genes"], "ncbi_ids": g["ncbi_ids"], "patients_both": g["patients_both"], "biopsies_both": g["biopsies_both"],
        "n_good": g["n_good"], "n_non": g["n_non"], "genes_in_score": len(LINING),
        "lining_pre": r3(g["lining_pre"]), "lining_pre_P": p2(g["lining_pre_P"]), "lining_post": r3(g["lining_post"]),
        "lining_pre_rank_within_pre": r3(g["lining_pre_rank_within_pre"]),
        "housekeeping_pre": r3(g["housekeeping_pre"]), "housekeeping_pre_P": p2(g["housekeeping_pre_P"]),
        "lining_minus_housekeeping_pre": r3(g["lining_minus_housekeeping_pre"]),
        "single_gene_pre": {k: r3(v) for k, v in g["single_gene_pre"].items()},
        "leave_one_out_min": r3(min(g["leave_one_out_pre"].values())),
        "leave_one_out_max": r3(max(g["leave_one_out_pre"].values())),
        "by_drug": {k: {"auc": r3(v["auc"]), "n_good": v["n_good"], "n_non": v["n_non"]} for k, v in g["by_drug_pre"].items()},
    },
    "abundance": {"genes_expressed": g["genes_expressed"], "gene_auc_median": r3(g["gene_auc_median"]),
                  "pct_genes_below_0.3": round(100 * g["gene_auc_below_0.3"]), "top_n": 100,
                  "top100_auc_median": r3(g["top100_auc_median"]), "top100_mito": g["top100_mito"],
                  "top100_share_good_pct": round(100 * g["top100_share_good"], 1),
                  "top100_share_non_pct": round(100 * g["top100_share_non"], 1),
                  "top100_share_auc": r3(g["top100_share_auc"]), "top100_share_P": p2(g["top100_share_P"]),
                  "rank": g["abundance_rank"]},
    "panels": {u: {"ge": g[f"panels_{u}"]["ge"], "draws": g[f"panels_{u}"]["draws"], "genes": g[f"panels_{u}"]["genes"],
                   "pct": round(100 * g[f"panels_{u}"]["ge"] / g[f"panels_{u}"]["draws"], 1),
                   "median": r3(g[f"panels_{u}"]["median"])} for u in ("shared", "expressed")},
    "composition": {
        "nonshared_frac_median_pct": round(100 * g["ncbi_nonshared_frac_median"]),
        "nonshared_frac_min_pct": round(100 * g["ncbi_nonshared_frac_range"][0]),
        "nonshared_frac_max_pct": round(100 * g["ncbi_nonshared_frac_range"][1]),
        "rrna_share_of_nonshared_pct": round(100 * g["ncbi_rrna_share_of_nonshared"]),
        "match": g["match_same_patient_other_label"], "match_n": g["match_n"],
        "frac_pre": r3(g["frac_pre"]), "frac_pre_P": p2(g["frac_pre_P"]),
        "loglib_pre": r3(g["loglib_pre"]), "loglib_pre_P": p2(g["loglib_pre_P"]),
        "spearman_lining_frac": r3(g["spearman_lining_frac"]), "spearman_lining_loglib": r3(g["spearman_lining_loglib"]),
        "adjusted_frac": r3(g["lining_adjusted_frac"]), "adjusted_loglib": r3(g["lining_adjusted_loglib"]),
        "adjusted_both": r3(g["lining_adjusted_frac_loglib"]),
        "adjusted_frac_P": r3(g["lining_adjusted_frac_P"]), "adjusted_loglib_P": r3(g["lining_adjusted_loglib_P"]),
        "adjusted_both_P": r3(g["lining_adjusted_frac_loglib_P"]),
        "spearman_lining_frac_good": r3(g["spearman_lining_frac_good"]),
        "spearman_lining_frac_non": r3(g["spearman_lining_frac_non"]),
        "spearman_lining_loglib_good": r3(g["spearman_lining_loglib_good"]),
        "spearman_lining_loglib_non": r3(g["spearman_lining_loglib_non"]),
    },
    "rna_integrity": {"n": g["rin_n"], "n_good": g["rin_n_good"], "n_non": g["rin_n_non"],
                      "median_good": round(g["rin_median_good"], 2), "median_non": round(g["rin_median_non"], 2),
                      "auc": r3(g["rin_auc"]), "P": p2(g["rin_P"]), "spearman_top100": r3(g["spearman_rin_top100"]),
                      "spearman_lining": r3(g["spearman_rin_lining"])},
    "ncbi_table": {"shared_genes": g["shared_genes"], "shared_post": r3(g["ncbi_shared_post"]),
                   "whole_post": r3(g["ncbi_whole_post"]), "shared_pre": r3(g["ncbi_shared_pre"]),
                   "whole_pre": r3(g["ncbi_whole_pre"])},
    "external": {
        acc: {"biopsies": d["biopsies"],
              **{f"{k}_{f}": (r3(v[f]) if f == "auc" else p2(v[f]) if f == "P" else v[f])
                 for k, v in d.items() if k not in ("biopsies", "week") for f in ("auc", "P", "n_good", "n_non")},
              "lining_ci_lo": r3(d["lining"]["ci"][0]), "lining_ci_hi": r3(d["lining"]["ci"][1]),
              "lining_genes": len(d["lining"]["genes"]), "housekeeping_genes": len(d["housekeeping"]["genes"]),
              "week": d["week"]}
        for acc, d in x.items()},
}
json.dump(n, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(n, indent=1, sort_keys=True))
