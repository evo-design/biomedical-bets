"""Collect every number shown on the page into numbers.json."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import HERE, NSIM, Q, RES, RHO, TISSUES  # noqa: E402


def r(x, d):
    return round(float(x), d)


c = pd.read_csv(RES / "counts.tsv", sep="\t").set_index("tissue")
nl = pd.read_csv(RES / "null_counts.tsv", sep="\t")
L = pd.read_csv(RES / "lu_table.tsv", sep="\t").set_index("tissue")
S = pd.read_csv(RES / "samples.tsv", sep="\t")
T = pd.read_csv(RES / "traits.tsv", sep="\t")

N = {"rho": RHO, "q": Q, "nsim": NSIM, "n_species_total": len(T), "n_samples_total": len(S),
     "n_samples_by_source": S["source"].value_counts().to_dict(),
     "n_samples_six_tissues": int(S["tissue"].isin(TISSUES).sum()),
     "samples_per_species_max": int(S[S["tissue"].isin(TISSUES)].groupby(["tissue", "organism"]).size().max()),
     "mls_min": float(T["mls_years"].min()), "mls_max": float(T["mls_years"].max()), "tissue": {}}
# number of Brownian-motion traits per tissue (the same in every tissue)
nbm = nl.groupby("tissue")["sample_hits_bm"].count()
if nbm.nunique() != 1:
    raise ValueError(f"Brownian-motion trait counts differ between tissues: {nbm.to_dict()}")
N["nsim_bm"] = int(nbm.iloc[0])
for t in TISSUES:
    d = nl[nl["tissue"] == t]
    lu, own, sp = int(L.loc[t, "hits"]), int(c.loc[t, "hits"]), int(c.loc[t, "species_hits"])
    q90 = float(d["sample_hits"].quantile(0.9))
    sq90 = float(d["species_hits"].quantile(0.9))
    N["tissue"][t] = {
        "n_samples": int(c.loc[t, "n_samples"]), "median_n_per_gene": int(c.loc[t, "median_n_per_gene"]),
        "samples_per_species_median": float(S[S["tissue"] == t].groupby("organism").size().median()), "n_species": int(c.loc[t, "n_species"]), "n_genes": int(c.loc[t, "n_genes"]),
        "own_hits": own, "own_pos": int(c.loc[t, "pos"]), "own_neg": int(c.loc[t, "neg"]),
        "own_frac_p05_2dp": r(c.loc[t, "frac_p05"], 2), "rho_vs_lu_2dp": r(c.loc[t, "rho_vs_lu"], 2),
        "lu_hits": lu, "lu_pos": int(L.loc[t, "pos"]), "lu_neg": int(L.loc[t, "neg"]),
        "lu_fitted_n": int(L.loc[t, "fitted_n_spearman"]), "lu_pic_bh05": int(L.loc[t, "pic_bh05"]),
        "lu_pic_fitted_n": int(L.loc[t, "fitted_n_pic"]), "lu_pic_frac_p05_2dp": r(L.loc[t, "pic_frac_p05"], 2),
        "null_median": float(d["sample_hits"].median()), "null_median_0dp": round(float(d["sample_hits"].median())),
        "null_q90_0dp": round(q90), "null_q95_0dp": round(float(d["sample_hits"].quantile(0.95))),
        "null_median_over_lu": float(d["sample_hits"].median() / lu), "null_median_over_lu_2dp": r(d["sample_hits"].median() / lu, 2),
        "null_median_over_own": float(d["sample_hits"].median() / own), "lu_n_genes": int(L.loc[t, "n_genes"]),
        "frac_null_ge_lu": float((d["sample_hits"] >= lu).mean()), "frac_null_ge_own": float((d["sample_hits"] >= own).mean()),
        "own_above_q90": bool(own > q90), "lu_above_q90": bool(lu > q90),
        "own_above_q95": bool(own > d["sample_hits"].quantile(0.95)), "lu_above_q95": bool(lu > d["sample_hits"].quantile(0.95)),
        "null_frac_p05_2dp": r(d["sample_frac_p05"].mean(), 2),
        "species_hits": sp, "species_null_median": float(d["species_hits"].median()), "species_null_q90_0dp": round(sq90),
        "species_above_q90": bool(sp > sq90), "frac_species_null_ge_obs": float((d["species_hits"] >= sp).mean()),
        "species_null_frac_p05_3dp": r(d["species_frac_p05"].mean(), 3), "species_genes": int(c.loc[t, "species_genes"]),
        "pgls_mls_q10": int(c.loc[t, "pgls_mls_q10"]), "pgls_mls_mass_q10": int(c.loc[t, "pgls_mls_mass_q10"]),
        "bm_null_median_0dp": round(float(d["sample_hits_bm"].median())), "lambda_logmls_2dp": r(c.loc[t, "lambda_logmls"], 2),
    }
tt = pd.DataFrame(N["tissue"]).T
N["summary"] = {
    "n_own_above_q90": int(tt["own_above_q90"].sum()), "n_lu_above_q90": int(tt["lu_above_q90"].sum()),
    "n_own_above_q95": int(tt["own_above_q95"].sum()), "n_lu_above_q95": int(tt["lu_above_q95"].sum()),
    "n_species_above_q90": int(tt["species_above_q90"].sum()),
    "lu_hits_min": int(tt["lu_hits"].min()), "lu_hits_max": int(tt["lu_hits"].max()),
    "own_hits_min": int(tt["own_hits"].min()), "own_hits_max": int(tt["own_hits"].max()),
    "null_median_min": int(tt["null_median_0dp"].min()), "null_median_max": int(tt["null_median_0dp"].max()),
    "null_over_lu_min_pct": round(100 * float(tt["null_median_over_lu"].min())), "null_over_lu_max_pct": round(100 * float(tt["null_median_over_lu"].max())),
    # the null is computed on the recomputed tables, which test more genes than Table S2; the same ratio against them
    "null_over_own_min_pct": round(100 * float(tt["null_median_over_own"].min())), "null_over_own_max_pct": round(100 * float(tt["null_median_over_own"].max())),
    "n_genes_min": int(tt["n_genes"].min()), "n_genes_max": int(tt["n_genes"].max()),
    "lu_n_genes_min": int(tt["lu_n_genes"].min()), "lu_n_genes_max": int(tt["lu_n_genes"].max()),
    "species_genes_min": int(tt["species_genes"].min()), "species_genes_max": int(tt["species_genes"].max()),
    "p_lu_min": float(tt["frac_null_ge_lu"].min()), "p_lu_max": float(tt["frac_null_ge_lu"].max()),
    "p_own_min": float(tt["frac_null_ge_own"].min()), "p_own_max": float(tt["frac_null_ge_own"].max()),
    "null_fpr_min_2dp": float(tt["null_frac_p05_2dp"].min()), "null_fpr_max_2dp": float(tt["null_frac_p05_2dp"].max()),
    "species_fpr_min_3dp": float(tt["species_null_frac_p05_3dp"].min()), "species_fpr_max_3dp": float(tt["species_null_frac_p05_3dp"].max()),
    "lu_fitted_n_min": int(tt["lu_fitted_n"].min()), "lu_fitted_n_max": int(tt["lu_fitted_n"].max()),
    "lu_pic_fitted_n_min": int(tt["lu_pic_fitted_n"].min()), "lu_pic_fitted_n_max": int(tt["lu_pic_fitted_n"].max()),
    "lu_pic_bh05_min": int(tt["lu_pic_bh05"].min()), "lu_pic_bh05_max": int(tt["lu_pic_bh05"].max()),
    "n_samples_min": int(tt["n_samples"].min()), "n_samples_max": int(tt["n_samples"].max()),
    "median_n_per_gene_min": int(tt["median_n_per_gene"].min()), "median_n_per_gene_max": int(tt["median_n_per_gene"].max()),
    "n_species_min": int(tt["n_species"].min()), "n_species_max": int(tt["n_species"].max()),
    "species_hits_min": int(tt["species_hits"].min()), "species_hits_max": int(tt["species_hits"].max()),
    "species_q90_min": int(tt["species_null_q90_0dp"].min()), "species_q90_max": int(tt["species_null_q90_0dp"].max()),
    "pgls_min": int(tt["pgls_mls_q10"].min()), "pgls_max": int(tt["pgls_mls_q10"].max()),
    "pgls_mass_min": int(tt["pgls_mls_mass_q10"].min()), "pgls_mass_max": int(tt["pgls_mls_mass_q10"].max()),
    "rho_vs_lu_min_2dp": float(tt["rho_vs_lu_2dp"].min()), "rho_vs_lu_max_2dp": float(tt["rho_vs_lu_2dp"].max()),
    "lu_dir_min": int(min(tt["lu_pos"].min(), tt["lu_neg"].min())), "lu_dir_max": int(max(tt["lu_pos"].max(), tt["lu_neg"].max())),
}
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True, default=lambda o: o.item() if hasattr(o, "item") else str(o))
print(json.dumps(N["summary"], indent=1))
