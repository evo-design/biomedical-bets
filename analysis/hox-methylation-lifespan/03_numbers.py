"""Collect every number shown on the page into numbers.json."""
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import HERE, RES, TOP  # noqa: E402


def r(x, d):
    return round(float(x), d)


def sig(x, n=2):
    return float(f"{x:.{n - 1}e}") if x and math.isfinite(x) else x


M = pd.read_csv(RES / "models.tsv", sep="\t")
nl = pd.read_csv(RES / "nulls.tsv", sep="\t")
sh = pd.read_csv(RES / "share_spearman.tsv", sep="\t")
sp = pd.read_csv(RES / "species_shares.tsv", sep="\t")
an = pd.read_csv(RES / "analyses.tsv", sep="\t").set_index("analysis")


def g(a, x, mod):
    row = M[(M["analysis"] == a) & (M["predictors"] == x) & (M["model"] == mod)].iloc[0]
    return {"OR": row["OR"], "OR_2dp": r(row["OR"], 2), "p": sig(row["p"]), "p_2dp": r(row["p"], 2),
            "p_3dp": r(row["p"], 3), "hoxl_in_top": int(row["hoxl_in_top"]), "n_species": int(row["n_species"]),
            "frac_p05": row["frac_p05"], "n_bonferroni": int(row["n_bonferroni"]), "trait_lambda": row["trait_lambda"]}


N = {"top": TOP, "n_cpg": int(M["n_cpg"].iloc[0]), "n_hoxl_cpg": int(M["n_hoxl"].iloc[0]),
     "n_hoxl_genes": int(an["n_hoxl_genes"].iloc[0]), "expected_hoxl_in_top_1dp": r(TOP * M["n_hoxl"].iloc[0] / M["n_cpg"].iloc[0], 1),
     "n_arrays_all": int(an["n_arrays_all"].iloc[0]), "n_arrays_no_intervention": int(an["n_arrays_no_intervention"].iloc[0])}
N["analyses"] = {a: {"n_species": int(row["n_species"]), "n_arrays": int(row["n_arrays"])} for a, row in an.iterrows()}
N["pan"] = {f"{x}|{mod}": g("pan", x, mod) for x in ("mls", "mls_mass", "mls_mass_tissue8")
            for mod in ("OLS", "PGLS_lambda", "PGLS_BM", "GLS_trait")}
N["pan_sample_weighted"] = {f"{x}|{mod}": g("pan_sample_weighted", x, mod) for x in ("mls", "mls_mass", "mls_mass_tissue8")
                            for mod in ("OLS", "PGLS_lambda")}
for a in ("Blood", "Skin", "Liver"):
    N[a] = {f"{x}|{mod}": g(a, x, mod) for x in ("mls", "mls_mass") for mod in ("OLS", "PGLS_lambda", "PGLS_BM", "GLS_trait")}
    N[f"{a}_adult"] = {f"mls_mass|{mod}": g(f"{a}_adult", "mls_mass", mod) for mod in ("OLS", "PGLS_lambda")}
N["skin_drop"] = {a.replace("Skin_drop_", ""): g(a, "mls_mass", "PGLS_lambda") for a in M["analysis"].unique() if a.startswith("Skin_drop_")}
N["network_subset"] = {f"{x}|{mod}": g("network_subset", x, mod) for x in ("mls_mass", "mls_mass_tissue8")
                       for mod in ("OLS", "PGLS_lambda", "GLS_trait")}
# per-CpG lambda medians (pan, lifespan + mass)
row = M[(M["analysis"] == "pan") & (M["predictors"] == "mls_mass") & (M["model"] == "PGLS_lambda")].iloc[0]
N["lambda_median_hoxl_2dp"], N["lambda_median_other_2dp"] = r(row["median_lambda_hoxl"], 2), r(row["median_lambda_other"], 2)
# tree nulls
N["null"] = {}
for a, d in nl.groupby("analysis"):
    obs_o = M[(M["analysis"] == a) & (M["predictors"] == "mls_mass") & (M["model"] == "OLS")]["OR"].iloc[0]
    obs_p = M[(M["analysis"] == a) & (M["predictors"] == "mls_mass") & (M["model"] == "PGLS_lambda")]["OR"].iloc[0]
    N["null"][a] = {"nsim": len(d), "lambda_logmls": float(d["lambda_logmls"].iloc[0]),
                    "OLS_median_2dp": r(d["OR_OLS"].median(), 2), "OLS_q95_2dp": r(d["OR_OLS"].quantile(0.95), 2),
                    "OLS_frac_ge_obs": float((d["OR_OLS"] >= obs_o).mean()),
                    "OLS_n_ge_obs": int((d["OR_OLS"] >= obs_o).sum()), "OLS_n_below_obs": int((d["OR_OLS"] < obs_o).sum()),
                    "PGLS_n_ge_obs": int((d["OR_PGLS"] >= obs_p).sum()),
                    "PGLS_median_2dp": r(d["OR_PGLS"].median(), 2), "PGLS_q95_2dp": r(d["OR_PGLS"].quantile(0.95), 2),
                    "PGLS_frac_ge_obs": float((d["OR_PGLS"] >= obs_p).mean()),
                    "fp05_OLS": float(d["frac_p05_OLS"].mean()), "fp05_OLS_2dp": r(d["frac_p05_OLS"].mean(), 2),
                    "fp05_PGLS": float(d["frac_p05_PGLS"].mean()), "fp05_PGLS_3dp": r(d["frac_p05_PGLS"].mean(), 3)}
# tissue shares
N["share_rho"] = {f"{t.analysis}|{t.tissue}": {"rho": t.rho, "rho_2dp": r(t.rho, 2), "rho_3dp": r(t.rho, 3), "p": sig(t.p),
                                               "n_species_with": int(t.n_species_with)} for t in sh.itertuples()}
one = sp[sp["n_tissues"] == 1]
blood_only = one[one["share_Blood"] == 1]
other_one = one[one["share_Blood"] == 0]
N["species"] = {"n": len(sp), "median_tissues": float(sp["n_tissues"].median()), "n_single_tissue": len(one),
                "n_blood_only": len(blood_only), "n_single_other": len(other_one), "n_with_blood": int((sp["share_Blood"] > 0).sum()),
                "median_mls_blood_only_1dp": r(blood_only["mls_years"].median(), 1),
                "median_mls_single_other_1dp": r(other_one["mls_years"].median(), 1),
                "median_mls_all_1dp": r(sp["mls_years"].median(), 1),
                "max_tissues": int(sp["n_tissues"].max())}
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: N[k] for k in ("top", "n_cpg", "n_hoxl_cpg", "n_hoxl_genes", "expected_hoxl_in_top_1dp", "species", "null")}, indent=1))
