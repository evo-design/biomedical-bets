"""Collect the numbers shown on the page into numbers.json (reads results/ only)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

GENERIC = ["CCR7", "SELL", "LEF1", "TCF7"]   # generic naive genes, as drawn in Figs. 1B to 1D

A = Path(__file__).resolve().parent
R = A / "results"


def num(v):
    v = float(v)
    return int(v) if v.is_integer() else v


out = {}
for c in ["onek1k", "aida"]:
    cd = pd.read_csv(R / f"{c}_codet.tsv", sep="\t", header=None, index_col=0)[1]
    d = {k: num(v) for k, v in cd.items()}
    d["pct_donors_pos_rte5"] = round(100 * d["donors_pos_rte5"] / d["donors_defined_rte5"], 1)
    d["pct_donors_pos_sox4"] = round(100 * d["donors_pos_sox4"] / d["donors_defined_sox4"], 1)
    for f in ["rte5", "sox4"]:   # chance expectation of the defined-donor positive share (01_cohorts.py donor_null)
        d[f"null_pct_donors_pos_{f}"] = round(100 * d[f"null_share_pos_mean_{f}"], 1)
        d[f"null_pct_donors_pos_lo_{f}"] = round(100 * d[f"null_share_pos_lo_{f}"], 1)
        d[f"null_pct_donors_pos_hi_{f}"] = round(100 * d[f"null_share_pos_hi_{f}"], 1)
    d["pct_lrrn3_det"] = round(100 * d["frac_lrrn3_det"], 1)
    d["pct_rte_pos"] = round(100 * d["frac_rte_pos"], 1)
    d["top_pct"] = round(100 * d["rank_lrrn3"] / d["n_matched"], 2)
    for k in ["logor_rte5", "logor_sox4", "matched_median_logor"]:
        d[k + "_r2"] = round(d[k], 2)
    d["or_rte5"] = round(float(np.exp(d["logor_rte5"])), 2)
    ref = pd.read_csv(R / f"{c}_reference_genes.tsv", sep="\t").set_index("gene").logor
    d["ref"] = {g: round(float(v), 2) for g, v in ref.items()}
    d["ref_generic_min"] = round(float(ref[GENERIC].min()), 2)
    d["ref_generic_max"] = round(float(ref[GENERIC].max()), 2)
    ag = pd.read_csv(R / f"{c}_age.tsv", sep="\t").set_index("cells")
    d["age_t"] = round(float(ag.loc["all", "t_age"]), 2)
    d["age_beta"] = float(ag.loc["all", "beta_age"])
    d["age_beta_decade_r3"] = round(10 * float(ag.loc["all", "beta_age"]), 3)
    d["age_n_donors"] = int(ag.loc["all", "n_donors"])
    d["age_t_rteneg"] = round(float(ag.loc["rte_negative", "t_age"]), 2)
    ro = pd.read_csv(R / f"{c}_readout.tsv", sep="\t").set_index("model")
    d["readout_n_donors"] = int(ro.loc["naive", "n_donors"])
    for m in ["naive", "naive_rteneg", "pbmc", "pbmc_depth"]:
        d[f"t_rte_{m}"] = round(float(ro.loc[m, "t_rte_frac"]), 2)
    d["t_age_naive_with_rte"] = round(float(ro.loc["naive", "t_age"]), 2)
    d["t_age_naive_no_rte"] = round(float(ro.loc["naive_no_rte", "t_age"]), 2)
    d["t_f4_pbmc"] = round(float(ro.loc["pbmc", "t_f4"]), 2)
    d["t_f8_pbmc"] = round(float(ro.loc["pbmc", "t_f8"]), 2)
    d["t_age_pbmc"] = round(float(ro.loc["pbmc", "t_age"]), 2)
    d["t_age_pbmc_age_only"] = round(float(ro.loc["pbmc_age_only", "t_age"]), 2)
    d["t_age_rte_frac"] = round(float(ro.loc["rte_frac_vs_age", "t_age"]), 2)
    d["pct_age_slope_removed"] = round(100 * float(ro.loc["naive", "age_slope_removed_by_rte"]))
    don = pd.read_csv(R / f"{c}_donors.tsv", sep="\t")
    d["rte_frac_median_pct"] = round(100 * float(don.rte_frac.median()), 1)
    out[c] = d

h = pd.read_csv(R / "hao_summary.tsv", sep="\t").set_index("marker")
hg = pd.read_csv(R / "hao_genes.tsv", sep="\t")
out["hao"] = {}
for mk in ["cd31", "cd38"]:
    x = h.loc[mk]
    out["hao"][mk] = {"logor": round(float(x.logor), 3), "lo": round(float(x.boot_lo), 3), "hi": round(float(x.boot_hi), 3),
                      "logor_r2": round(float(x.logor), 2), "lo_r2": round(float(x.boot_lo), 2),
                      "hi_r2": round(float(x.boot_hi), 2), "rank": int(x["rank"]), "n_matched": int(x.n_matched),
                      "top_pct": round(100 * float(x["rank"]) / float(x.n_matched), 2),
                      "donors_pos": int(x.donors_pos), "n_donors": int(x.n_donors), "n_cells": int(x.n_cells),
                      "n_cells_used": int(x.n_cells_used), "pct_lrrn3_det": round(100 * float(x.lrrn3_det), 1),
                      "genes": {g: round(float(v), 2) for g, v in hg[hg.marker == mk].set_index("gene").logor.items()}}

g = pd.read_csv(R / "gse157007_samples.tsv", sep="\t")
mean = g.groupby("group").per10k.mean()
young = g[g.group == "Young"].per10k
of = g[g.group.isin(["Old", "Frail"])].per10k
out["gse157007"] = {
    "cord_mean": round(float(mean["Cord"]), 2), "young_mean": round(float(mean["Young"]), 2),
    "old_mean": round(float(mean["Old"]), 3), "frail_mean": round(float(mean["Frail"]), 3),
    "cord_over_young": round(float(mean["Cord"] / mean["Young"]), 1),
    "cord_min": round(float(g[g.group == "Cord"].per10k.min()), 2), "young_max": round(float(young.max()), 2),
    "p_oldfrail_lt_young": round(float(stats.mannwhitneyu(of, young, alternative="less").pvalue), 3),
    "p_frail_lt_young": round(float(stats.mannwhitneyu(g[g.group == "Frail"].per10k, young, alternative="less").pvalue), 3),
    "p_old_lt_young": round(float(stats.mannwhitneyu(g[g.group == "Old"].per10k, young, alternative="less").pvalue), 3),
    # the six old samples fall into two sets by sample name (F0xx and OHxx)
    "old_f_min": round(float(g[(g.group == "Old") & g["sample"].str.startswith("F")].per10k.min()), 2),
    "old_f_max": round(float(g[(g.group == "Old") & g["sample"].str.startswith("F")].per10k.max()), 2),
    "old_oh_min": round(float(g[(g.group == "Old") & g["sample"].str.startswith("OH")].per10k.min()), 3),
    "old_oh_max": round(float(g[(g.group == "Old") & g["sample"].str.startswith("OH")].per10k.max()), 3),
    "young_min": round(float(young.min()), 2),
    "frail_max": round(float(g[g.group == "Frail"].per10k.max()), 3),
    "n_oldfrail": len(of),
    "cord_detect_pct": round(100 * float(g[g.group == "Cord"].frac_detect.mean()), 1),
    "young_detect_pct": round(100 * float(g[g.group == "Young"].frac_detect.mean()), 1),
    "n_naive_total": int(g.n_naive.sum()),
}

p = pd.read_csv(R / "gse72400_pairs.tsv", sep="\t")
rk = pd.read_csv(R / "gse72400_rank.tsv", sep="\t").iloc[0]
gm = p.groupby(["group", "gene"]).log2fc
out["gse72400"] = {
    "hc": {k: round(float(v), 2) for k, v in gm.mean().loc["HC"].items()},
    "tx": {k: round(float(v), 2) for k, v in gm.mean().loc["Tx"].items()},
    "hc_lrrn3_min": round(float(gm.min().loc[("HC", "LRRN3")]), 2),
    "hc_lrrn3_max": round(float(gm.max().loc[("HC", "LRRN3")]), 2),
    "tx_lrrn3_min": round(float(gm.min().loc[("Tx", "LRRN3")]), 2),
    "tx_lrrn3_max": round(float(gm.max().loc[("Tx", "LRRN3")]), 2),
    "hc_lrrn3_fold": round(float(2 ** gm.mean().loc[("HC", "LRRN3")]), 1),
    "rank_lrrn3": int(rk.rank_lrrn3), "n_genes": int(rk.n_genes),
    "generic_hc_min": round(float(gm.mean().loc["HC"][GENERIC].min()), 2),
    "generic_hc_max": round(float(gm.mean().loc["HC"][GENERIC].max()), 2),
}
json.dump(out, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print("wrote numbers.json")
