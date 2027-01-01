"""Collect every number shown on the page into numbers.json (from results/ only)."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
R = HERE / "results"
S = json.load(open(R / "stats.json"))
C = pd.read_csv(R / "correlations.tsv", sep="\t")
ROB = pd.read_csv(R / "robustness.tsv", sep="\t").set_index(["subset", "cls"])
RST = pd.read_csv(R / "robustness_stratified.tsv", sep="\t").set_index(["subset", "cls"])
LB = pd.read_csv(R / "l23_l56_bootstrap.tsv", sep="\t").set_index("subset")
WB = pd.read_csv(R / "window_bootstrap.tsv", sep="\t").set_index(["subset", "cls", "window"])
DC = pd.read_csv(R / "donor_counts.tsv", sep="\t")
GC = pd.read_csv(R / "ex_gene_contrasts.tsv", sep="\t")

N = {}
N["n_nuclei"] = S["n_nuclei"]
N["n_donors"] = S["n_donors"]
N["gtex_n_ba9"] = S["n_BA9"]
N["gtex_n_ctx"] = S["n_CTX"]
N["gtex_age_min"] = min(int(k.split("-")[0]) for k in S["age_brackets_BA9"])
N["gtex_age_max"] = max(int(k.split("-")[1]) for k in S["age_brackets_BA9"])
b = S["age_brackets_BA9"]
top2 = sorted(b, key=b.get)[-2:]
N["gtex_main_brackets_lo"] = min(int(k.split("-")[0]) for k in top2)
N["gtex_main_brackets_hi"] = max(int(k.split("-")[1]) for k in top2)
N["gtex_ba9_share_50_69_pct"] = round(100 * (b["50-59"] + b["60-69"]) / S["n_BA9"])
N["genes_fig_a"] = len(GC)
N["genes_ex_all_hundreds"] = int(round(C[(C.subset == "ALL") & (C.cls == "Ex") & (C.ref == "t_AVG")].n_genes.median(), -2))

short = {"ALL": "all", "Herring_v3": "herring", "Velmeshev_v2": "velmeshev"}
wins = {"Pre->Inf": "preinf", "Child->Teen": "childteen", "Inf->Child": "infchild", "Inf->Teen": "infteen"}
for _, r in C.iterrows():
    k = f"{short[r.subset]}_{r.cls.lower()}_{wins[r.window]}_{r.ref.lower()}"
    N[f"rho_raw_{k}"] = round(r.rho_raw, 3)
    N[f"rho_partial_{k}"] = round(r.rho_partial, 3)
    N[f"n1_{k}"] = int(r.n1)
    N[f"n2_{k}"] = int(r.n2)
    N[f"ngenes_{k}"] = int(r.n_genes)
for (s, c), r in ROB.iterrows():
    k = f"{short[s]}_{c.lower()}"
    N[f"lodo_min_{k}"] = round(r.lodo_min, 3)
    N[f"lodo_max_{k}"] = round(r.lodo_max, 3)
    N[f"perm_p_{k}"] = round(r.perm_p_ge, 3)
    N[f"perm_p4_{k}"] = round(r.perm_p_ge, 4)
    N[f"perm_p2_{k}"] = round(r.perm_p_ge, 2)
    N[f"n_perm_{k}"] = int(r.n_perm)
for (s, c), r in RST.iterrows():
    k = f"{short[s]}_{c.lower()}"
    N[f"perm_p_strat_{k}"] = round(r.perm_p_ge, 3)
    N[f"n_perm_strat_{k}"] = int(r.n_perm)
    N[f"n_strata_{k}"] = int(r.n_strata)
for s, r in LB.iterrows():
    k = short[s]
    N[f"l23_minus_l56_{k}"] = round(r.diff_mean, 3)
    N[f"l23_minus_l56_lo_{k}"] = round(r.ci_lo, 3)
    N[f"l23_minus_l56_hi_{k}"] = round(r.ci_hi, 3)
    N[f"l23_l56_n_child_{k}"] = int(r.n_child_shared)
    N[f"l23_l56_n_teen_{k}"] = int(r.n_teen_shared)
    N[f"l23_l56_n_boot_{k}"] = int(r.n_boot)
for (s, c, w), r in WB.iterrows():
    k = f"{short[s]}_{c.lower()}_{wins[w]}"
    N[f"boot_rho_{k}"] = round(r.rho_partial_tAVG, 3)
    N[f"boot_lo_{k}"] = round(r.ci_lo, 3)
    N[f"boot_hi_{k}"] = round(r.ci_hi, 3)
    N[f"boot_same_sign_{k}"] = round(r.frac_same_sign, 3)
N["boot_n_resamples"] = 200
N["herring_raw_l23_over_l56"] = round(N["rho_raw_herring_ex_l23_childteen_t_avg"] / N["rho_raw_herring_ex_l56_childteen_t_avg"], 1)
N["donors_velmeshev_v2_pre"] = int(DC[(DC.dataset == "Velmeshev") & (DC.assay == "10x 3' v2")].Pre.iloc[0])
N["teen_age_min"], N["teen_age_max"], N["child_age_min"], N["child_age_max"] = 13, 20, 3, 12
N["min_nuclei_per_pseudobulk"] = 20

json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(len(N), "numbers")
