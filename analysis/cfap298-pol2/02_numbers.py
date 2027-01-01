#!/usr/bin/env python3
"""Step 02: collect the values shown on the page into numbers.json (rounded as displayed)."""
import json

import pandas as pd

from common import HERE, RES

n1 = json.load(open(RES / "numbers_01.json"))
cs = pd.read_csv(RES / "codep_sets.tsv", sep="\t").set_index(["screen", "set"])
pk = pd.read_csv(RES / "peer_rank_crispr.tsv", sep="\t").set_index(["screen", "set"])
pz = pd.read_csv(RES / "pseq_sets.tsv", sep="\t").set_index("set")
pp = pd.read_csv(RES / "pseq_peer_rank.tsv", sep="\t").set_index("set")
pr = pd.read_csv(RES / "codep_partner_r.tsv", sep="\t").set_index("gene")
nb = pd.read_csv(RES / "pseq_neighbours.tsv", sep="\t")
oc = n1["opencell_baits_recovering"]

N = {}
SC = {"ProjectScore": "ps", "DepMap26Q1": "dm", "DEMETER2": "d2"}
for scr, k in SC.items():
    N[f"{k}_n_lines"] = n1[f"{scr}_n_lines_query"]
    N[f"{k}_n_genes"] = n1[f"{scr}_n_genes"]
    N[f"{k}_mean_effect"] = round(n1[f"{scr}_mean_effect"], 2)
    sub = cs.loc[scr]
    N[f"{k}_z"] = {s: round(float(sub.loc[s, "z"]), 2) for s in sub.index}
    N[f"{k}_p"] = {s: round(float(sub.loc[s, "p"]), 3) for s in sub.index}
    N[f"{k}_mean_r"] = {s: round(float(sub.loc[s, "mean_r"]), 3) for s in sub.index}
    N[f"{k}_null_mean"] = {s: round(float(sub.loc[s, "null_mean"]), 3) for s in sub.index}
    N[f"{k}_n_members"] = {s: int(sub.loc[s, "n"]) for s in sub.index}
N["dm_mean_effect3"] = round(n1["DepMap26Q1_mean_effect"], 3)
N["ps_decile_top"] = n1["ProjectScore_query_decile"] == 0 and n1["DepMap26Q1_query_decile"] == 0
for scr in ("ProjectScore", "DepMap26Q1"):
    k = SC[scr]
    sub = pk.loc[scr]
    N[f"{k}_peer_rank"] = {s: int(sub.loc[s, "rank_in_decile"]) for s in sub.index}
    N[f"{k}_peer_n"] = {s: int(sub.loc[s, "n_decile"]) for s in sub.index}
    N[f"{k}_peer_top_pct"] = {s: round(float(sub.loc[s, "top_pct"]), 1) for s in sub.index}
# single partners quoted in the text
N["ps_r"] = {g: round(float(pr.loc[g, "ProjectScore"]), 2) for g in ("GPN2", "RUVBL2", "PDRG1", "RPAP3", "PIH1D1", "POLR2B")}
N["dm_r"] = {g: round(float(pr.loc[g, "DepMap26Q1"]), 2) for g in ("RUVBL1", "RUVBL2", "PFDN2", "RPAP1", "POLR2I", "ZNHIT2")}
N["dm_top_partners"] = [g for g, _ in n1["DepMap26Q1_top20"][:6]]
N["ps_top_partner"] = n1["ProjectScore_top20"][0][0]
N["ps_n_partners"] = int(pr["ProjectScore"].notna().sum())
N["dm_n_partners"] = int(pr["DepMap26Q1"].notna().sum())

# exploratory K562 Perturb-seq
N["pseq_n_perturbations"] = n1["pseq_n_perturbations"]
N["pseq_n_others"] = n1["pseq_n_perturbations"] - 1
N["pseq_cells"] = n1["pseq_cells"]
N["pseq_residual_pct"] = round(100 * n1["pseq_fold_expr"], 1)
N["pseq_de_genes"] = n1["pseq_de_genes"]
N["pseq_energy_p"] = round(n1["pseq_energy_p"], 3)
N["pseq_z"] = {s: round(float(pz.loc[s, "z"]), 2) for s in pz.index}
N["pseq_mean_r"] = {s: round(float(pz.loc[s, "mean_r"]), 3) for s in pz.index}
N["pseq_null_mean"] = {s: round(float(pz.loc[s, "null_mean"]), 3) for s in pz.index}
N["pseq_n_members"] = {s: int(pz.loc[s, "n"]) for s in pz.index}
N["pseq_peer_rank"] = {s: int(pp.loc[s, "rank_in_DE_decile"]) for s in pp.index}
N["pseq_peer_n"] = {s: int(pp.loc[s, "n_peers"]) for s in pp.index}
N["pseq_peer_top_pct"] = {s: round(float(pp.loc[s, "top_pct"]), 1) for s in pp.index}
rk = nb.groupby("gene")["rank"].min()
rr = nb.groupby("gene")["r"].max()
N["pseq_rank"] = {g: int(rk[g]) for g in ("NUMA1", "UXT", "GPN3", "PDRG1", "GTF2H1", "ERCC2", "GTF2E1", "POLR2B",
                                          "POLR2A", "RPAP2", "RPAP3", "MED10")}
N["pseq_r"] = {g: round(float(rr[g]), 2) for g in ("NUMA1", "UXT", "GPN3", "PDRG1")}
N["pseq_top1"] = nb.iloc[0]["gene"]

# Project Score lines that are also DepMap 26Q1 lines (step 01b; a lower bound, matched by name)
lo = json.load(open(RES / "line_overlap.json"))
N["ps_lines_total"] = lo["projectscore_lines"]
N["ps_lines_in_dm"] = lo["projectscore_lines_in_depmap26q1"]
N["ps_lines_in_dm_pct"] = round(100 * lo["projectscore_lines_in_depmap26q1"] / lo["projectscore_lines"])

# OpenCell
N["opencell_enrichment"] = {g: oc[g] for g in ("RUVBL1", "RUVBL2")}
N["opencell_n_baits"] = len(oc)
N["opencell_own_partners"] = n1["opencell_own_bait_partners"]

json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
