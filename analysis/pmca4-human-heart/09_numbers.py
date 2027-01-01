"""Collect every number shown on the page into numbers.json (values as computed; the page rounds them)."""
import json

import pandas as pd
from scipy.stats import spearmanr

from common import HERE, RES


def f(x):
    return None if pd.isna(x) else float(x)


N = {}

# Same-laboratory proteomes (Linscheid et al. 2021)
L = pd.read_csv(RES / "linscheid_summary.tsv", sep="\t")
N["linscheid"] = {f"{r.species}_{r.chamber}": {"median": f(r["median"]), "min": f(r["min"]), "max": f(r["max"]),
                                               "n": int(r.n), "myh7_median": f(r.myh7_median)} for _, r in L.iterrows()}
Ls = pd.read_csv(RES / "linscheid_samples.tsv", sep="\t")
N["linscheid_hearts_per_species"] = int(Ls[Ls.species == "human"]["sample"].str[:3].nunique())
N["linscheid_n_samples"] = {sp: int((Ls.species == sp).sum()) for sp in sorted(Ls.species.unique())}
N["linscheid_all_chambers_median"] = {sp: f(g["share"].median()) for sp, g in Ls.groupby("species")}
N["linscheid_range"] = {sp: {"min": f(g["share"].min()), "max": f(g["share"].max())} for sp, g in Ls.groupby("species")}
P = pd.read_csv(RES / "linscheid_peptides.tsv", sep="\t")
N["linscheid_unique_peptides"] = {f"{r.species}_{r.gene}": int(r.unique_peptides) for _, r in P.iterrows()}

# Further proteomes
S = pd.read_csv(RES / "proteome_datasets.tsv", sep="\t")
N["proteomes"] = {}
for _, r in S.iterrows():
    N["proteomes"].setdefault(r.dataset, {})[str(r.group)] = {
        "median": f(r.median_share), "min": f(r.min_share), "max": f(r.max_share), "n_samples": int(r.n_samples),
        "n_both": int(r.n_both), "only_ATP2B4": int(r.only_ATP2B4), "only_ATP2B1": int(r.only_ATP2B1)}
pr = N["proteomes"]
# study medians as shown in Fig. 1B (PXD042155: donor and ischemic cardiomyopathy hearts together)
human_q = [pr["PXD083434"]["ALL"]["median"], pr["E-PROT-62"]["heart left ventricle"]["median"],
           pr["PXD043768"]["ALL"]["median"], pr["PXD042155"]["ALL"]["median"]]
mouse_q = [pr["PXD074772"]["ALL"]["median"], pr["PXD057325"]["ALL"]["median"], pr["PXD054712"]["vehicle"]["median"]]
# highest group median over every group of the three quantitative mouse studies
mouse_groups = S[S.dataset.isin(["PXD074772", "PXD057325", "PXD054712"]) & ~S.group.isin(["ALL", "all"])]
top = mouse_groups.loc[mouse_groups.median_share.idxmax()]
N["proteome_rule"] = {"n_human_quantitative": 4, "n_mouse_quantitative": 3, "min_human": min(human_q),
                      "max_mouse": max(mouse_q), "human_above_half": sum(v > 0.5 for v in human_q),
                      "max_mouse_group_median": f(top.median_share), "max_mouse_group": f"{top.dataset} {top.group}",
                      "every_human_above_every_mouse": bool(min(human_q) > max(mouse_q))}
M = pd.read_csv(RES / "proteome_myh_control.tsv", sep="\t")
M = M[(M.dataset != "PXD054712") | (M.group == "vehicle")]  # PXD054712: vehicle group only, as for the PMCA4 share
N["proteome_myh7"] = {ds: {"median": f(g["share"].median()), "min": f(g["share"].min()), "max": f(g["share"].max())}
                      for ds, g in M.groupby("dataset")}
N["proteome_myh7_mouse_max_median"] = max(N["proteome_myh7"][d]["median"] for d in ("PXD074772", "PXD054712", "PXD061636"))

# Bgee
B = pd.read_csv(RES / "bgee_species.tsv", sep="\t")
N["bgee"] = {r["name"]: {"share": f(r["share"]), "share_tpm": f(r.share_tpm), "min_exp": f(r.min_exp),
                         "max_exp": f(r.max_exp), "n_exp": int(r.n_exp), "n_lib": int(r.n_lib)} for _, r in B.iterrows()}
# Do the PMCA4 and myosin shares track each other across the species where Bgee also scores MYH6 and MYH7?
E = pd.read_csv(RES / "bgee_experiments.tsv", sep="\t")
sm = E.groupby("name").agg(share=("share", "median"), myh7=("myh7_share", "median")).dropna()
sm_nr = sm.drop(index=["Mouse", "Rat"])
N["bgee_myosin_vs_pmca4"] = {"n_species": int(len(sm)), "spearman": f(spearmanr(sm.share, sm.myh7)[0]),
                             "spearman_p": f(spearmanr(sm.share, sm.myh7)[1]), "n_without_mouse_rat": int(len(sm_nr)),
                             "spearman_without_mouse_rat": f(spearmanr(sm_nr.share, sm_nr.myh7)[0])}
N["bgee_n_species"] = int(len(B))
N["bgee_n_libraries"] = int(B.n_lib.sum())
prim = B[B.group == "primate"]
large = B[B.group == "large mammal"]
N["bgee_primates"] = {"min": f(prim.share.min()), "max": f(prim.share.max()), "n": int(len(prim))}
N["bgee_large_mammals"] = {"min": f(large.share.min()), "max": f(large.share.max()), "n": int(len(large))}
W = pd.read_csv(RES / "bgee_within_series.tsv", sep="\t")
N["bgee_within_series"] = {r.experiment: {"human": f(r.human), "mouse": f(r.mouse)} for _, r in W.iterrows()}
N["bgee_within_series_n"] = int(len(W))
N["bgee_within_series_range"] = {"human_min": f(W.human.min()), "human_max": f(W.human.max()),
                                 "mouse_min": f(W.mouse.min()), "mouse_max": f(W.mouse.max())}

# Isolated cells
G = pd.read_csv(RES / "gse204885_summary.tsv", sep="\t")
N["gse204885"] = {}
for _, r in G.iterrows():
    key = "isolated" if "Isolated" in r.group else f"tissue_{r.chamber_class}"
    N["gse204885"][key] = {c: f(r[c]) for c in G.columns if c not in ("group", "chamber_class")}

# Census
C = pd.read_csv(RES / "census_summary.tsv", sep="\t")
N["census"] = {f"{r.organism}_{r.suspension_type}": {"median": f(r["median"]), "min": f(r["min"]), "max": f(r["max"]),
                                                       "n_groups": int(r.n_groups), "myh7_median": f(r.myh7_median),
                                                       "n_cells": int(r.n_cells)} for _, r in C.iterrows()}
Cg = pd.read_csv(RES / "census_groups.tsv", sep="\t")
# Human whole cells: droplet or microwell capture (10x 3', microwell-seq) against adult cardiomyocytes picked one by one
# under a microscope (modified STRT-seq; 3'-end counting with UMIs, like the droplet methods)
hc = Cg[(Cg.organism == "homo_sapiens") & (Cg.suspension_type == "cell")]
N["census_human_cell_droplet_range"] = {"min": f(hc[hc.assay != "modified STRT-seq"].share.min()),
                                        "max": f(hc[hc.assay != "modified STRT-seq"].share.max()),
                                        "n_groups": int((hc.assay != "modified STRT-seq").sum())}
N["census_human_cell_handpicked"] = f(hc[hc.assay == "modified STRT-seq"].share.iloc[0])

# Long-read nuclei
LR = pd.read_csv(RES / "gse288222_summary.tsv", sep="\t").set_index("set")
N["longread"] = {k: {c: f(LR.loc[k, c]) for c in LR.columns} for k in LR.index}

# Bulk heart of four species (one study)
Z = pd.read_csv(RES / "gse325522_summary.tsv", sep="\t")
N["gse325522"] = {r.species: {"median": f(r["median"]), "min": f(r["min"]), "max": f(r["max"]), "n": int(r.n)}
                  for _, r in Z.iterrows()}

json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N["proteome_rule"], indent=1))
