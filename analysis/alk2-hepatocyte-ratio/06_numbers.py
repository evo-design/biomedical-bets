"""Collect every number shown on the alk2-hepatocyte-ratio page into numbers.json (from results/ tables)."""
import json

import pandas as pd

from common import HERE, RES


def f(x):
    x = float(x)
    return None if x != x else round(x, 6)


N = {}

# Census hepatocytes: groups, suspension types, donors, control
C = pd.read_csv(RES / "census_summary.tsv", sep="\t")
N["census"] = {f"{r.organism}_{r.suspension_type}": {
    "median": f(r["median"]), "min": f(r["min"]), "max": f(r["max"]), "n_groups": int(r.n_groups),
    "prkab1_median": f(r.prkab1_median), "prkab1_min": f(r.prkab1_min), "prkab1_max": f(r.prkab1_max),
    "n_cells": int(r.n_cells), "n_datasets": int(r.n_datasets), "n_donors_20": int(r.n_donors_20),
    "donor_median": f(r.donor_median), "donors_above_half": int(r.donors_above_half),
    "n_donors_duplicate": int(r.n_donors_duplicate)} for _, r in C.iterrows()}
G = pd.read_csv(RES / "census_groups.tsv", sep="\t")
mg = G[G.organism == "mus_musculus"]
N["census_mouse_groups_tabula_muris_senis"] = int(mg.collection_name.str.contains("Tabula Muris Senis").sum())
N["census_human_groups_below_mouse_max"] = int((G[G.organism == "homo_sapiens"].share <= mg.share.max()).sum())
N["census_human_min_minus_mouse_max"] = f(G[G.organism == "homo_sapiens"].share.min() - mg.share.max())
# Sensitivity: human groups from a dataset titled as endothelial cells (its cells labeled as hepatocytes may carry
# endothelial RNA, which leans toward ACVR1) set aside
hg = G[G.organism == "homo_sapiens"]
endo = hg.dataset_title.str.contains("Endothelial", case=False, na=False)
hk = hg[~endo]
N["census_human_without_endothelial_dataset"] = {
    "n_groups_removed": int(endo.sum()), "n_cell_groups_removed": int((endo & (hg.suspension_type == "cell")).sum()),
    "removed_shares": sorted(f(v) for v in hg[endo].share),
    "all_median": f(hk.share.median()), "n_groups": int(len(hk)),
    "cell_median": f(hk[hk.suspension_type == "cell"].share.median()),
    "n_cell_groups": int((hk.suspension_type == "cell").sum()), "min": f(hk.share.min())}
N["census_bmpr1b_fraction_of_type1"] = {
    org: f(g.BMPR1B.sum() / (g.ACVR1.sum() + g.BMPR1A.sum() + g.BMPR1B.sum())) for org, g in G.groupby("organism")}

NP = pd.read_csv(RES / "census_normal_postnatal.tsv", sep="\t")
N["census_normal_postnatal"] = {
    "n_groups": int(len(NP)), "n_cells": int(NP.n_cells.sum()),
    "cell_median": f(NP[NP.suspension_type == "cell"].share.median()),
    "n_cell_groups": int((NP.suspension_type == "cell").sum()),
    "cell_min": f(NP[NP.suspension_type == "cell"].share.min()), "cell_max": f(NP[NP.suspension_type == "cell"].share.max()),
    "nucleus_values": [f(v) for v in NP[NP.suspension_type == "nucleus"].share]}
ts = G[G.collection_name == "Tabula Sapiens"].iloc[0]
N["census_tabula_sapiens"] = {"ACVR1": int(ts.ACVR1), "BMPR1A": int(ts.BMPR1A), "share": f(ts.share), "n_cells": int(ts.n_cells)}
N["census_mouse_counts"] = {"ACVR1": int(mg.ACVR1.sum()), "BMPR1A": int(mg.BMPR1A.sum())}

# HPA single-cell types of liver and GTEx liver
H = pd.read_csv(RES / "hpa_liver_cells.tsv", sep="\t")
N["hpa"] = {r["Cell type"]: {"ACVR1": f(r.ACVR1), "BMPR1A": f(r.BMPR1A), "share": f(r.alk2_share),
                             "prkab1_share": f(r.prkab1_share)} for _, r in H.iterrows()}
E = pd.read_csv(RES / "hpa_endothelial.tsv", sep="\t")
N["hpa_endothelial"] = {r["Cell type"]: {"ACVR1": f(r.ACVR1), "BMPR1A": f(r.BMPR1A), "share": f(r.alk2_share)}
                        for _, r in E.iterrows()}
I = pd.read_csv(RES / "hpa_liver_ihc.tsv", sep="\t")
N["hpa_liver_hepatocyte_ihc_level"] = {r.gene: r.level for _, r in I.iterrows()}
X = pd.read_csv(RES / "gtex_liver.tsv", sep="\t").iloc[0]
N["gtex_liver"] = {"ACVR1": f(X.ACVR1), "BMPR1A": f(X.BMPR1A), "share": f(X.alk2_share),
                   "prkab1_share": f(X.prkab1_share), "ratio": f(X.ACVR1 / X.BMPR1A)}

# Bulk liver of five species from one study
Z = pd.read_csv(RES / "gse325522_summary.tsv", sep="\t")
N["gse325522"] = {r.species: {"median": f(r["median"]), "min": f(r["min"]), "max": f(r["max"]), "n": int(r.n),
                              "prkab1_median": f(r.prkab1_median)} for _, r in Z.iterrows()}

# Liver of 22 rodent and mole species from one study
S = pd.read_csv(RES / "gse190756_species.tsv", sep="\t")
N["gse190756"] = {r.species: {"median_log2": f(r.median_log2), "median_share": f(r.median_share), "n": int(r.n),
                              "n_pos": int(r.n_pos)} for _, r in S.iterrows()}
N["gse190756_n_species"] = int(len(S))
N["gse190756_n_libraries"] = int(S.n.sum())
N["gse190756_n_above_zero"] = int((S.median_log2 > 0).sum())
N["gse190756_mouse_rank_from_low"] = int(S.reset_index(drop=True).index[S.species.values == "Mus musculus"][0] + 1)

json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
