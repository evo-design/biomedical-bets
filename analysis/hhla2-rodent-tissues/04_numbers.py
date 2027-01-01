"""Collect the values shown on the page into numbers.json, rounded as displayed. Reads results/ only."""
import json

import pandas as pd

from common import HERE, RES

N = {}
B = json.load(open(RES / "bens.json"))
for sp in ("GP", "NMR"):
    for k in ("n_libraries", "n_animals", "n_tissues"):
        N[f"bens_{sp}_{k}"] = B[sp][k]
N["bens_shared_genes"] = B["n_shared_genes"]
M = pd.read_csv(RES / "bens_tissue_medians.tsv", sep="\t")
for r in M.itertuples():
    N[f"bens_{r.species}_{r.gene}_{r.tissue}"] = round(r.median_cpm, 2)
g = M[(M.gene == "HHLA2")].pivot(index="tissue", columns="species", values="median_cpm")
N["bens_GP_min_brain_over_max_liver_skin"] = round(min(g.loc["CER", "GP"], g.loc["HYP", "GP"]) / max(g.loc["LVR", "GP"], g.loc["SKN", "GP"]))
N["bens_NMR_liver_over_cer"] = round(g.loc["LVR", "NMR"] / g.loc["CER", "NMR"])
N["bens_NMR_skin_over_hyp"] = round(g.loc["SKN", "NMR"] / g.loc["HYP", "NMR"])
N["bens_GP_cer_over_lvr"] = round(g.loc["CER", "GP"] / g.loc["LVR", "GP"])
P = pd.read_csv(RES / "bens_paired.tsv", sep="\t")
for r in P.itertuples():
    N[f"paired_{r.species}_{r.brain}_{r.periphery}_n"] = int(r.n)
    N[f"paired_{r.species}_{r.brain}_{r.periphery}_brain_higher"] = int(r.brain_higher)
    N[f"paired_{r.species}_{r.brain}_{r.periphery}_periphery_higher"] = int(r.periphery_higher)
S = pd.read_csv(RES / "bens_search.tsv", sep="\t").set_index("run")
for run, r in S.iterrows():
    N[f"search_{run}_rank"] = int(r.hhla2_rank)
    N[f"search_{run}_choices"] = int(r.n_choices)
N["search_main_score"] = round(S.loc["main", "hhla2_score"], 2)
N["search_main_fold"] = round(2 ** S.loc["main", "hhla2_score"])
N["search_main_top_score"] = round(S.loc["main", "top_score"], 2)
N["search_main_n_above_2"] = int(S.loc["main", "n_above_2"])
N["search_main_n_above_4"] = int(S.loc["main", "n_above_4"])
N["search_main_genes"] = int(S.loc["main", "n_genes"])

Lm = pd.read_csv(RES / "lu_medians.tsv", sep="\t")
for r in Lm.itertuples():
    N[f"lu_{r.species}_{r.tissue}_n"] = int(r.n)
    N[f"lu_{r.species}_{r.tissue}_hhla2"] = round(r.hhla2_median, 2)
    N[f"lu_{r.species}_{r.tissue}_tmigd2"] = round(r.tmigd2_median, 2)
lu = Lm.set_index(["species", "tissue"])
N["lu_NMR_liver_over_brain"] = round(lu.loc[("NMR", "Liver"), "hhla2_median"] / lu.loc[("NMR", "Brain"), "hhla2_median"])
N["lu_NMR_liver_min"] = round(lu.loc[("NMR", "Liver"), "hhla2_min"], 1)
N["lu_NMR_brain_max"] = round(lu.loc[("NMR", "Brain"), "hhla2_max"], 1)
N["lu_n_samples"] = int(Lm.n.sum())
N["lu_NMR_skin_min"] = round(lu.loc[("NMR", "Skin"), "hhla2_min"], 2)
N["lu_NMR_skin_max"] = round(lu.loc[("NMR", "Skin"), "hhla2_max"], 2)
N["lu_GP_max_median"] = round(Lm[Lm.species == "GP"].hhla2_median.max(), 2)
N["lu_GP_liver_max"] = round(lu.loc[("GP", "Liver"), "hhla2_max"], 2)   # one guinea-pig liver sample

H = pd.read_csv(RES / "hpa_hhla2.tsv", sep="\t").set_index("Tissue").nTPM
for t in ("small intestine", "duodenum", "colon", "cerebellum", "hypothalamus", "liver", "skin", "kidney"):
    N[f"hpa_{t.replace(' ', '_')}"] = float(H[t])
N["hpa_top_tissue"] = H.index[0]

C = json.load(open(RES / "gp_counts.json"))
h = C["gse43013_Hhla2"]
N["gse_brain"] = [round(x, 2) for x in h["brain"]]
N["gse_liver"] = [round(x, 2) for x in h["liver"]]
N["gse_brain_median"] = round(h["brain_median"], 2)
N["gse_liver_median"] = round(h["liver_median"], 2)
N["gse_ratio"] = round(h["ratio"], 1)
N["gse_ratio_int"] = round(h["ratio"])
N["gse_pairs"] = int(h["brain_higher_pairs"])
N["gse_n_pairs"] = int(h["n_pairs"])
N["gse_alb_pairs"] = int(C["gse43013_Alb"]["brain_higher_pairs"])
N["gse_snap25_pairs"] = int(C["gse43013_Snap25"]["brain_higher_pairs"])
N["gse_controls_pass"] = bool(C["gse43013_controls_pass"])
p = C["prjna580502"]
N["prj_cerebellum"] = [round(x, 2) for x in p["cerebellum"]]
N["prj_cerebellum_median"] = round(p["cerebellum_median"], 2)
N["prj_cerebellum_min"] = round(min(p["cerebellum"]), 2)
N["prj_brain_median"] = round(p["brain_median"], 2)
N["prj_nonneural_median"] = round(p["nonneural_median"], 2)
N["prj_nonneural_max"] = round(p["nonneural_max"], 2)
N["prj_nonneural_max_label"] = p["nonneural_max_label"]
N["prj_liver"] = round(p["liver"], 2)
N["prj_cer_over_liver"] = round(p["cerebellum_median"] / p["liver"])
N["prj_n_libraries"] = len(p["cerebellum"]) + len(p["brain"]) + len(p["nonneural"])
N["prj_n_nonneural"] = len(p["nonneural"])
N["prj_min_cerebellum_above_all"] = bool(p["min_cerebellum_above_all"])
G = pd.read_csv(RES / "gp_counts.tsv", sep="\t")
N["gse_total_reads_m"] = round(G[G.cohort == "GSE43013"].reads.sum() / 1e6)
N["prj_total_reads_m"] = round(G[G.cohort == "PRJNA580502"].reads.sum() / 1e6)
N["gse_hhla2_reads"] = int(G[G.cohort == "GSE43013"].Hhla2_reads.sum())
N["gse_hhla2_spliced"] = int(G[G.cohort == "GSE43013"].Hhla2_spliced.sum())
N["prj_hhla2_reads"] = int(G[G.cohort == "PRJNA580502"].Hhla2_reads.sum())
# PRJNA580502 libraries come from a few animals (runs.tsv sample field); the one liver library is compared with the
# cerebellum of the same animal as well as with the median of all cerebella
rt = pd.read_csv(HERE / "runs.tsv", sep="\t")
rt = rt[rt.cohort == "PRJNA580502"].merge(G[["run", "Hhla2_rpm"]], on="run", how="left")
if rt.Hhla2_rpm.isna().any():
    raise SystemExit("PRJNA580502 runs missing from gp_counts.tsv")
N["prj_n_animals"] = int(rt["sample"].nunique())
liv = rt[rt.tissue == "liver"]
if len(liv) != 1:
    raise SystemExit(f"expected one PRJNA580502 liver library, found {len(liv)}")
cer_same = rt[(rt.tissue == "cerebellum") & (rt["sample"] == liv["sample"].iloc[0])]
N["prj_cer_over_liver_same_animal"] = round(float(cer_same.Hhla2_rpm.iloc[0] / liv.Hhla2_rpm.iloc[0]), 1)
k = G[G.label == p["nonneural_max_label"]].iloc[0]
N["prj_top_nonneural_reads"] = int(k.Hhla2_reads)
N["prj_top_nonneural_spliced"] = int(k.Hhla2_spliced)
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=0, sort_keys=True))
