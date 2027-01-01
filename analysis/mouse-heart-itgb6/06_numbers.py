"""Collect the values quoted on the page into analysis/mouse-heart-itgb6/numbers.json. Reads only results/ tables."""
import json

import numpy as np
import pandas as pd

from common import AN, RES

by = pd.read_csv(RES / "itgb6_by_dataset.tsv", sep="\t").set_index("dataset")
rr = pd.read_csv(RES / "ratio_of_ratios.tsv", sep="\t")
pc = pd.read_csv(RES / "itgb6_percentiles.tsv", sep="\t").set_index("dataset")
ws = pd.read_csv(RES / "within_study.tsv", sep="\t")
sw = pd.read_csv(RES / "bgee_scores_within.tsv", sep="\t").set_index("species")
ss = pd.read_csv(RES / "bgee_scores_species.tsv", sep="\t").set_index("species")
ct = pd.read_csv(RES / "controls.tsv", sep="\t")
r3 = pd.read_csv(RES / "gtex_recount3_itgb6.tsv", sep="\t").iloc[0]
hs = pd.read_csv(RES / "hpa_cluster_summary.tsv", sep="\t").set_index("gene")

SP = {"mouse": "Mus_musculus", "rat": "Rattus_norvegicus", "rhesus": "Macaca_mulatta", "cynomolgus": "Macaca_fascicularis"}


def f(x):
    return float(x)


def rng(s):
    return [f(np.min(s)), f(np.max(s))]


N = {}
# --- human heart-to-skeletal-muscle ratios by processing ---
N["human"] = {k: {"heart": f(by.loc[k, "heart"]), "skm": f(by.loc[k, "skm"]), "ratio": f(by.loc[k, "ratio_heart_skm"]),
                  "n_heart": None if pd.isna(by.loc[k, "n_heart"]) else int(by.loc[k, "n_heart"]),
                  "n_skm": None if pd.isna(by.loc[k, "n_skm"]) else int(by.loc[k, "n_skm"])}
              for k in ["Bgee_GTEx", "GTEx_recount3", "HPA_GTEx_nTPM", "HPA_own_nTPM", "Homo_sapiens_GSE30611"]}
N["human"]["muscle_over_heart_range"] = [1 / N["human"]["GTEx_recount3"]["ratio"], 1 / N["human"]["Bgee_GTEx"]["ratio"]]
N["human"]["muscle_over_heart_hpa"] = 1 / N["human"]["HPA_GTEx_nTPM"]["ratio"]
N["gtex_recount3_samples"] = {"n_aa": int(r3.n_aa), "aa_median": f(r3.aa_median),
                              "p_lv_below_skm_random_pairs": f(r3.p_lv_below_skm_random_pairs),
                              "n_donor_pairs": int(r3.n_donor_pairs), "donor_matched_median_ratio": f(r3.donor_matched_median_ratio)}

# --- animal heart-to-skeletal-muscle ratios ---
N["ratio"] = {}
for name, sp in SP.items():
    d = by[by.species == sp]
    N["ratio"][name] = {"range": rng(d.ratio_heart_skm), "n_datasets": int(len(d)),
                        "values": {k: f(v) for k, v in d.ratio_heart_skm.items()}}
bg = by[by.source.str.startswith("Bgee ")]
N["libraries"] = {"per_dataset": {k: [int(a), int(b)] for k, a, b in zip(bg.index, bg.n_heart, bg.n_skm)}}
for name, sp in SP.items():
    d = bg[bg.species == sp]
    N["libraries"][name] = {"heart_range": rng(d.n_heart), "skm_range": rng(d.n_skm), "n_experiments": int(len(d))}
mac = bg[bg.species.str.startswith("Macaca")]
N["libraries"]["macaque"] = {"heart_range": rng(mac.n_heart), "skm_range": rng(mac.n_skm), "n_experiments": int(len(mac))}
mob = bg[bg.species == "Mus_musculus"]
N["libraries"]["mouse_bgee_per_tissue_range"] = rng(list(mob.n_heart) + list(mob.n_skm))
t = by.loc["Mus_musculus_TMS"]
N["tms"] = {"heart_cpm": f(t.heart), "skm_cpm": f(t.skm), "ratio": f(t.ratio_heart_skm), "n_heart": int(t.n_heart),
            "n_skm": int(t.n_skm)}

# --- ratio of ratios against each human reference ---
N["R"] = {}
for ref in ["Bgee_GTEx", "GTEx_recount3", "HPA_GTEx_nTPM"]:
    d = rr[rr.reference == ref]
    N["R"][ref] = {}
    for name, sp in SP.items():
        e = d[d.species == sp]
        N["R"][ref][name] = {"values": {k: f(v) for k, v in zip(e.dataset, e.R)}, "median": f(e.R.median()),
                             "range": rng(e.R), "pct_range": rng(e.pct), "n_ge5": int((e.R >= 5).sum()),
                             "n_lt2": int((e.R < 2).sum()), "n_genes_range": rng(e.n_genes),
                             "pct": {k: f(v) for k, v in zip(e.dataset, e.pct)}}
    h = d[d.species == "Homo_sapiens"].set_index("dataset")
    N["R"][ref]["human_vs_human"] = {k: f(v) for k, v in h.R.items()}
m = rr[(rr.reference == "Bgee_GTEx") & (rr.species == "Mus_musculus")]
N["R"]["Bgee_GTEx"]["mouse"]["n_pct_ge_95"] = int((m.pct >= 95).sum())
N["R"]["Bgee_GTEx"]["mouse"]["pct_min_of_top6"] = f(np.sort(m.pct.values)[1])
N["R"]["Bgee_GTEx"]["macaque_range"] = rng(rr[(rr.reference == "Bgee_GTEx") & rr.species.str.startswith("Macaca")].R)

# --- same experiment: mouse heart ITGB6 over rat or macaque heart ITGB6 ---
rat = ws[ws.other == "Rattus_norvegicus"]
mac = ws[ws.other.str.startswith("Macaca")]
N["within_study"] = {"rat_heart_fold": {e: f(v) for e, v in zip(rat.experiment, rat.heart_fold)},
                     "macaque_heart_fold": {f"{e}_{o}": f(v) for e, o, v in zip(mac.experiment, mac.other, mac.heart_fold)},
                     "rat_heart_fold_range": rng(rat.heart_fold), "macaque_heart_fold_range": rng(mac.heart_fold),
                     "macaque_ratio_fold": {f"{e}_{o}": f(v) for e, o, v in zip(mac.experiment, mac.other, mac.ratio_fold)},
                     "rat_ratio_fold_range": rng(rat.ratio_fold)}

# --- Bgee expression scores ---
N["scores"] = {sp: {"heart": f(sw.loc[sp, "heart_score"]), "skm": f(sw.loc[sp, "skm_score"]),
                    "delta": f(sw.loc[sp, "delta"]), "pct_within": f(sw.loc[sp, "pct_delta_within"])} for sp in sw.index}
N["scores_vs_human"] = {sp: {"difference": f(ss.loc[sp, "difference"]), "pct": f(ss.loc[sp, "pct"]), "z": f(ss.loc[sp, "z"]),
                             "n_genes": int(ss.loc[sp, "n_genes"])} for sp in ss.index}

# --- ITGB6 percentile among genes detected in heart and in skeletal muscle ---
N["percentile"] = {k: {"heart": f(pc.loc[k, "heart_pct"]), "skm": f(pc.loc[k, "skm_pct"])} for k in pc.index}
mo = pc[pc.species == "Mus_musculus"]
hu = pc.loc[["Bgee_GTEx", "HPA_GTEx_nTPM", "HPA_own_nTPM"]]
N["percentile_summary"] = {"mouse_heart_range": rng(mo.heart_pct), "human_heart_range": rng(hu.heart_pct),
                           "rat_heart_range": rng(pc[pc.species == "Rattus_norvegicus"].heart_pct),
                           "macaque_heart_range": rng(pc[pc.species.str.startswith("Macaca")].heart_pct),
                           "skm_range_all_but_bodymap": rng(pc.drop(index="Homo_sapiens_GSE30611").skm_pct)}

# --- calibration: MYH7/MYH6 in heart ---
N["myh7_myh6"] = {}
for name, sp in [("human", "Homo_sapiens"), ("mouse", "Mus_musculus"), ("rat", "Rattus_norvegicus"),
                 ("cynomolgus", "Macaca_fascicularis")]:
    d = ct[(ct.species == sp) & ct.MYH6_heart.notna()]
    N["myh7_myh6"][name] = {"range": rng(d.MYH7_over_MYH6), "n": int(len(d))}

# --- Human Protein Atlas single-cell clusters ---
N["hpa_clusters"] = {g: {"myonucleus_max": f(hs.loc[g, "myonucleus_max"]), "cardiomyocyte_max": f(hs.loc[g, "cardiomyocyte_max"]),
                         "cardiomyocyte_min": f(hs.loc[g, "cardiomyocyte_min"]),
                         "n_cardiomyocyte_clusters": int(hs.loc[g, "n_cardiomyocyte_clusters"]),
                         "n_myonucleus_clusters": int(hs.loc[g, "n_myonucleus_clusters"])} for g in hs.index}
g = hs.loc["ITGB6"]
N["hpa_clusters"]["ITGB6"].update({"n_clusters": int(g.n_clusters), "myonucleus_max_pct": f(g.myonucleus_max_pct),
                                   "body_max": f(g.body_max)})
N["hpa_clusters"]["ITGB6"]["myonucleus_over_cardiomyocyte"] = f(g.myonucleus_max / g.cardiomyocyte_max)

json.dump(N, open(AN / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1))
